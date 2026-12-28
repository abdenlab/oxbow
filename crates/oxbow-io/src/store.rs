//! From a URL to a store: the policy of the Python `open_table` and of any
//! Rust host that reads through object_store.
//!
//! - The scheme picks the store. `http(s)://` is always plain HTTP range
//!   requests, whatever the host: object_store's `parse_url_opts` would
//!   send `*.amazonaws.com` and a few other hosts to the cloud builders.
//! - Each `http(s)://` URL is a store of its own, whose base is the whole
//!   URL, query string included, so that a presigned URL's signature goes
//!   with every request.
//! - Requests to a cloud store are unsigned unless credentials are given:
//!   as keys in the storage options, from a [`CredentialSource`] (the
//!   Python binding's callable), or by `credentials="chain"`, which uses the
//!   store's standard chain (environment, then web identity or container
//!   credentials, then instance metadata). Without "chain", the
//!   environment is not read.
//! - A storage option that the store does not know is an error.
//! - When no region is given for S3, the bucket's region is looked up once
//!   and remembered.

use std::collections::HashMap;
use std::str::FromStr;
use std::sync::{Arc, Mutex, OnceLock};

use object_store::aws::{AmazonS3Builder, AmazonS3ConfigKey as Aws};
use object_store::azure::{AzureConfigKey as Azure, MicrosoftAzureBuilder};
use object_store::gcp::{GoogleCloudStorageBuilder, GoogleConfigKey as Gcp};
use object_store::http::HttpBuilder;
use object_store::local::LocalFileSystem;
use object_store::path::Path;
use object_store::aws::AwsCredentialProvider;
use object_store::azure::AzureCredentialProvider;
use object_store::gcp::GcpCredentialProvider;
use object_store::{ClientConfigKey, ClientOptions, ObjectStore};
use url::Url;

use crate::{Error, Location, Result};

/// Credentials from somewhere outside the storage options, one provider per
/// cloud; the stores of one table (a file and its index) should get the
/// same providers, so that they share one cache.
pub trait CredentialSource: Send + Sync + std::fmt::Debug {
    fn aws(&self) -> AwsCredentialProvider;
    fn gcp(&self) -> GcpCredentialProvider;
    fn azure(&self) -> AzureCredentialProvider;
}

/// Where a cloud store's credentials come from.
#[derive(Debug, Clone)]
pub enum Credentials {
    /// Only from the storage options; without any, requests are unsigned.
    Given,
    /// From the storage options, then the store's standard chain.
    Chain,
    /// From a source of its own (a Python callable), and from nowhere else.
    Source(Arc<dyn CredentialSource>),
}

impl Credentials {
    fn chain(&self) -> bool {
        matches!(self, Self::Chain)
    }

    /// The source, if any; an error if credential keys were also given,
    /// since object_store would ignore the keys without a word.
    fn function(&self, url: &Url, keys: bool) -> Result<Option<Arc<dyn CredentialSource>>> {
        match self {
            Self::Source(_) if keys => Err(Error::Invalid(format!("{url}: give credentials as a function or as storage_options keys, not both"))),
            Self::Source(f) => Ok(Some(f.clone())),
            _ => Ok(None),
        }
    }
}

/// A path or URL as a URL: a bare path is a local file.
pub fn to_url(s: &str) -> Result<Url> {
    if let Ok(url) = Url::parse(s)
        && url.scheme().len() > 1
    {
        return Ok(url);
    }
    let path = std::path::absolute(s).map_err(|e| Error::Invalid(format!("{s}: {e}")))?;
    Url::from_file_path(&path).map_err(|_| Error::Invalid(format!("not a path or URL: {s}")))
}

/// The store that `url` names, and the file's path in it.
pub async fn resolve(url: &Url, options: &HashMap<String, String>, credentials: &Credentials) -> Result<Location> {
    let bad = |e: object_store::Error| Error::Invalid(format!("{url}: {e}"));
    let path = || Path::from_url_path(url.path()).map_err(|e| Error::Invalid(format!("{url}: {e}")));
    let host = || url.host_str().ok_or_else(|| Error::Invalid(format!("{url}: no bucket or container")));
    let store: Arc<dyn ObjectStore> = match url.scheme() {
        "file" => {
            no_credentials(url, credentials)?;
            if let Some(key) = options.keys().min() {
                return Err(Error::Invalid(format!("file:// takes no storage options, and was given {key}")));
            }
            return Ok(Location::new(Arc::new(LocalFileSystem::new()), path()?));
        }
        "http" | "https" => {
            no_credentials(url, credentials)?;
            // object_store refuses plain http unless told otherwise, but
            // the URL has already said so.
            let mut builder = HttpBuilder::new().with_config(ClientConfigKey::AllowHttp, (url.scheme() == "http").to_string());
            for (key, value) in keys::<ClientConfigKey>(url, options)? {
                builder = builder.with_config(key, value);
            }
            let mut base = url.clone();
            base.set_fragment(None);
            let store = builder.with_url(base.as_str()).build().map_err(bad)?;
            return Ok(Location::new(Arc::new(store), Path::default()));
        }
        "s3" | "s3a" => {
            let mut builder = if credentials.chain() { AmazonS3Builder::from_env() } else { AmazonS3Builder::new() };
            let mut keyed = false;
            let mut skip = None;
            for (key, value) in keys::<Aws>(url, options)? {
                keyed |= matches!(
                    key,
                    Aws::AccessKeyId
                        | Aws::SecretAccessKey
                        | Aws::Token
                        | Aws::WebIdentityTokenFile
                        | Aws::RoleArn
                        | Aws::ContainerCredentialsRelativeUri
                        | Aws::ContainerCredentialsFullUri
                        | Aws::ContainerAuthorizationTokenFile
                        | Aws::MetadataEndpoint
                );
                if key == Aws::SkipSignature {
                    skip = Some(value.clone());
                }
                builder = builder.with_config(key, value);
            }
            let function = credentials.function(url, keyed)?;
            let signed = keyed || credentials.chain() || function.is_some();
            if let Some(f) = function {
                builder = builder.with_credentials(f.aws());
            }
            if skip.is_none() && !signed {
                builder = builder.with_skip_signature(true);
            }
            let region = [Aws::Region, Aws::DefaultRegion, Aws::Endpoint, Aws::S3Endpoint].iter().any(|k| builder.get_config_value(k).is_some());
            if !region {
                builder = builder.with_region(bucket_region(host()?).await?);
            }
            Arc::new(builder.with_url(url.as_str()).build().map_err(bad)?)
        }
        "gs" => {
            let mut builder = if credentials.chain() { GoogleCloudStorageBuilder::from_env() } else { GoogleCloudStorageBuilder::new() };
            let mut keyed = false;
            let mut skip = false;
            for (key, value) in keys::<Gcp>(url, options)? {
                keyed |= matches!(key, Gcp::ServiceAccount | Gcp::ServiceAccountKey | Gcp::ApplicationCredentials | Gcp::BearerToken);
                skip |= key == Gcp::SkipSignature;
                builder = builder.with_config(key, value);
            }
            let function = credentials.function(url, keyed)?;
            let signed = keyed || credentials.chain() || function.is_some();
            if let Some(f) = function {
                builder = builder.with_credentials(f.gcp());
            }
            if !skip && !signed {
                builder = builder.with_skip_signature(true);
            }
            Arc::new(builder.with_url(url.as_str()).build().map_err(bad)?)
        }
        "az" | "azure" | "abfs" | "abfss" | "adl" => {
            let mut builder = if credentials.chain() { MicrosoftAzureBuilder::from_env() } else { MicrosoftAzureBuilder::new() };
            let mut keyed = false;
            let mut skip = false;
            for (key, value) in keys::<Azure>(url, options)? {
                keyed |= matches!(
                    key,
                    Azure::AccessKey
                        | Azure::SasKey
                        | Azure::Token
                        | Azure::ClientId
                        | Azure::ClientSecret
                        | Azure::FederatedTokenFile
                        | Azure::UseAzureCli
                        | Azure::UseEmulator
                        | Azure::MsiEndpoint
                        | Azure::ObjectId
                        | Azure::MsiResourceId
                );
                skip |= key == Azure::SkipSignature;
                builder = builder.with_config(key, value);
            }
            let function = credentials.function(url, keyed)?;
            let signed = keyed || credentials.chain() || function.is_some();
            if let Some(f) = function {
                builder = builder.with_credentials(f.azure());
            }
            if !skip && !signed {
                builder = builder.with_skip_signature(true);
            }
            Arc::new(builder.with_url(url.as_str()).build().map_err(bad)?)
        }
        other => return Err(Error::Invalid(format!("{url}: no store for {other}:// URLs"))),
    };
    Ok(Location::new(store, path()?))
}

fn no_credentials(url: &Url, credentials: &Credentials) -> Result<()> {
    match credentials {
        Credentials::Given => Ok(()),
        _ => Err(Error::Invalid(format!("{}:// takes no credentials", url.scheme()))),
    }
}

/// The storage options as the store's keys. A key is matched by the
/// store's own names, with or without its prefix (`region` or
/// `aws_region`), in any case.
fn keys<K: FromStr>(url: &Url, options: &HashMap<String, String>) -> Result<Vec<(K, String)>> {
    let mut out = Vec::new();
    let mut unknown = Vec::new();
    for (k, v) in options {
        match k.to_ascii_lowercase().parse::<K>() {
            Ok(key) => out.push((key, v.clone())),
            Err(_) => unknown.push(k.as_str()),
        }
    }
    if unknown.is_empty() {
        return Ok(out);
    }
    unknown.sort();
    Err(Error::Invalid(format!("{}:// takes no storage option {}", url.scheme(), unknown.join(", "))))
}

/// The region of an S3 bucket, from an unsigned HeadBucket, which answers
/// with the region even when the bucket is private. Each bucket is looked
/// up once in the life of the process.
async fn bucket_region(bucket: &str) -> Result<String> {
    static REGIONS: OnceLock<Mutex<HashMap<String, String>>> = OnceLock::new();
    let regions = REGIONS.get_or_init(Default::default);
    if let Some(region) = regions.lock().unwrap_or_else(|e| e.into_inner()).get(bucket) {
        return Ok(region.clone());
    }
    let region = object_store::aws::resolve_bucket_region(bucket, &ClientOptions::new())
        .await
        .map_err(|e| Error::Lookup(format!("could not find the region of the S3 bucket {bucket} ({e}); give it as storage_options={{\"region\": ...}}")))?;
    regions.lock().unwrap_or_else(|e| e.into_inner()).insert(bucket.to_string(), region.clone());
    Ok(region)
}

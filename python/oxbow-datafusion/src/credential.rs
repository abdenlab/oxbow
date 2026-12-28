//! Credentials from a Python callable, in the shape of Polars'
//! `credential_provider`: the callable takes no arguments and returns
//! `(dict, expiry)`, where `expiry` is in seconds since the Unix epoch, or
//! `None` for credentials that do not expire. The dict holds
//!
//! - for S3: `aws_access_key_id`, `aws_secret_access_key`, and optionally
//!   `aws_session_token`;
//! - for GCS: `bearer_token`;
//! - for Azure: one of `account_key`, `bearer_token` or `sas_token`.
//!
//! So Polars' providers (`pl.CredentialProviderAWS(profile_name=...)` and
//! the others) can be passed as they are. The callable is called again
//! only when its credentials are about to expire, and on a blocking thread,
//! since it may do I/O of its own (boto3 does).

use std::collections::HashMap;
use std::sync::{Arc, OnceLock};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use async_trait::async_trait;
use object_store::CredentialProvider;
use object_store::aws::AwsCredential;
use object_store::azure::{AzureAccessKey, AzureCredential};
use object_store::gcp::GcpCredential;
use pyo3::prelude::*;
use tokio::sync::Mutex;

/// Credentials are fetched again this long before they expire, so a
/// request is not signed with credentials that expire in flight.
const MARGIN: Duration = Duration::from_secs(60);

/// A Python callable that returns credentials, with the providers made
/// from it, so that the stores of one table (a file and its index) share
/// one provider and one cache.
#[derive(Debug, Clone)]
pub struct Function {
    callable: Arc<Py<PyAny>>,
    providers: Arc<Providers>,
}

#[derive(Debug, Default)]
struct Providers {
    aws: OnceLock<Arc<Provider<AwsCredential>>>,
    gcp: OnceLock<Arc<Provider<GcpCredential>>>,
    azure: OnceLock<Arc<Provider<AzureCredential>>>,
}

impl Function {
    pub fn new(callable: Py<PyAny>) -> Self {
        Self { callable: Arc::new(callable), providers: Default::default() }
    }

    pub fn aws(&self) -> Arc<Provider<AwsCredential>> {
        self.providers.aws.get_or_init(|| Arc::new(Provider::new(self.callable.clone()))).clone()
    }

    pub fn gcp(&self) -> Arc<Provider<GcpCredential>> {
        self.providers.gcp.get_or_init(|| Arc::new(Provider::new(self.callable.clone()))).clone()
    }

    pub fn azure(&self) -> Arc<Provider<AzureCredential>> {
        self.providers.azure.get_or_init(|| Arc::new(Provider::new(self.callable.clone()))).clone()
    }
}

/// Turns the callable's dict into one store's credential type.
pub trait FromDict: Sized + Send + Sync + 'static {
    const STORE: &'static str;
    fn from_dict(d: HashMap<String, Option<String>>) -> Result<Self, String>;
}

impl FromDict for AwsCredential {
    const STORE: &'static str = "s3";
    fn from_dict(mut d: HashMap<String, Option<String>>) -> Result<Self, String> {
        only(&d, &["aws_access_key_id", "aws_secret_access_key", "aws_session_token"])?;
        let mut take = |k: &str| d.remove(k).flatten().filter(|v| !v.is_empty());
        Ok(AwsCredential {
            key_id: take("aws_access_key_id").ok_or("no aws_access_key_id")?,
            secret_key: take("aws_secret_access_key").ok_or("no aws_secret_access_key")?,
            token: take("aws_session_token"),
        })
    }
}

impl FromDict for GcpCredential {
    const STORE: &'static str = "gs";
    fn from_dict(mut d: HashMap<String, Option<String>>) -> Result<Self, String> {
        only(&d, &["bearer_token"])?;
        Ok(GcpCredential { bearer: d.remove("bearer_token").flatten().ok_or("no bearer_token")? })
    }
}

impl FromDict for AzureCredential {
    const STORE: &'static str = "az";
    fn from_dict(d: HashMap<String, Option<String>>) -> Result<Self, String> {
        only(&d, &["account_key", "bearer_token", "sas_token"])?;
        let given: Vec<_> = d.into_iter().filter_map(|(k, v)| Some((k, v?))).collect();
        let [(k, v)] = given.as_slice() else {
            return Err("give exactly one of account_key, bearer_token and sas_token".into());
        };
        Ok(match k.as_str() {
            "account_key" => AzureCredential::AccessKey(AzureAccessKey::try_new(v).map_err(|e| e.to_string())?),
            "bearer_token" => AzureCredential::BearerToken(v.clone()),
            _ => AzureCredential::SASToken(url::form_urlencoded::parse(v.trim_start_matches('?').as_bytes()).into_owned().collect()),
        })
    }
}

fn only(d: &HashMap<String, Option<String>>, known: &[&str]) -> Result<(), String> {
    match d.keys().find(|k| !known.contains(&k.as_str())) {
        Some(k) => Err(format!("unknown key {k:?}; the keys are {}", known.join(", "))),
        None => Ok(()),
    }
}

/// An object_store credential provider over a [`Function`], with the
/// credentials it last returned and when they expire.
#[derive(Debug)]
pub struct Provider<C> {
    callable: Arc<Py<PyAny>>,
    cached: Mutex<Option<(Arc<C>, Option<u64>)>>,
}

impl<C> Provider<C> {
    fn new(callable: Arc<Py<PyAny>>) -> Self {
        Self { callable, cached: Mutex::new(None) }
    }
}

fn now() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0)
}

#[async_trait]
impl<C: FromDict + std::fmt::Debug> CredentialProvider for Provider<C> {
    type Credential = C;

    async fn get_credential(&self) -> object_store::Result<Arc<C>> {
        // One caller refreshes at a time; the others wait and reuse.
        let mut cached = self.cached.lock().await;
        if let Some((credential, expiry)) = &*cached
            && expiry.is_none_or(|t| now() + MARGIN.as_secs() < t)
        {
            return Ok(credential.clone());
        }
        let function = self.callable.clone();
        let call = tokio::task::spawn_blocking(move || {
            Python::attach(|py| -> PyResult<_> {
                let (d, expiry) = function.call0(py)?.extract::<(HashMap<String, Option<String>>, Option<u64>)>(py)?;
                Ok((d, expiry))
            })
        });
        let error = |message: String| object_store::Error::Generic { store: C::STORE, source: format!("the credentials function: {message}").into() };
        let (d, expiry) = call.await.map_err(|e| error(e.to_string()))?.map_err(|e| error(e.to_string()))?;
        let credential = Arc::new(C::from_dict(d).map_err(error)?);
        *cached = Some((credential.clone(), expiry));
        Ok(credential)
    }
}

impl oxbow_io::store::CredentialSource for Function {
    fn aws(&self) -> object_store::aws::AwsCredentialProvider {
        Function::aws(self)
    }
    fn gcp(&self) -> object_store::gcp::GcpCredentialProvider {
        Function::gcp(self)
    }
    fn azure(&self) -> object_store::azure::AzureCredentialProvider {
        Function::azure(self)
    }
}

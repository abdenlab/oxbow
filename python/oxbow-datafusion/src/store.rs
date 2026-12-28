//! The Python half of the URL policy, whose Rust half is `oxbow_io::store`:
//! the `credentials` argument, and the policy's errors as Python's.

use std::collections::HashMap;
use std::sync::Arc;

use oxbow_io::store::{self, Credentials};
use oxbow_datafusion::Location;
use pyo3::exceptions::{PyOSError, PyValueError};
use pyo3::prelude::*;
use url::Url;

use crate::credential::Function;

/// `None`, `"chain"`, or a callable, in the shape of Polars'
/// `credential_provider`.
pub fn credentials(obj: Option<&Bound<'_, PyAny>>) -> PyResult<Credentials> {
    let Some(obj) = obj else { return Ok(Credentials::Given) };
    if let Ok(s) = obj.extract::<String>() {
        return match s.as_str() {
            "chain" => Ok(Credentials::Chain),
            _ => Err(PyValueError::new_err(format!("credentials must be None, \"chain\" or a function, not {s:?}"))),
        };
    }
    if obj.is_callable() {
        return Ok(Credentials::Source(Arc::new(Function::new(obj.clone().unbind()))));
    }
    Err(PyValueError::new_err(format!("credentials must be None, \"chain\" or a function, not {}", obj.get_type().name()?)))
}

/// The policy's errors: a lookup that failed is an `OSError`; a URL,
/// option or credential it refuses is a `ValueError`.
fn py_err(e: oxbow_io::Error) -> PyErr {
    match e {
        oxbow_io::Error::Lookup(m) => PyOSError::new_err(m),
        other => PyValueError::new_err(other.to_string()),
    }
}

/// A path or URL as a URL: a bare path is a local file.
pub fn to_url(s: &str) -> PyResult<Url> {
    store::to_url(s).map_err(py_err)
}

/// The store that `url` names, and the file's path in it.
pub async fn resolve(url: &Url, options: &HashMap<String, String>, credentials: &Credentials) -> PyResult<Location> {
    store::resolve(url, options, credentials).await.map_err(py_err)
}

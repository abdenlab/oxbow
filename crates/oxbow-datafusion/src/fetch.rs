//! The size probe and the conversion of oxbow-io's errors; files are
//! opened through the open protocol (`oxbow_io::drive`).


use datafusion::common::DataFusionError;
pub use oxbow_io::Location;

/// An oxbow-io error as DataFusion's. The orphan rule keeps this a
/// function.
pub fn io_error(e: oxbow_io::Error) -> DataFusionError {
    match e {
        oxbow_io::Error::Store(e) => e.into(),
        oxbow_io::Error::Core(e) => crate::provider::core_error(e),
        other => DataFusionError::Execution(other.to_string()),
    }
}

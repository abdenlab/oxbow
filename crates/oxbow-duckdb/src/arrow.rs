//! The core's Arrow batches into DuckDB chunks, through the Arrow C Data
//! Interface.

use std::collections::VecDeque;

use arrow_array::{Array, RecordBatch, StructArray};
use arrow_schema::ffi::FFI_ArrowSchema;
use duckdb_neo::Result;
use duckdb_neo::arrow::{ArrowArray, ArrowImporter, ArrowSchema};
use duckdb_neo::connection::Context;
use duckdb_neo::data_chunk::DataChunk;
use duckdb_neo::logical_type::LogicalType;

use crate::fail;

fn schema_in(schema: &arrow_schema::Schema) -> Result<ArrowSchema> {
    let ffi = FFI_ArrowSchema::try_from(schema).map_err(fail)?;
    // SAFETY: both are the Arrow C Data Interface's `ArrowSchema` struct.
    Ok(unsafe { ArrowSchema::from_raw(std::mem::transmute::<FFI_ArrowSchema, duckdb_neo::ffi::ArrowSchema>(ffi)) })
}

/// The DuckDB columns that an Arrow schema imports as.
pub fn columns(context: &Context, schema: &arrow_schema::Schema) -> Result<Vec<(String, LogicalType)>> {
    ArrowImporter::new(context, schema_in(schema)?, None)?.schema()?.get_all()
}

/// A batch as DuckDB chunks of at most `capacity` rows. The importer takes
/// the batch's buffers, so the chunks reference them without a copy.
pub fn import(context: &Context, batch: RecordBatch, capacity: usize, out: &mut VecDeque<DataChunk<'static>>) -> Result<()> {
    let mut importer = ArrowImporter::new(context, schema_in(&batch.schema())?, Some(capacity))?;
    let data = StructArray::from(batch).into_data();
    let (array, _schema) = arrow_array::ffi::to_ffi(&data).map_err(fail)?;
    // SAFETY: both are the Arrow C Data Interface's `ArrowArray` struct.
    let array = unsafe { ArrowArray::from_raw(std::mem::transmute::<arrow_array::ffi::FFI_ArrowArray, duckdb_neo::ffi::ArrowArray>(array)) };
    importer.append_consumed(array, true)?;
    while let Some(chunk) = importer.next_chunk()? {
        out.push_back(chunk);
    }
    Ok(())
}

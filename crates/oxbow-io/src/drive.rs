//! Async drivers that answer the core's requests from a [`Location`]:
//! opening a file ([`open`], [`drive_opening`]), splitting a table into
//! partitions ([`partitions`], [`plan`]), and filling a scan's byte ranges
//! ([`fill`]).

use std::collections::HashMap;
use std::sync::{Arc, Mutex};

use futures::future::try_join_all;
use oxbow_core::locus::LocusSet;
use oxbow_core::open::{Absence, Format, Object, Opened, Opening, Range, Receive, Role, Step};
use oxbow_core::options::Table;
use oxbow_core::partition::{Partition, PartitionPlan};
use oxbow_core::plan::{Plan, PlanOptions, Query};
use oxbow_core::scan::Scan;
use oxbow_core::source::{ByteRange, SparseBuffer, coalesce};

use crate::{Error, Location, Result};

/// Where a host finds one companion of the file it opens.
#[derive(Debug, Clone)]
pub enum Companion {
    /// The caller turned it off: the opening is told it was not looked for.
    Off,
    /// The caller named it: any failure to read it is an error.
    Named(Location),
    /// Locations derived from the file's name, in the order to try them
    /// (see `oxbow_core::open::candidates`); the first that exists is used.
    /// None when no name can be derived, as for a presigned URL.
    Candidates(Vec<Location>),
}

/// Open `main` as `format`. `companion` says where each companion the
/// format asks for is found. The main file's size is probed first, so
/// every request can be clipped to it.
pub async fn open(main: &Location, format: &dyn Format, companion: impl Fn(Role) -> Companion) -> Result<Arc<dyn Opened>> {
    let size = main.size().await?;
    drive_opening(main, size, format.open(Some(size))?, companion).await
}

/// Drive an opening, or a follow-up opening, of `main`, whose size is
/// `size`, to its result. The requests of each round are fetched at once.
pub async fn drive_opening<T>(main: &Location, size: u64, mut opening: Opening<T>, companion: impl Fn(Role) -> Companion) -> Result<T> {
    // A companion is read whole the first time it is asked for, and every
    // later request for it is answered from here.
    let mut found: HashMap<Role, std::result::Result<Vec<u8>, Absence>> = HashMap::new();
    loop {
        let requests = match opening.step()? {
            Step::Done(t) => return Ok(t),
            Step::Need(r) => r,
        };
        let roles: Vec<Role> = requests
            .iter()
            .filter_map(|r| match r.object {
                Object::Companion(role) if !found.contains_key(&role) => Some(role),
                _ => None,
            })
            .collect();
        let resolved = try_join_all(roles.iter().map(|&role| find(companion(role)))).await?;
        found.extend(roles.into_iter().zip(resolved));
        let spans: Vec<ByteRange> = requests
            .iter()
            .filter(|r| r.object == Object::Main)
            .map(|r| match r.range {
                Range::Whole => (0, size),
                Range::Span(s, e) => (s, e),
            })
            .collect();
        for (offset, bytes) in main.ranges(&spans, size).await? {
            opening.add(&Object::Main, offset, bytes);
        }
        opening.size(&Object::Main, size);
        for r in &requests {
            match &r.object {
                Object::Main => {}
                Object::Companion(role) => answer(&mut opening, &r.object, &found[role]),
                Object::Key(k) => return Err(Error::Invalid(format!("object_store openings do not read keys inside a location yet ({k})"))),
            }
        }
    }
}

/// Report a companion to the opening: its whole bytes and size, or why it
/// is absent.
fn answer<T>(opening: &mut Opening<T>, object: &Object, found: &std::result::Result<Vec<u8>, Absence>) {
    match found {
        Ok(bytes) => {
            opening.add(object, 0, bytes.clone());
            opening.size(object, bytes.len() as u64);
        }
        Err(why) => opening.absent(object, *why),
    }
}

/// Read a companion whole, or say why it is absent. A named companion that
/// cannot be read is an error. Each candidate is fetched directly, not
/// checked for existence first: a missing one is `NotFound`, a refused one
/// (S3 answers 403 for a missing key when the caller cannot list the
/// bucket) is `Denied`, and any other failure is an error.
async fn find(c: Companion) -> Result<std::result::Result<Vec<u8>, Absence>> {
    match c {
        Companion::Off => Ok(Err(Absence::NotLooked)),
        Companion::Named(loc) => Ok(Ok(loc.whole().await?)),
        Companion::Candidates(list) if list.is_empty() => Ok(Err(Absence::NotLooked)),
        Companion::Candidates(list) => {
            let mut why = Absence::NotFound;
            for loc in list {
                match loc.whole().await {
                    Ok(bytes) => return Ok(Ok(bytes)),
                    Err(Error::Store(object_store::Error::NotFound { .. })) => {}
                    Err(Error::Store(object_store::Error::PermissionDenied { .. } | object_store::Error::Unauthenticated { .. })) => why = Absence::Denied,
                    Err(e) => return Err(e),
                }
            }
            Ok(Err(why))
        }
    }
}

/// `table` split into at most `n` partitions, fetching the bytes the split
/// asks for into `source`, which a host keeps across calls (a bbi R-tree's
/// nodes, say). `None` when the table cannot split itself.
pub async fn partitions(main: &Location, size: u64, table: &dyn Table, n: usize, within: Option<&LocusSet>, source: &Mutex<SparseBuffer>) -> Result<Option<Vec<Partition>>> {
    // An R-tree is a handful of levels deep; this bound only stops a plan
    // that keeps asking.
    for _ in 0..32 {
        let plan = {
            let source = source.lock().unwrap_or_else(|e| e.into_inner());
            table.plan_partitions(n, within, &source)?
        };
        let ranges = match plan {
            PartitionPlan::Done(parts) => return Ok(parts),
            PartitionPlan::Need(r) => coalesce(r, 0),
        };
        let bytes = main.ranges(&ranges, size).await?;
        if bytes.is_empty() {
            return Err(Error::Invalid("the split asked for bytes past the end of the file".into()));
        }
        let mut source = source.lock().unwrap_or_else(|e| e.into_inner());
        for (offset, b) in bytes {
            source.insert(offset, b);
        }
        source.merge_adjacent();
    }
    Err(Error::Invalid("the split did not finish".into()))
}

/// The partitions of `query` on `table` (see `oxbow_core::plan`), fetching
/// the bytes the plan asks for into `source`, which a host keeps across
/// calls (a bbi R-tree's nodes, say).
pub async fn plan(main: &Location, size: u64, table: &dyn Table, query: &Query, opts: &PlanOptions, source: &Mutex<SparseBuffer>) -> Result<Vec<Partition>> {
    // An R-tree is a handful of levels deep; this bound only stops a plan
    // that keeps asking.
    for _ in 0..32 {
        let answer = {
            let source = source.lock().unwrap_or_else(|e| e.into_inner());
            oxbow_core::plan::plan(table, query, opts, &source)?
        };
        let ranges = match answer {
            Plan::Done(parts) => return Ok(parts),
            Plan::Need(r) => coalesce(r, 0),
        };
        let bytes = main.ranges(&ranges, size).await?;
        if bytes.is_empty() {
            return Err(Error::Invalid("the plan asked for bytes past the end of the file".into()));
        }
        let mut source = source.lock().unwrap_or_else(|e| e.into_inner());
        for (offset, b) in bytes {
            source.insert(offset, b);
        }
        source.merge_adjacent();
    }
    Err(Error::Invalid("the plan did not finish".into()))
}

/// Answer a scan's request: fetch `ranges`, clipped to `size`, and add
/// them to `scan`. A request wholly past the end is an error, since the
/// scan would ask again forever.
pub async fn fill(main: &Location, size: u64, scan: &mut dyn Scan, ranges: &[ByteRange]) -> Result<()> {
    let bytes = main.ranges(ranges, size).await?;
    if bytes.is_empty() {
        return Err(Error::Invalid(format!("the scan asked only for bytes past the end of {}", main.path)));
    }
    for (offset, b) in bytes {
        scan.add(offset, b);
    }
    Ok(())
}

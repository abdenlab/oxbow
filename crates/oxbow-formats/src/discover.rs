//! Discovering the keys that a file uses but does not declare: SAM tags,
//! VCF INFO keys and GFF or GTF attributes. Each of these formats offers a
//! catch-all column (`tags_other`, `info_other`, `attributes_other`) that
//! holds every undeclared key with its value as text. A [`Discovery`]
//! reads batches of that column and returns, for each key, a declaration
//! in the common form ([`FieldSpec`]) that the format accepts in place of
//! the catch-all.
//!
//! The host drives the scan, as for any other read. It opens a table with
//! the catch-all on (the option has the column's name), scans it with
//! only that column selected, and passes each batch to [`Discovery::add`].
//! It may stop after any number of rows, or read the whole file. A host
//! that scans partitions in parallel gives each its own `Discovery` and
//! combines them with [`Discovery::merge`].
//!
//! Which records to read is the core's choice, the same for every host.
//! The host calls [`Discovery::plan`] with the table's contigs, the
//! number of records wanted and what it can read ([`ProbeHost`]). It then
//! asks for each read with [`Discovery::next_probe`], runs the [`Probe`]
//! through its own read path, and passes the batches to
//! [`Discovery::add`]. With an index, the first `n` records are those of
//! each contig in turn, then the unplaced records; without one, the first
//! `n` records of the file.

use std::collections::{BTreeSet, HashMap, VecDeque};

use arrow_array::cast::AsArray;
use arrow_array::{Array, MapArray, RecordBatch, StringArray};
use serde::Serialize;

use crate::declare::{CommonType, FieldSpec};
use crate::open::Capabilities;
use crate::{Error, Result};

/// What a host can read for discovery: loci through an index
/// (`indexed`), the whole file in one scan (`whole`), and the unplaced
/// records on their own (`unplaced`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Deserialize)]
pub struct ProbeHost {
    pub indexed: bool,
    pub whole: bool,
    pub unplaced: bool,
}

/// One read of a discovery's plan, with the most rows to read (`None`
/// for every row it reaches).
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Probe {
    /// A locus, 0-based and half-open; `end: None` runs to the contig's
    /// end, for a contig whose length the file does not give.
    Locus { chrom: String, start: i64, end: Option<i64>, limit: Option<u64> },
    /// The unplaced records of an alignment file.
    Unplaced { limit: Option<u64> },
    /// The whole file, from its start.
    All { limit: Option<u64> },
}

/// A probe without its limit, which depends on the rows read before it.
#[derive(Debug, Clone)]
enum Step {
    Locus { chrom: String, start: i64, end: Option<i64> },
    Unplaced,
    All,
}

/// Which catch-all a discovery reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    SamTags,
    VcfInfo,
    Attributes,
}

/// What has been seen of one key.
#[derive(Debug, Clone)]
enum Seen {
    /// The SAM types of the key's values, from their type letters.
    Sam(BTreeSet<(CommonType, bool)>),
    /// A VCF INFO key: whether any value was given (a key with none is a
    /// Flag), the narrowest type that parses every value, and whether any
    /// value held a comma.
    Vcf { valued: bool, ty: Narrow, list: bool },
    /// A GFF or GTF attribute: whether some row gave it more than once.
    Attribute { list: bool },
}

/// The narrowest of the types a VCF reader parses text into.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Narrow {
    Int,
    Float,
    String,
}

impl Narrow {
    /// Widen to a type that also parses `v` as the VCF reader does: an
    /// `Integer` is an `i32` and a `Float` an `f32`.
    fn widen(self, v: &str) -> Self {
        let mut ty = self;
        if ty == Self::Int && v.parse::<i32>().is_err() {
            ty = Self::Float;
        }
        if ty == Self::Float && v.parse::<f32>().is_err() {
            ty = Self::String;
        }
        ty
    }

    fn common(self) -> CommonType {
        match self {
            Self::Int => CommonType::Int,
            Self::Float => CommonType::Float,
            Self::String => CommonType::String,
        }
    }
}

/// A key seen with values of more than one type, so that no declaration
/// holds every record. It stays in the catch-all.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Conflict {
    pub name: String,
    /// The types seen, as `"int"`, `"list of float"` and so on.
    pub types: Vec<String>,
}

/// The result of a discovery: a declaration for each key, in the order
/// the keys were first seen, and the keys that no declaration can hold.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Discovered {
    pub fields: Vec<FieldSpec>,
    pub conflicts: Vec<Conflict>,
}

/// An accumulator of the undeclared keys in a table's catch-all column.
#[derive(Debug, Clone)]
pub struct Discovery {
    kind: Kind,
    /// The keys in the order they were first seen.
    order: Vec<String>,
    seen: HashMap<String, Seen>,
    rows: u64,
    /// What the format's records allow.
    caps: Capabilities,
    /// The reads still to make, from the last `plan`.
    steps: VecDeque<Step>,
    /// The rows wanted by the last `plan`, counted from `planned_at`.
    wanted: Option<u64>,
    /// `rows` when the last `plan` was made.
    planned_at: u64,
}

impl Discovery {
    /// A discovery for a format by its registry name or alias: `bam`,
    /// `sam` and `cram` discover tags, `vcf` and `bcf` INFO keys, `gff`,
    /// `gff3` and `gtf` attributes. Other formats have no catch-all.
    pub fn new(format: &str) -> Result<Self> {
        let kind = match format {
            "bam" | "sam" | "cram" => Kind::SamTags,
            "vcf" | "bcf" => Kind::VcfInfo,
            "gff" | "gff3" | "gtf" => Kind::Attributes,
            _ => return Err(Error::InvalidInput(format!("{format} has no undeclared keys to discover"))),
        };
        let mut caps = crate::formats::formats()
            .into_iter()
            .find(|f| f.name() == format || f.aliases().contains(&format))
            .map(|f| f.capabilities())
            .ok_or_else(|| Error::InvalidInput(format!("{format} is not a format of this build")))?;
        if format == "sam" {
            // A SAM index (tabix or CSI with the SAM preset) keeps no
            // metadata of the unplaced records, so they cannot be read
            // through it (`SamTable::scan`, `Region::Unplaced`).
            caps.unplaced = false;
        }
        Ok(Self { kind, order: Vec::new(), seen: HashMap::new(), rows: 0, caps, steps: VecDeque::new(), wanted: None, planned_at: 0 })
    }

    /// Plan which records to read: the first `rows` records (`None` for
    /// every record) of a table with `contigs`, given as name and length
    /// (`None` when the file does not give it), or of `regions` when they
    /// are given, as `(chrom, start, end)`, 0-based and half-open, with
    /// `end: None` for the contig's end. A new plan replaces the last one,
    /// and its rows are counted from the rows read so far.
    ///
    /// - `rows == Some(0)`: nothing is read.
    /// - With `regions`: each region in order.
    /// - With an index (`host.indexed`, for a format whose records have a
    ///   locus): each contig in order, from 0 to its end, then the unplaced
    ///   records when the format has them and `host.unplaced` is set. For
    ///   every record, a host that reads the whole file (`host.whole`)
    ///   reads it in one scan instead, as it does a table with no
    ///   contigs.
    /// - Otherwise: the whole file from its start.
    ///
    /// An error when the host can read neither loci nor the whole file,
    /// or is given regions it cannot read.
    pub fn plan(&mut self, contigs: &[(String, Option<u64>)], rows: Option<u64>, host: ProbeHost, regions: Option<Vec<(String, i64, Option<i64>)>>) -> Result<()> {
        let loci = self.caps.regions && host.indexed;
        let unplaced = self.caps.unplaced && host.unplaced;
        let mut steps = VecDeque::new();
        if rows != Some(0) {
            if let Some(regions) = regions {
                if !loci {
                    return Err(Error::InvalidInput("this host cannot read regions of the file: it needs an index, and records with a locus".into()));
                }
                steps.extend(regions.into_iter().map(|(chrom, start, end)| Step::Locus { chrom, start, end }));
            } else if loci && !(host.whole && (rows.is_none() || contigs.is_empty())) {
                // A host that reads the whole file does so for every
                // record, and for a table with no contigs to read through.
                steps.extend(contigs.iter().map(|(chrom, length)| Step::Locus { chrom: chrom.clone(), start: 0, end: length.map(|l| l as i64) }));
                if unplaced {
                    steps.push_back(Step::Unplaced);
                }
            } else if host.whole {
                steps.push_back(Step::All);
            } else {
                return Err(Error::InvalidInput("this host cannot read the whole file, and has no index to read the contigs through".into()));
            }
        }
        self.steps = steps;
        self.wanted = rows;
        self.planned_at = self.rows;
        Ok(())
    }

    /// The next read of the plan, or `None` when the plan is done or the
    /// rows it wants have been added.
    pub fn next_probe(&mut self) -> Option<Probe> {
        let limit = match self.wanted {
            Some(n) => {
                let read = self.rows - self.planned_at;
                if read >= n {
                    self.steps.clear();
                    return None;
                }
                Some(n - read)
            }
            None => None,
        };
        Some(match self.steps.pop_front()? {
            Step::Locus { chrom, start, end } => Probe::Locus { chrom, start, end, limit },
            Step::Unplaced => Probe::Unplaced { limit },
            Step::All => Probe::All { limit },
        })
    }

    /// The catch-all column to select, which is also the name of the
    /// option that turns it on.
    pub fn column(&self) -> &'static str {
        match self.kind {
            Kind::SamTags => "tags_other",
            Kind::VcfInfo => "info_other",
            Kind::Attributes => "attributes_other",
        }
    }

    /// The rows read so far.
    pub fn rows(&self) -> u64 {
        self.rows
    }

    /// Read the catch-all column of `batch`, which may hold other columns
    /// too.
    pub fn add(&mut self, batch: &RecordBatch) -> Result<()> {
        let column = batch.column_by_name(self.column()).ok_or_else(|| Error::InvalidInput(format!("the batch has no {} column: open the table with {} on and select it", self.column(), self.column())))?;
        match self.kind {
            Kind::SamTags => self.add_sam(column.as_map_opt().ok_or_else(|| self.bad_type())?),
            Kind::VcfInfo => self.add_vcf(column.as_map_opt().ok_or_else(|| self.bad_type())?),
            Kind::Attributes => self.add_attributes(column.as_list_opt::<i32>().ok_or_else(|| self.bad_type())?)?,
        }
        self.rows += batch.num_rows() as u64;
        Ok(())
    }

    fn bad_type(&self) -> Error {
        Error::InvalidInput(format!("the {} column does not have the catch-all's type", self.column()))
    }

    fn entry(&mut self, key: &str, fresh: impl FnOnce() -> Seen) -> &mut Seen {
        if !self.seen.contains_key(key) {
            self.order.push(key.to_string());
            self.seen.insert(key.to_string(), fresh());
        }
        self.seen.get_mut(key).unwrap()
    }

    /// Tags as `type:value` text (`i:42`, `B:f,1.5,2`): the type comes
    /// from the letter, as SAM declares it.
    fn add_sam(&mut self, map: &MapArray) {
        let (keys, values) = (map.keys().as_string::<i32>(), map.values().as_string::<i32>());
        for i in live_entries(map) {
            let text = if values.is_null(i) { "" } else { values.value(i) };
            let (letter, rest) = text.split_once(':').unwrap_or((text, ""));
            let ty = match letter {
                "B" => (if rest.starts_with('f') { CommonType::Float } else { CommonType::Int }, true),
                "i" => (CommonType::Int, false),
                "f" => (CommonType::Float, false),
                "H" => (CommonType::Bytes, false),
                _ => (CommonType::String, false),
            };
            if let Seen::Sam(types) = self.entry(keys.value(i), || Seen::Sam(BTreeSet::new())) {
                types.insert(ty);
            }
        }
    }

    /// INFO keys with their text values, or a null value for a key given
    /// bare. List elements `.` and empty ones are missing values and say
    /// nothing about the type.
    fn add_vcf(&mut self, map: &MapArray) {
        let (keys, values) = (map.keys().as_string::<i32>(), map.values().as_string::<i32>());
        for i in live_entries(map) {
            let value = (!values.is_null(i)).then(|| values.value(i));
            if let Seen::Vcf { valued, ty, list } = self.entry(keys.value(i), || Seen::Vcf { valued: false, ty: Narrow::Int, list: false }) {
                let Some(text) = value else { continue };
                *valued = true;
                *list |= text.contains(',');
                for part in text.split(',').filter(|p| !p.is_empty() && *p != ".") {
                    *ty = ty.widen(part);
                }
            }
        }
    }

    /// Attributes as a list of key and value pairs per row; a key given
    /// more than once in a row is a list.
    fn add_attributes(&mut self, list: &arrow_array::ListArray) -> Result<()> {
        let pairs = list.values().as_struct_opt().ok_or_else(|| self.bad_type())?;
        let keys: &StringArray = pairs.column_by_name("key").and_then(|c| c.as_string_opt::<i32>()).ok_or_else(|| self.bad_type())?;
        let offsets = list.value_offsets();
        let mut counts: HashMap<&str, usize> = HashMap::new();
        for row in 0..list.len() {
            if list.is_null(row) {
                continue;
            }
            counts.clear();
            for i in offsets[row] as usize..offsets[row + 1] as usize {
                *counts.entry(keys.value(i)).or_default() += 1;
            }
            // Visit the keys in their order in the row, so that the order
            // of first sight does not depend on the hash map.
            for i in offsets[row] as usize..offsets[row + 1] as usize {
                let key = keys.value(i);
                let many = counts[key] > 1;
                if let Seen::Attribute { list } = self.entry(key, || Seen::Attribute { list: false }) {
                    *list |= many;
                }
            }
        }
        Ok(())
    }

    /// Add what `other` has seen of the same format, as if its batches had
    /// come after this one's. The keys only `other` saw follow this one's.
    pub fn merge(&mut self, other: Discovery) -> Result<()> {
        if other.kind != self.kind {
            return Err(Error::InvalidInput("cannot merge discoveries of different catch-alls".into()));
        }
        self.rows += other.rows;
        let mut theirs = other.seen;
        for key in other.order {
            let seen = theirs.remove(&key).unwrap();
            match (self.entry(&key, || seen.clone()), seen) {
                (Seen::Sam(a), Seen::Sam(b)) => a.extend(b),
                (Seen::Vcf { valued, ty, list }, Seen::Vcf { valued: v, ty: t, list: l }) => {
                    *valued |= v;
                    *ty = (*ty).max(t);
                    *list |= l;
                }
                (Seen::Attribute { list }, Seen::Attribute { list: l }) => *list |= l,
                _ => unreachable!("one kind per discovery"),
            }
        }
        Ok(())
    }

    /// A declaration for each key that one type holds, in the order the
    /// keys were first seen, and the conflicts.
    pub fn finish(&self) -> Discovered {
        let mut fields = Vec::new();
        let mut conflicts = Vec::new();
        for name in &self.order {
            let field = |ty, list| FieldSpec { name: name.clone(), ty, list };
            match &self.seen[name] {
                Seen::Sam(types) if types.len() == 1 => {
                    let &(ty, list) = types.iter().next().unwrap();
                    fields.push(field(ty, list));
                }
                Seen::Sam(types) => conflicts.push(Conflict { name: name.clone(), types: types.iter().map(|&(ty, list)| describe(ty, list)).collect() }),
                Seen::Vcf { valued: false, .. } => fields.push(field(CommonType::Bool, false)),
                Seen::Vcf { ty, list, .. } => fields.push(field(ty.common(), *list)),
                Seen::Attribute { list } => fields.push(field(CommonType::String, *list)),
            }
        }
        Discovered { fields, conflicts }
    }
}

/// The indices into a map's entries that belong to rows that are not null.
fn live_entries(map: &MapArray) -> impl Iterator<Item = usize> + '_ {
    let offsets = map.value_offsets();
    (0..map.len()).filter(move |&row| !map.is_null(row)).flat_map(move |row| offsets[row] as usize..offsets[row + 1] as usize)
}

fn describe(ty: CommonType, list: bool) -> String {
    let name = match ty {
        CommonType::String => "string",
        CommonType::Int => "int",
        CommonType::Float => "float",
        CommonType::Bool => "bool",
        CommonType::Bytes => "bytes",
    };
    if list { format!("list of {name}") } else { name.to_string() }
}

//! What the formats' declarations hold: the common declaration form
//! (`FieldSpec`), VCF's keys (`KeySpec`, `KeyDef`, `Ty`), the genotype
//! layouts, and BED's schemas. The field names are the Python names;
//! JavaScript sees them in camelCase.

use serde::de::{self, Deserializer};
use serde::{Deserialize, Serialize};

use crate::{Error, Result};

/// The common declaration form, which every keyed reader accepts beside its
/// native one: a name, a logical type, and whether the field holds a list.
/// Each format fixes the physical width (`int` is `Int32` in VCF, `Int64`
/// for SAM tags); a type the format cannot hold is refused, never coerced.
/// Deserializes from `{"name": "DP", "type": "int", "list": false}`;
/// `key` is accepted for `name`.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FieldSpec {
    #[serde(alias = "key")]
    pub name: String,
    #[serde(rename = "type")]
    pub ty: CommonType,
    #[serde(default)]
    pub list: bool,
}

/// The logical types of the common declaration form.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum CommonType {
    #[serde(alias = "str")]
    String,
    Int,
    Float,
    Bool,
    Bytes,
}

impl FieldSpec {
    fn refuse(&self, format: &str) -> String {
        let (one, many) = match self.ty {
            CommonType::String => ("a string", "strings"),
            CommonType::Int => ("an integer", "integers"),
            CommonType::Float => ("a float", "floats"),
            CommonType::Bool => ("a boolean", "booleans"),
            CommonType::Bytes => ("bytes", "byte strings"),
        };
        let what = if self.list { format!("a list of {many}") } else { one.to_string() };
        format!("{format} cannot hold {:?} as {what}", self.name)
    }

    /// As a VCF key: `int` is `Integer`, `float` `Float`, `string` `String`,
    /// `bool` a `Flag` (never a list); VCF has no bytes.
    pub fn to_vcf(&self) -> std::result::Result<KeyDef, String> {
        let ty = match (self.ty, self.list) {
            (CommonType::String, _) => Ty::String,
            (CommonType::Int, _) => Ty::Integer,
            (CommonType::Float, _) => Ty::Float,
            (CommonType::Bool, false) => Ty::Flag,
            _ => return Err(self.refuse("VCF")),
        };
        Ok(KeyDef { key: self.name.clone(), list: self.list, ty, caller_typed: true })
    }

    /// As a SAM type code: `string` is `Z` (which matches `A` too), `int` is
    /// `i` or `B:i`, `float` `f` or `B:f`, `bytes` `H`; SAM has no lists of
    /// strings or bytes, and no booleans.
    pub fn to_sam_code(&self) -> std::result::Result<String, String> {
        Ok(match (self.ty, self.list) {
            (CommonType::String, false) => "Z",
            (CommonType::Int, false) => "i",
            (CommonType::Int, true) => "B:i",
            (CommonType::Float, false) => "f",
            (CommonType::Float, true) => "B:f",
            (CommonType::Bytes, false) => "H",
            _ => return Err(self.refuse("SAM")),
        }
        .to_string())
    }

    /// As a GFF or GTF attribute: only strings, one or a list.
    pub fn to_gff_list(&self) -> std::result::Result<bool, String> {
        match self.ty {
            CommonType::String => Ok(self.list),
            _ => Err(self.refuse("GFF")),
        }
    }
}

/// The scalar type of a declared key (SAM tags carry their
/// own type letter instead).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "PascalCase")]
pub enum Ty {
    Integer,
    Float,
    Flag,
    #[serde(alias = "Character")]
    #[serde(alias = "Str")]
    String,
}

/// A declared INFO, FORMAT or attribute key with its cardinality and type.
/// It holds what the common form holds: VCF's `Number` is reduced to
/// whether the key is a list, and its types map one to one onto `string`,
/// `int`, `float` and `bool`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KeyDef {
    pub key: String,
    /// More than one value per record (`Number` other than `0` or `1`).
    pub list: bool,
    pub ty: Ty,
    /// Declared by the caller rather than the header: values arrive as
    /// text and are parsed to the declared type.
    pub caller_typed: bool,
}

impl KeyDef {
    /// The key in the common form: `Integer` is `int`, `Float` `float`,
    /// `String` `string`, and a `Flag` is `bool`.
    pub fn to_common(&self) -> FieldSpec {
        let ty = match self.ty {
            Ty::Integer => CommonType::Int,
            Ty::Float => CommonType::Float,
            Ty::String => CommonType::String,
            Ty::Flag => CommonType::Bool,
        };
        FieldSpec { name: self.key.clone(), ty, list: self.list }
    }
}

/// A variable field: by name, when the source declares it, or declared
/// here with a cardinality and a type when it does not. Deserializes from
/// `"DP"`, `["XX", "A", "Float"]` or `{"key": "XX", "number": "A", "type":
/// "Float"}`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum KeySpec {
    Named(String),
    Typed(KeyDef),
}

impl KeySpec {
    pub fn key(&self) -> &str {
        match self {
            Self::Named(k) => k,
            Self::Typed(d) => &d.key,
        }
    }
}

impl<'de> Deserialize<'de> for KeySpec {
    fn deserialize<D: Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        #[derive(Deserialize)]
        struct Obj {
            key: String,
            #[serde(default = "one")]
            number: String,
            #[serde(rename = "type")]
            ty: Ty,
        }
        fn one() -> String {
            "1".into()
        }
        #[derive(Deserialize)]
        #[serde(untagged)]
        enum Raw {
            Name(String),
            Tuple(String, String, Ty),
            Common(FieldSpec),
            Object(Obj),
        }
        // Read through a JSON value, so that an entry of no known form is
        // reported as itself, with the forms that are accepted.
        let value = serde_json::Value::deserialize(d)?;
        let raw = Raw::deserialize(&value).map_err(|_| {
            de::Error::custom(format!(
                "a key is a name (\"DP\"), (key, Number, Type) with a VCF Type such as (\"XX\", \"A\", \"Float\"), \
                 {{\"key\": ..., \"number\": ..., \"type\": ...}}, or {{\"name\": ..., \"type\": ..., \"list\": ...}} \
                 with type \"string\", \"int\", \"float\" or \"bool\"; got {value}"
            ))
        })?;
        Ok(match raw {
            Raw::Name(k) => KeySpec::Named(k),
            Raw::Common(spec) => KeySpec::Typed(spec.to_vcf().map_err(de::Error::custom)?),
            Raw::Tuple(key, number, ty) => KeySpec::Typed(KeyDef { key, list: !matches!(number.as_str(), "0" | "1"), ty, caller_typed: true }),
            Raw::Object(o) => KeySpec::Typed(KeyDef { key: o.key, list: !matches!(o.number.as_str(), "0" | "1"), ty: o.ty, caller_typed: true }),
        })
    }
}

/// Which per-sample layout to emit. The field-major layouts
/// are the `genotypes` column, the sample-major ones `samples`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GenotypeLayout {
    /// `genotypes`, one list per FORMAT key with one element per sample.
    #[default]
    Field,
    /// `samples`, a list with one struct per sample.
    Sample,
    /// `genotypes` as a struct per FORMAT key with one field per sample,
    /// named by the sample.
    FieldStruct,
    /// `samples` as a struct with one field per sample, named by the sample,
    /// each a struct of FORMAT keys.
    SampleStruct,
}

/// How a BED-shaped source's columns are declared:
/// `"bedN"` (the standard columns), `"bedN+"` (plus `rest`), `"bedN+M"` (plus
/// `M` string attributes named `BEDN+1`…`BEDN+M`), case-insensitive; a named set (`"narrowPeak"`,
/// `"broadPeak"`, `"gappedPeak"`, `"bedGraph"`), or `"autosql"` (a bigBed's
/// own declaration).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BedSchema {
    Layout(crate::bed::BedLayout),
    AutoSql,
}

impl Default for BedSchema {
    fn default() -> Self {
        Self::Layout(crate::bed::BedLayout::standard(3, true))
    }
}

impl BedSchema {
    pub fn parse(s: &str) -> Result<Self> {
        use crate::bed::BedLayout;
        if s.eq_ignore_ascii_case("autosql") {
            return Ok(Self::AutoSql);
        }
        if let Some(layout) = BedLayout::named(s) {
            return Ok(Self::Layout(layout));
        }
        // `bed6+2` and `BED6+2` alike, as oxbow spells them.
        let lower = s.to_ascii_lowercase();
        let bad = || Error::InvalidInput(format!("a BED schema is bedN, bedN+, bedN+M, a named set (narrowPeak, broadPeak, gappedPeak, bedGraph) or autosql, not {s:?}"));
        let body = lower.strip_prefix("bed").ok_or_else(bad)?;
        let (n, extra) = match body.split_once('+') {
            Some((n, m)) => (n, Some(m)),
            None => (body, None),
        };
        let standard: usize = n.parse().map_err(|_| bad())?;
        if !(3..=12).contains(&standard) {
            return Err(Error::InvalidInput(format!("a BED declaration has 3 to 12 standard columns, not {standard}")));
        }
        Ok(Self::Layout(match extra {
            None => BedLayout::standard(standard, false),
            Some("") => BedLayout::standard(standard, true),
            Some(m) => {
                let m: usize = m.parse().map_err(|_| bad())?;
                let ty = crate::ptype::PType::parse("string").expect("a valid type");
                // oxbow's names: `BED6+1`, `BED6+2`, … say both the column's
                // position and how the line was read.
                let attrs = (1..=m).map(|i| crate::generic::FieldDecl { name: format!("BED{standard}+{i}"), ty }).collect();
                BedLayout { standard, attrs, rest: false }
            }
        }))
    }
}

impl<'de> Deserialize<'de> for BedSchema {
    fn deserialize<D: Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        BedSchema::parse(&String::deserialize(d)?).map_err(de::Error::custom)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::options::{Coords, Select};

    #[test]
    fn select_and_keyspec_deserialize() {
        let all: Select<KeySpec> = serde_json::from_str("\"*\"").unwrap();
        assert_eq!(all, Select::All);
        let none: Select<KeySpec> = serde_json::from_str("null").unwrap();
        assert_eq!(none, Select::Omit);
        let some: Select<KeySpec> = serde_json::from_str(r#"["DP", ["XX", "A", "Float"], {"key": "YY", "type": "Integer"}]"#).unwrap();
        let Select::Some(v) = some else { panic!() };
        assert_eq!(v[0], KeySpec::Named("DP".into()));
        assert_eq!(v[1], KeySpec::Typed(KeyDef { key: "XX".into(), list: true, ty: Ty::Float, caller_typed: true }));
        assert_eq!(v[2], KeySpec::Typed(KeyDef { key: "YY".into(), list: false, ty: Ty::Integer, caller_typed: true }));
        assert!(serde_json::from_str::<Select<KeySpec>>("\"all\"").is_err());
        assert_eq!(BedSchema::parse("bed6+").unwrap(), BedSchema::Layout(crate::bed::BedLayout::standard(6, true)));
        assert_eq!(BedSchema::parse("bed12").unwrap(), BedSchema::Layout(crate::bed::BedLayout::standard(12, false)));
        let BedSchema::Layout(l) = BedSchema::parse("BED6+2").unwrap() else { panic!() };
        assert_eq!((l.standard, l.attrs.len(), l.rest), (6, 2, false));
        assert_eq!(l.attrs.iter().map(|a| a.name.as_str()).collect::<Vec<_>>(), ["BED6+1", "BED6+2"]);
        assert_eq!(BedSchema::parse("Bed3+").unwrap(), BedSchema::parse("bed3+").unwrap());
        let BedSchema::Layout(l) = BedSchema::parse("narrowPeak").unwrap() else { panic!() };
        assert_eq!(l.attrs.iter().map(|a| a.name.as_str()).collect::<Vec<_>>(), ["signal_value", "p_value", "q_value", "peak"]);
        assert!(BedSchema::parse("bed2").is_err());
        assert_eq!(serde_json::from_str::<Coords>("\"11\"").unwrap(), Coords::OneBased);
    }
}

#[cfg(test)]
mod field_spec_tests {
    use super::*;

    #[test]
    fn common_form_translates_or_refuses() {
        let spec = |j: &str| serde_json::from_str::<FieldSpec>(j).unwrap();
        let vcf = spec(r#"{"name": "AF", "type": "float", "list": true}"#).to_vcf().unwrap();
        assert_eq!((vcf.key.as_str(), vcf.list, vcf.ty), ("AF", true, Ty::Float));
        assert_eq!(spec(r#"{"key": "XS", "type": "int"}"#).to_sam_code().unwrap(), "i");
        assert_eq!(spec(r#"{"name": "ML", "type": "int", "list": true}"#).to_sam_code().unwrap(), "B:i");
        assert!(spec(r#"{"name": "X", "type": "bytes"}"#).to_vcf().unwrap_err().contains("VCF"));
        assert!(spec(r#"{"name": "X", "type": "string", "list": true}"#).to_sam_code().unwrap_err().contains("SAM"));
        assert!(spec(r#"{"name": "X", "type": "int"}"#).to_gff_list().unwrap_err().contains("GFF"));
        assert!(serde_json::from_str::<FieldSpec>(r#"{"name": "X", "type": "Integer"}"#).is_err(), "a VCF Type is the native form");
        // Through each reader's native deserializer.
        let k: KeySpec = serde_json::from_str(r#"{"name": "DP", "type": "int"}"#).unwrap();
        assert!(matches!(k, KeySpec::Typed(KeyDef { ty: Ty::Integer, list: false, .. })));
        let k: KeySpec = serde_json::from_str(r#"{"key": "DP", "number": "1", "type": "Integer"}"#).unwrap();
        assert!(matches!(k, KeySpec::Typed(KeyDef { ty: Ty::Integer, .. })));
        assert!(serde_json::from_str::<KeySpec>(r#"{"name": "X", "type": "bytes"}"#).is_err());
    }
}

use std::collections::{BTreeMap, btree_map::Entry};
use std::path::Path;

use anyhow::{Context, Result, ensure};
use bstr::{BStr, BString, ByteSlice};
use noodles_core::Region;
use noodles_sam::{Header, header::record::value::map::reference_sequence::tag::MD5_CHECKSUM};

use crate::dict::{ReferenceMd5, md5_of};
use crate::faidx::RefCache;

#[derive(Default)]
pub(crate) struct ReferenceDictionary {
    entries: BTreeMap<BString, Reference>,
}

struct Reference {
    length: u64,
    checksum: Option<BString>,
    missing_checksum: bool,
}

impl ReferenceDictionary {
    pub(crate) fn from_headers<'a>(headers: impl IntoIterator<Item = &'a Header>) -> Result<Self> {
        let mut dictionary = Self::default();
        for header in headers {
            dictionary.add_header(header)?;
        }
        Ok(dictionary)
    }

    pub(crate) fn add_header(&mut self, header: &Header) -> Result<()> {
        for (name, seq) in header.reference_sequences() {
            let length = usize::from(seq.length()) as u64;
            let checksum = seq.other_fields().get(&MD5_CHECKSUM);
            if let Some(value) = checksum {
                ensure!(
                    value.len() == 32 && value.iter().all(u8::is_ascii_hexdigit),
                    "@SQ {name}: malformed M5 checksum {value}"
                );
            }
            match self.entries.entry(name.clone()) {
                Entry::Vacant(entry) => {
                    entry.insert(Reference {
                        length,
                        checksum: checksum.cloned(),
                        missing_checksum: checksum.is_none(),
                    });
                }
                Entry::Occupied(mut entry) => {
                    let expected = entry.get_mut();
                    ensure!(
                        length == expected.length,
                        "@SQ {name}: conflicting lengths {} and {length}",
                        expected.length
                    );
                    match (expected.checksum.as_ref(), checksum) {
                        (Some(first), Some(current)) => ensure!(
                            first.eq_ignore_ascii_case(current),
                            "@SQ {name}: conflicting M5 checksums {first} and {current}"
                        ),
                        (None, Some(current)) => expected.checksum = Some(current.clone()),
                        (_, None) => expected.missing_checksum = true,
                    }
                }
            }
        }
        Ok(())
    }

    pub(crate) fn warn_unverified(&self, command: &str) {
        let missing = self
            .entries
            .values()
            .filter(|entry| entry.missing_checksum)
            .count();
        if missing > 0 {
            eprintln!(
                "[kira-bam {command}] warning: sequence identity unverified for {missing} reference(s) with missing @SQ M5"
            );
        }
    }

    // Avoid assigning a verified identity to a combined reference when at
    // least one participating header did not declare it.
    pub(crate) fn remove_unverified_checksums(&self, header: &mut Header) {
        for (name, seq) in header.reference_sequences_mut() {
            if self
                .entries
                .get(name)
                .is_some_and(|entry| entry.missing_checksum)
            {
                seq.other_fields_mut().shift_remove(&MD5_CHECKSUM);
            }
        }
    }

    pub(crate) fn validate_fasta(&self, fasta: &mut RefCache, command: &str) -> Result<()> {
        for (name, expected) in &self.entries {
            let fasta_name = std::str::from_utf8(name)?;
            expected.check_length(name.as_bstr(), fasta.reference_length(fasta_name))?;
            if expected.checksum.is_some() {
                // M5 covers the entire contig, even for a regional query.
                let mut digest = ReferenceMd5::new();
                let mut start = 0;
                while start < expected.length {
                    let bases = fasta
                        .bases_from(fasta_name, usize::try_from(start)?)?
                        .with_context(|| format!("@SQ {name}: missing from reference FASTA"))?;
                    digest.update(bases);
                    start += bases.len() as u64;
                }
                expected.check_checksum(name.as_bstr(), &digest.finish())?;
            }
        }
        self.warn_unverified(command);
        Ok(())
    }

    #[cfg(feature = "kref")]
    pub(crate) fn validate_kref(
        &self,
        db: &kira_reference::ReferenceDb,
        command: &str,
    ) -> Result<()> {
        let lengths = db.contigs().collect::<Result<BTreeMap<_, _>, _>>()?;
        let mut bases = Vec::new();
        for (name, expected) in &self.entries {
            let text = std::str::from_utf8(name)?;
            expected.check_length(name.as_bstr(), lengths.get(text).copied().flatten())?;
            if expected.checksum.is_some() {
                let mut digest = ReferenceMd5::new();
                let mut start = 0;
                while start < expected.length {
                    let end = expected.length.min(start + 64 * 1024);
                    bases.clear();
                    db.copy_sequence(text, kira_reference::Interval::new(start, end)?, &mut bases)?;
                    digest.update(&bases);
                    start = end;
                }
                expected.check_checksum(name.as_bstr(), &digest.finish())?;
            }
        }
        self.warn_unverified(command);
        Ok(())
    }

    pub(crate) fn validate_fasta_path(&self, path: &Path, command: &str) -> Result<()> {
        if !matches!(
            path.extension().and_then(|ext| ext.to_str()),
            Some("gz" | "bgz")
        ) {
            return self.validate_fasta(&mut RefCache::open(path)?, command);
        }

        // CRAM accepts an indexed BGZF FASTA through noodles. Use the same
        // index offsets and data source for validation.
        let mut fasta = noodles_fasta::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .with_context(|| format!("open indexed FASTA {}", path.display()))?;
        for (name, expected) in &self.entries {
            let mut matches = fasta
                .index()
                .as_ref()
                .iter()
                .filter(|entry| entry.name() == name.as_bstr());
            expected.check_length(name.as_bstr(), matches.next().map(|entry| entry.length()))?;
            ensure!(matches.next().is_none(), "duplicate FASTA reference {name}");
            if expected.checksum.is_some() {
                let seq = fasta.query(&Region::new(name.clone(), ..))?;
                expected.check_checksum(name.as_bstr(), &md5_of(seq.sequence().as_ref()))?;
            }
        }
        self.warn_unverified(command);
        Ok(())
    }
}

impl Reference {
    fn check_length(&self, name: &BStr, actual: Option<u64>) -> Result<()> {
        let actual = actual.with_context(|| format!("@SQ {name}: missing from reference FASTA"))?;
        ensure!(
            actual == self.length,
            "@SQ {name}: LN {} differs from FASTA length {actual}",
            self.length
        );
        Ok(())
    }

    fn check_checksum(&self, name: &BStr, actual: &str) -> Result<()> {
        if let Some(checksum) = &self.checksum {
            ensure!(
                checksum.eq_ignore_ascii_case(actual.as_bytes()),
                "@SQ {name}: M5 {checksum} differs from FASTA checksum {actual}"
            );
        }
        Ok(())
    }
}

pub(crate) fn validate_fasta_path(header: &Header, path: &Path, command: &str) -> Result<()> {
    ReferenceDictionary::from_headers([header])?.validate_fasta_path(path, command)
}

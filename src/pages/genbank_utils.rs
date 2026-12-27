use super::table_cast::py_splitlines;

fn first_token_after<'a>(line: &'a str, prefix: &str) -> Option<&'a str> {
    line.strip_prefix(prefix)?.split_whitespace().next()
}

fn all_digits(value: &str) -> bool {
    !value.is_empty() && value.chars().all(|character| character.is_ascii_digit())
}

/// Tracks the identifiers Biopython uses for a GenBank/GenPept record.
///
/// Biopython's `GenBankScanner` sets `record.id` to the first ACCESSION,
/// updates it with a version suffix from VERSION, and falls back to the LOCUS
/// name. When VERSION names a different accession, the first ACCESSION still
/// wins and only the version number from VERSION is appended.
#[derive(Default)]
pub(crate) struct GenBankIdTracker {
    locus: Option<String>,
    first_accession: Option<String>,
    sequence_version: Option<String>,
    version_override: Option<String>,
}

impl GenBankIdTracker {
    pub(crate) fn set_locus(&mut self, locus: Option<&str>) {
        if let Some(locus) = locus {
            self.locus = Some(locus.to_string());
        }
    }

    pub(crate) fn feed_line(&mut self, line: &str) {
        if let Some(accession) = first_token_after(line, "ACCESSION") {
            if self.first_accession.is_none() {
                self.first_accession = Some(accession.to_string());
            }
            return;
        }
        let Some(version) = first_token_after(line, "VERSION") else {
            return;
        };
        if let Some((accession, suffix)) = version.split_once('.') {
            if !accession.is_empty() && all_digits(suffix) {
                if self.first_accession.is_none() {
                    self.first_accession = Some(accession.to_string());
                }
                self.sequence_version = Some(suffix.to_string());
            } else {
                self.version_override = Some(version.to_string());
            }
        } else {
            self.version_override = Some(version.to_string());
        }
    }

    pub(crate) fn finish(&self) -> String {
        if let Some(version) = &self.version_override {
            return version.clone();
        }
        let base = if let Some(accession) = &self.first_accession {
            accession.clone()
        } else if let Some(locus) = &self.locus {
            locus.clone()
        } else {
            "Unnamed".to_string()
        };
        if let Some(version) = &self.sequence_version {
            if !base.contains('.') {
                return format!("{base}.{version}");
            }
        }
        base
    }
}

fn is_genbank_record_start(line: &str) -> bool {
    line.starts_with("LOCUS")
}

pub(crate) fn record_ids_from_genbank(text: &str) -> Vec<String> {
    let mut ids = Vec::new();
    let mut current: Option<GenBankIdTracker> = None;
    for line in py_splitlines(text) {
        if is_genbank_record_start(&line) {
            if let Some(tracker) = current.take() {
                ids.push(tracker.finish());
            }
            let mut tracker = GenBankIdTracker::default();
            tracker.set_locus(first_token_after(&line, "LOCUS"));
            current = Some(tracker);
            continue;
        }
        if line.trim() == "//" {
            if let Some(tracker) = current.take() {
                ids.push(tracker.finish());
            }
            continue;
        }
        if let Some(tracker) = current.as_mut() {
            tracker.feed_line(&line);
        }
    }
    if let Some(tracker) = current {
        ids.push(tracker.finish());
    }
    ids
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ids_follow_biopython_version_accession_locus_precedence() {
        let text = "LOCUS       NP_000240              100 aa            linear   PRI 01-JAN-2020\nACCESSION   NP_000240\nVERSION     NP_000240.1\nORIGIN\n//\nLOCUS       ACCN1                  100 bp    DNA\nACCESSION   ACCN1 ACCN2\nORIGIN\n//\nLOCUS       LOCUSONLY              100 bp    DNA\nORIGIN\n//\n";
        assert_eq!(
            record_ids_from_genbank(text),
            vec!["NP_000240.1", "ACCN1", "LOCUSONLY"]
        );
    }

    #[test]
    fn different_version_accession_keeps_first_accession_and_version_number() {
        let text = "LOCUS       ABC123                  10 bp    DNA\nACCESSION   ACC999\nVERSION     VER777.2\nORIGIN\n//\n";
        assert_eq!(record_ids_from_genbank(text), vec!["ACC999.2"]);
    }
}

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::gxf_id_prefix::prefix_gxf;
use super::gxf_io::{
    GxfRecord, detect_gxf_type, parse_gxf_records, parse_python_int, read_gxf_text,
};
use super::gxf_representative_gxf::representative_gxf;
use super::orf_utils::{reverse_complement, translate_sequence, wrap_sequence};
use super::python_stem::{python_basename, python_dirname};
use super::table_cast::py_splitlines;

const PREFIX: &str = "[GAInit]";
const DEFAULT_ATTACH: &str = "(.*exon.*)|(.*UTR.*)";

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
            let path =
                std::env::temp_dir().join(format!("gntools-gainit-{}-{}", std::process::id(), id));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self { path }),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
                    last_error = Some(error);
                }
                Err(error) => return Err(error.to_string()),
            }
        }
        Err(last_error
            .map(|error| error.to_string())
            .unwrap_or_else(|| "could not create a temporary directory".to_string()))
    }

    fn join(&self, name: &str) -> PathBuf {
        self.path.join(name)
    }
}

impl Drop for TempWorkspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

#[derive(Debug, Clone)]
pub(crate) struct GenomeAnalysisInitStats {
    pub(crate) genome: String,
    pub(crate) cds: String,
    pub(crate) pep: String,
    pub(crate) gxf: String,
    pub(crate) cds_count: usize,
}

#[derive(Debug, Clone)]
struct FastaRecord {
    header: String,
    body: Vec<String>,
}

fn fasta_identifier(header: &str) -> String {
    let header = header.strip_prefix('>').unwrap_or(header);
    header
        .trim_start()
        .split_whitespace()
        .next()
        .unwrap_or("")
        .to_string()
}

fn read_genome(path: &Path) -> Result<(Vec<FastaRecord>, HashMap<String, String>), String> {
    if !path.is_file() {
        return Err(format!("Genome FASTA not found: {}", path.display()));
    }
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes).into_owned();
    let mut records = Vec::new();
    let mut header: Option<String> = None;
    let mut body: Vec<String> = Vec::new();
    for line in py_splitlines(&text) {
        if line.starts_with('>') {
            if let Some(previous) = header.take() {
                records.push(FastaRecord {
                    header: previous,
                    body: std::mem::take(&mut body),
                });
            }
            header = Some(line.to_string());
        } else if header.is_some() {
            body.push(line.to_string());
        }
    }
    if let Some(previous) = header {
        records.push(FastaRecord {
            header: previous,
            body,
        });
    }
    if records.is_empty() {
        return Err("No FASTA records were found in the genome.".to_string());
    }
    let mut sequences = HashMap::new();
    for record in &records {
        let identifier = fasta_identifier(&record.header);
        let sequence: String = record
            .body
            .iter()
            .flat_map(|line| line.trim().chars())
            .collect();
        sequences.insert(identifier, sequence);
    }
    Ok((records, sequences))
}

fn write_prefixed_fasta(records: &[FastaRecord], path: &Path, prefix: &str) -> Result<(), String> {
    let mut output = String::new();
    for record in records {
        output.push('>');
        output.push_str(prefix);
        output.push_str(&fasta_identifier(&record.header));
        output.push('\n');
        for line in &record.body {
            output.push_str(line);
            output.push('\n');
        }
    }
    fs::write(path, output).map_err(|error| error.to_string())
}

fn strip_suffix_case_insensitive<'a>(value: &'a str, suffixes: &[&str]) -> &'a str {
    let lower = value.to_ascii_lowercase();
    for suffix in suffixes {
        if lower.ends_with(suffix) {
            return &value[..value.len() - suffix.len()];
        }
    }
    value
}

fn genome_stem(path: &Path) -> String {
    let text = path.to_string_lossy();
    let basename = python_basename(&text);
    strip_suffix_case_insensitive(basename, &[".fasta", ".fna"]).to_string()
}

fn gxf_stem(path: &Path) -> String {
    let text = path.to_string_lossy();
    let basename = python_basename(&text);
    strip_suffix_case_insensitive(basename, &[".gff3", ".gtf3", ".gff", ".gtf"]).to_string()
}

fn attribute_first<'a>(attributes: &'a [(String, Vec<String>)], keys: &[&str]) -> Option<&'a str> {
    for key in keys {
        if let Some((_, values)) = attributes
            .iter()
            .find(|(existing, _)| existing.as_str() == *key)
        {
            if let Some(value) = values.first() {
                return Some(value.as_str());
            }
        }
    }
    None
}

fn python_slice(characters: &[char], start: i64, end: i64) -> String {
    let length = characters.len() as i64;
    let normalize = |value: i64| {
        if value < 0 {
            (value + length).max(0)
        } else {
            value.min(length)
        }
    };
    let start = normalize(start);
    let end = normalize(end);
    if start >= end {
        return String::new();
    }
    characters[start as usize..end as usize].iter().collect()
}

fn extract_cds(
    genome_sequences: &HashMap<String, String>,
    gxf_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<(String, String)>, String> {
    let text = read_gxf_text(gxf_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("No GFF3/GTF records found in the input file.".to_string());
    };
    let records = parse_gxf_records(&text, gxf_type)?;
    let mut regions: HashMap<String, Vec<GxfRecord>> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    for record in records {
        if !record.feature.to_lowercase().contains("cds") {
            continue;
        }
        let Some(parent) =
            attribute_first(&record.attributes, &["Parent", "transcript_id"]).map(str::to_string)
        else {
            continue;
        };
        if let Some(group) = regions.get_mut(&parent) {
            group.push(record);
        } else {
            regions.insert(parent.clone(), vec![record]);
            order.push(parent);
        }
    }

    let mut sequences = Vec::new();
    for parent in order {
        let Some(records) = regions.get(&parent) else {
            continue;
        };
        let chromosome = &records[0].chr;
        let Some(genome_sequence) = genome_sequences.get(chromosome) else {
            log(&format!(
                "{PREFIX} Missing chromosome {chromosome} for {parent}"
            ));
            continue;
        };
        let plus = records[0].strand != "-";
        let mut sorted: Vec<(i64, i64, &GxfRecord)> = Vec::with_capacity(records.len());
        for record in records {
            sorted.push((
                parse_python_int(&record.start)?,
                parse_python_int(&record.end)?,
                record,
            ));
        }
        sorted.sort_by_key(|(start, end, _)| (*start, *end));

        let characters: Vec<char> = genome_sequence.chars().collect();
        let mut sequence = String::new();
        for (start, end, _) in sorted {
            sequence.push_str(&python_slice(&characters, start - 1, end));
        }
        if !plus {
            sequence = reverse_complement(&sequence);
        }
        sequences.push((parent, sequence));
    }
    if sequences.is_empty() {
        return Err("No CDS features could be extracted.".to_string());
    }
    log(&format!(
        "{PREFIX} Extracted {} CDS sequence(s)",
        sequences.len()
    ));
    Ok(sequences)
}

fn copy_normalized(source: &Path, destination: &Path) -> Result<(), String> {
    let bytes = fs::read(source).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n");
    fs::write(destination, text).map_err(|error| error.to_string())
}

fn default_output_directory(genome: &str) -> String {
    let directory = python_dirname(genome);
    let parent = if directory.is_empty() {
        ".".to_string()
    } else {
        directory
    };
    Path::new(&parent)
        .join("GenomeAnalysisInit")
        .to_string_lossy()
        .into_owned()
}

pub(crate) fn genome_analysis_init(
    genome_path: &Path,
    gxf_path: &Path,
    out_dir: &Path,
    prefix: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GenomeAnalysisInitStats, String> {
    if !genome_path.is_file() {
        return Err(format!("Genome FASTA not found: {}", genome_path.display()));
    }
    if !gxf_path.is_file() {
        return Err(format!("GXF file not found: {}", gxf_path.display()));
    }
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;
    let (records, sequences) = read_genome(genome_path)?;
    log(&format!("{PREFIX} {} genome sequence(s)", records.len()));

    let temp_dir = TempWorkspace::new()?;
    let representative_path = temp_dir.join("representative.gxf");
    representative_gxf(gxf_path, &representative_path, "CDS", DEFAULT_ATTACH)?;
    log(&format!("{PREFIX} Representative records selected"));
    let cds_records = extract_cds(&sequences, &representative_path, log)?;
    let pep_records: Vec<(String, String)> = cds_records
        .iter()
        .map(|(name, sequence)| {
            (
                name.clone(),
                wrap_sequence(&translate_sequence(sequence), 60),
            )
        })
        .collect();

    let genome_stem = genome_stem(genome_path);
    let gxf_stem = gxf_stem(gxf_path);
    let genome_out = out_dir.join(format!("{genome_stem}.genome.fa"));
    let cds_out = out_dir.join(format!("{genome_stem}.cds"));
    let pep_out = out_dir.join(format!("{genome_stem}.pep"));
    let gxf_out = out_dir.join(format!("{gxf_stem}.representative.gff3"));

    write_prefixed_fasta(&records, &genome_out, prefix)?;
    let mut cds_output = String::new();
    for (name, sequence) in &cds_records {
        cds_output.push('>');
        cds_output.push_str(prefix);
        cds_output.push_str(name);
        cds_output.push('\n');
        cds_output.push_str(&wrap_sequence(sequence, 60));
        cds_output.push('\n');
    }
    fs::write(&cds_out, cds_output).map_err(|error| error.to_string())?;
    let mut pep_output = String::new();
    for (name, sequence) in &pep_records {
        pep_output.push('>');
        pep_output.push_str(prefix);
        pep_output.push_str(name);
        pep_output.push('\n');
        pep_output.push_str(sequence);
        pep_output.push('\n');
    }
    fs::write(&pep_out, pep_output).map_err(|error| error.to_string())?;
    if prefix.is_empty() {
        copy_normalized(&representative_path, &gxf_out)?;
    } else {
        prefix_gxf(&representative_path, &gxf_out, prefix)?;
    }
    log(&format!("{PREFIX} Wrote {}", genome_out.display()));
    log(&format!("{PREFIX} Wrote {}", cds_out.display()));
    log(&format!("{PREFIX} Wrote {}", pep_out.display()));
    log(&format!("{PREFIX} Wrote {}", gxf_out.display()));
    Ok(GenomeAnalysisInitStats {
        genome: genome_out.display().to_string(),
        cds: cds_out.display().to_string(),
        pep: pep_out.display().to_string(),
        gxf: gxf_out.display().to_string(),
        cds_count: cds_records.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Genome Analysis Init page is missing widget #{name}"))
}

fn append_log(view: &gtk::TextView, message: &str) {
    let buffer = view.buffer();
    let mut end = buffer.end_iter();
    buffer.insert(&mut end, message);
    buffer.insert(&mut end, "\n");
    let mark_end = buffer.end_iter();
    let mark = buffer.create_mark(None, &mark_end, false);
    view.scroll_mark_onscreen(&mark);
}

fn set_result(view: &gtk::TextView, text: &str) {
    view.buffer().set_text(text);
}

fn bind_drop_target(entry: &gtk::Entry) {
    let target_entry = entry.clone();
    crate::file_drop::attach_file_drop_target(entry, move |files| {
        let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
            return false;
        };
        target_entry.set_text(&path.to_string_lossy());
        true
    });
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let genome_entry = widget::<gtk::Entry>(builder, "genome_entry")?;
    let gxf_entry = widget::<gtk::Entry>(builder, "gxf_entry")?;
    let prefix_entry = widget::<gtk::Entry>(builder, "prefix_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let genome_btn = widget::<gtk::Button>(builder, "genome_btn")?;
    let gxf_btn = widget::<gtk::Button>(builder, "gxf_btn")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &genome_btn,
        &genome_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Genome FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &gxf_btn,
        &gxf_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select GFF3/GTF",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Directory",
    );
    for entry in [&genome_entry, &gxf_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let genome = genome_entry.text().trim().to_string();
        if genome.is_empty() || !Path::new(&genome).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the genome FASTA."),
            );
            return;
        }
        let gxf = gxf_entry.text().trim().to_string();
        if gxf.is_empty() || !Path::new(&gxf).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the GFF3/GTF file."),
            );
            return;
        }
        let output = {
            let text = output_entry.text().trim().to_string();
            if text.is_empty() {
                default_output_directory(&genome)
            } else {
                text
            }
        };
        let prefix = prefix_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} Preparing genome files ..."),
        );

        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                genome_analysis_init(
                    Path::new(&genome),
                    Path::new(&gxf),
                    Path::new(&output),
                    &prefix,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<GenomeAnalysisInitStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Genome Analysis Init\nGenome: {}\nCDS: {}\nPEP: {}\nGXF: {}\nCDS sequences: {}\n",
                            stats.genome,
                            stats.cds,
                            stats.pep,
                            stats.gxf,
                            stats.cds_count
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Genome Analysis Init\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    const GENOME_SEQUENCE: &str = concat!(
        "ATGAAACCCGGGTTTAAA",
        "CCCCCCCCCCCC",
        "ATGCCCGGG",
        "AAA",
        "GGGTTTCAT",
        "TTTTTTTTT"
    );

    const GFF3: &str = concat!(
        "chr1\tsrc\tgene\t1\t18\t.\t+\t.\tID=g1\n",
        "chr1\tsrc\tmRNA\t1\t18\t.\t+\t.\tID=t1;Parent=g1\n",
        "chr1\tsrc\tCDS\t1\t18\t.\t+\t0\tParent=t1\n",
        "chr1\tsrc\tmRNA\t1\t9\t.\t+\t.\tID=t2;Parent=g1\n",
        "chr1\tsrc\tCDS\t1\t9\t.\t+\t0\tParent=t2\n",
        "chr1\tsrc\tgene\t31\t39\t.\t+\t.\tID=g2\n",
        "chr1\tsrc\tmRNA\t31\t39\t.\t+\t.\tID=t3;Parent=g2\n",
        "chr1\tsrc\tCDS\t31\t39\t.\t+\t0\tParent=t3\n",
        "chr1\tsrc\tgene\t43\t51\t.\t-\t.\tID=g3\n",
        "chr1\tsrc\tmRNA\t43\t51\t.\t-\t.\tID=t4;Parent=g3\n",
        "chr1\tsrc\tCDS\t43\t51\t.\t-\t0\tParent=t4\n"
    );

    const REPRESENTATIVE_GFF3: &str = concat!(
        "chr1\tsrc\tgene\t1\t18\t.\t+\t.\tID=g1\n",
        "chr1\tsrc\tmRNA\t1\t18\t.\t+\t.\tID=t1;Parent=g1\n",
        "chr1\tsrc\tCDS\t1\t18\t.\t+\t0\tParent=t1\n",
        "chr1\tsrc\tgene\t31\t39\t.\t+\t.\tID=g2\n",
        "chr1\tsrc\tmRNA\t31\t39\t.\t+\t.\tID=t3;Parent=g2\n",
        "chr1\tsrc\tCDS\t31\t39\t.\t+\t0\tParent=t3\n",
        "chr1\tsrc\tgene\t43\t51\t.\t-\t.\tID=g3\n",
        "chr1\tsrc\tmRNA\t43\t51\t.\t-\t.\tID=t4;Parent=g3\n",
        "chr1\tsrc\tCDS\t43\t51\t.\t-\t0\tParent=t4\n"
    );

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-genome-analysis-init-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn write_gff3_fixture(work: &Path) -> (PathBuf, PathBuf) {
        assert_eq!(GENOME_SEQUENCE.len(), 60);
        let genome = work.join("genome.fasta");
        fs::write(
            &genome,
            format!(">chr1 first chromosome\n{GENOME_SEQUENCE}\n"),
        )
        .unwrap();
        let gxf = work.join("annotation.gff3");
        fs::write(&gxf, GFF3).unwrap();
        (genome, gxf)
    }

    #[test]
    fn writes_genome_cds_pep_and_representative_gff3() {
        let work = temp_dir("outputs");
        let (genome, gxf) = write_gff3_fixture(&work);
        let out_dir = work.join("out");
        let mut logs = Vec::new();
        let stats = genome_analysis_init(&genome, &gxf, &out_dir, "", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.cds_count, 3);
        let genome_out = out_dir.join("genome.genome.fa");
        let cds_out = out_dir.join("genome.cds");
        let pep_out = out_dir.join("genome.pep");
        let gxf_out = out_dir.join("annotation.representative.gff3");
        assert_eq!(stats.genome, genome_out.display().to_string());
        assert_eq!(stats.cds, cds_out.display().to_string());
        assert_eq!(stats.pep, pep_out.display().to_string());
        assert_eq!(stats.gxf, gxf_out.display().to_string());
        assert_eq!(
            fs::read_to_string(&genome_out).unwrap(),
            format!(">chr1\n{GENOME_SEQUENCE}\n")
        );
        assert_eq!(
            fs::read_to_string(&cds_out).unwrap(),
            concat!(
                ">t1\nATGAAACCCGGGTTTAAA\n",
                ">t3\nATGCCCGGG\n",
                ">t4\nATGAAACCC\n"
            )
        );
        assert_eq!(
            fs::read_to_string(&pep_out).unwrap(),
            concat!(">t1\nMKPGFK\n", ">t3\nMPG\n", ">t4\nMKP\n")
        );
        assert_eq!(fs::read_to_string(&gxf_out).unwrap(), REPRESENTATIVE_GFF3);
        assert_eq!(
            logs,
            vec![
                "[GAInit] 1 genome sequence(s)".to_string(),
                "[GAInit] Representative records selected".to_string(),
                "[GAInit] Extracted 3 CDS sequence(s)".to_string(),
                format!("[GAInit] Wrote {}", genome_out.display()),
                format!("[GAInit] Wrote {}", cds_out.display()),
                format!("[GAInit] Wrote {}", pep_out.display()),
                format!("[GAInit] Wrote {}", gxf_out.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn prefixes_fasta_headers_and_representative_gff3() {
        let work = temp_dir("prefix");
        let (genome, gxf) = write_gff3_fixture(&work);
        let out_dir = work.join("out");
        let stats =
            genome_analysis_init(&genome, &gxf, &out_dir, "P_", &mut |_message| {}).unwrap();
        assert_eq!(stats.cds_count, 3);
        assert_eq!(
            fs::read_to_string(&stats.genome).unwrap(),
            format!(">P_chr1\n{GENOME_SEQUENCE}\n")
        );
        assert_eq!(
            fs::read_to_string(&stats.cds).unwrap(),
            concat!(
                ">P_t1\nATGAAACCCGGGTTTAAA\n",
                ">P_t3\nATGCCCGGG\n",
                ">P_t4\nATGAAACCC\n"
            )
        );
        assert_eq!(
            fs::read_to_string(&stats.pep).unwrap(),
            concat!(">P_t1\nMKPGFK\n", ">P_t3\nMPG\n", ">P_t4\nMKP\n")
        );
        assert_eq!(
            fs::read_to_string(&stats.gxf).unwrap(),
            concat!(
                "P_chr1\tsrc\tgene\t1\t18\t.\t+\t.\tID=P_g1\n",
                "P_chr1\tsrc\tmRNA\t1\t18\t.\t+\t.\tID=P_t1;Parent=P_g1\n",
                "P_chr1\tsrc\tCDS\t1\t18\t.\t+\t0\tParent=P_t1\n",
                "P_chr1\tsrc\tgene\t31\t39\t.\t+\t.\tID=P_g2\n",
                "P_chr1\tsrc\tmRNA\t31\t39\t.\t+\t.\tID=P_t3;Parent=P_g2\n",
                "P_chr1\tsrc\tCDS\t31\t39\t.\t+\t0\tParent=P_t3\n",
                "P_chr1\tsrc\tgene\t43\t51\t.\t-\t.\tID=P_g3\n",
                "P_chr1\tsrc\tmRNA\t43\t51\t.\t-\t.\tID=P_t4;Parent=P_g3\n",
                "P_chr1\tsrc\tCDS\t43\t51\t.\t-\t0\tParent=P_t4\n"
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn extracts_cds_from_gtf_annotation() {
        let work = temp_dir("gtf");
        let genome = work.join("mini.fna");
        fs::write(&genome, ">chr1\nATGAAACCCGGGTTTAAA\n").unwrap();
        let gtf = work.join("mini.gtf");
        let gtf_text = concat!(
            "chr1\tsrc\tgene\t1\t18\t.\t+\t.\tgene_id \"g1\";\n",
            "chr1\tsrc\ttranscript\t1\t18\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n",
            "chr1\tsrc\tCDS\t1\t18\t.\t+\t0\tgene_id \"g1\"; transcript_id \"t1\";\n"
        );
        fs::write(&gtf, gtf_text).unwrap();
        let out_dir = work.join("out");
        let stats = genome_analysis_init(&genome, &gtf, &out_dir, "", &mut |_message| {}).unwrap();
        assert_eq!(stats.cds_count, 1);
        assert!(stats.genome.ends_with("mini.genome.fa"));
        assert!(stats.cds.ends_with("mini.cds"));
        assert!(stats.pep.ends_with("mini.pep"));
        assert!(stats.gxf.ends_with("mini.representative.gff3"));
        assert_eq!(
            fs::read_to_string(&stats.cds).unwrap(),
            ">t1\nATGAAACCCGGGTTTAAA\n"
        );
        assert_eq!(fs::read_to_string(&stats.pep).unwrap(), ">t1\nMKPGFK\n");
        assert_eq!(fs::read_to_string(&stats.gxf).unwrap(), gtf_text);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_validation_and_extraction_errors() {
        let work = temp_dir("errors");
        let (genome, gxf) = write_gff3_fixture(&work);
        let out_dir = work.join("out");
        let mut log = |_message: &str| {};
        assert_eq!(
            genome_analysis_init(&work.join("missing.fa"), &gxf, &out_dir, "", &mut log)
                .unwrap_err(),
            format!(
                "Genome FASTA not found: {}",
                work.join("missing.fa").display()
            )
        );
        assert_eq!(
            genome_analysis_init(&genome, &work.join("missing.gff3"), &out_dir, "", &mut log)
                .unwrap_err(),
            format!(
                "GXF file not found: {}",
                work.join("missing.gff3").display()
            )
        );
        let empty_genome = work.join("empty.fa");
        fs::write(&empty_genome, "").unwrap();
        assert_eq!(
            genome_analysis_init(&empty_genome, &gxf, &out_dir, "", &mut log).unwrap_err(),
            "No FASTA records were found in the genome."
        );
        let no_cds = work.join("no-cds.gff3");
        fs::write(
            &no_cds,
            concat!(
                "chr1\tsrc\tgene\t1\t18\t.\t+\t.\tID=g1\n",
                "chr1\tsrc\tmRNA\t1\t18\t.\t+\t.\tID=t1;Parent=g1\n"
            ),
        )
        .unwrap();
        assert_eq!(
            genome_analysis_init(&genome, &no_cds, &out_dir, "", &mut log).unwrap_err(),
            "No GFF3/GTF records found in the input file."
        );
        let orphan_cds = work.join("orphan.gff3");
        fs::write(
            &orphan_cds,
            "chrMissing\tsrc\tCDS\t1\t9\t.\t+\t0\tParent=t1\n",
        )
        .unwrap();
        let mut orphan_logs = Vec::new();
        assert_eq!(
            extract_cds(&HashMap::new(), &orphan_cds, &mut |message| orphan_logs
                .push(message.to_string()))
            .unwrap_err(),
            "No CDS features could be extracted."
        );
        assert_eq!(
            orphan_logs,
            vec!["[GAInit] Missing chromosome chrMissing for t1".to_string()]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn matches_python_suffix_rules_and_default_output_directory() {
        assert_eq!(genome_stem(Path::new("/data/x.FASTA")), "x");
        assert_eq!(genome_stem(Path::new("/data/x.fna")), "x");
        assert_eq!(genome_stem(Path::new("/data/x.fa")), "x.fa");
        assert_eq!(genome_stem(Path::new("/data/x")), "x");
        assert_eq!(gxf_stem(Path::new("/data/x.GFF3")), "x");
        assert_eq!(gxf_stem(Path::new("/data/x.gtf")), "x");
        assert_eq!(gxf_stem(Path::new("/data/x.gff")), "x");
        assert_eq!(gxf_stem(Path::new("/data/x.txt")), "x.txt");
        let work = temp_dir("default-output");
        let genome = work.join("genome.fa");
        assert_eq!(
            default_output_directory(&genome.to_string_lossy()),
            work.join("GenomeAnalysisInit")
                .to_string_lossy()
                .into_owned()
        );
        let _ = fs::remove_dir_all(work);
    }
}

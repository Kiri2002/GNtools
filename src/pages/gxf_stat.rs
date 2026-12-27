use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::LazyLock;
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;
use regex::Regex;

use super::RunState;
use super::gxf_fix::fix_gxf;
use super::gxf_io::{GxfRecord, GxfType, parse_gxf_records, parse_python_bigint, read_gxf_text};

static GENE_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)gene").unwrap());
static MRNA_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)(?:mRNA)|(?:lnc_RNA)|(?:transcript\b)").unwrap());
static EXON_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)exon").unwrap());
static CDS_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)cds").unwrap());
static UTR_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)utr").unwrap());

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug)]
struct StatStats {
    rows: usize,
    genes: usize,
    mrnas: usize,
    chr: usize,
}

struct GeneInfo {
    mrnas: Vec<String>,
    mrna_set: HashSet<String>,
}

fn attribute_values<'a>(record: &'a GxfRecord, key: &str) -> Option<&'a [String]> {
    record
        .attributes
        .iter()
        .find(|(attribute_key, _)| attribute_key == key)
        .map(|(_, values)| values.as_slice())
}

fn first_attr(record: &GxfRecord, key: &str) -> Option<String> {
    attribute_values(record, key)
        .and_then(|values| values.first())
        .cloned()
}

fn range_string(ranges: &[(BigInt, BigInt)]) -> String {
    ranges
        .iter()
        .map(|(start, end)| format!("{start}:{end}"))
        .collect::<Vec<_>>()
        .join(",")
}

fn ensure_gene(gene_id: &str, genes: &mut HashMap<String, GeneInfo>, gene_order: &mut Vec<String>) {
    if !genes.contains_key(gene_id) {
        gene_order.push(gene_id.to_string());
        genes.insert(
            gene_id.to_string(),
            GeneInfo {
                mrnas: Vec::new(),
                mrna_set: HashSet::new(),
            },
        );
    }
}

fn stat_gxf<F: FnMut(&str)>(
    input_path: &Path,
    output_path: &Path,
    mut log: F,
) -> Result<StatStats, String> {
    if !input_path.is_file() {
        return Err(format!(
            "Input GXF file not found: {}",
            input_path.to_string_lossy()
        ));
    }
    let temp_id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
    let temp_dir =
        std::env::temp_dir().join(format!("gntools_stat_{}_{}", std::process::id(), temp_id));
    std::fs::create_dir_all(&temp_dir).map_err(|error| error.to_string())?;
    let result = (|| -> Result<StatStats, String> {
        let fixed_path = temp_dir.join("fixed.gff3");
        log("[GXFStat] Running GXF Fix first...");
        fix_gxf(input_path, &fixed_path, None, true, &mut log)?;

        let text = read_gxf_text(&fixed_path)?;
        let records = parse_gxf_records(&text, GxfType::Gff3)?;
        let mut gene2chr: HashMap<String, String> = HashMap::new();
        let mut genes: HashMap<String, GeneInfo> = HashMap::new();
        let mut gene_order: Vec<String> = Vec::new();
        let mut mrna2range: HashMap<String, (BigInt, BigInt)> = HashMap::new();
        let mut mrna2exon: HashMap<String, Vec<(BigInt, BigInt)>> = HashMap::new();
        let mut mrna2cds: HashMap<String, Vec<(BigInt, BigInt)>> = HashMap::new();
        let mut mrna2utr: HashMap<String, Vec<(BigInt, BigInt)>> = HashMap::new();

        for record in &records {
            if GENE_RE.is_match(&record.feature) {
                let Some(gene_id) = first_attr(record, "ID") else {
                    continue;
                };
                ensure_gene(&gene_id, &mut genes, &mut gene_order);
                gene2chr.insert(gene_id, record.chr.clone());
                continue;
            }
            if MRNA_RE.is_match(&record.feature) {
                let gene_id = first_attr(record, "Parent").or_else(|| first_attr(record, "geneID"));
                let mrna_id = first_attr(record, "ID");
                let (Some(gene_id), Some(mrna_id)) = (gene_id, mrna_id) else {
                    continue;
                };
                ensure_gene(&gene_id, &mut genes, &mut gene_order);
                let gene = genes.get_mut(&gene_id).unwrap();
                if gene.mrna_set.insert(mrna_id.clone()) {
                    gene.mrnas.push(mrna_id.clone());
                }
                gene2chr.insert(gene_id, record.chr.clone());
                if mrna2range.contains_key(&mrna_id) {
                    return Err(format!("Duplicated mRNA ID: {mrna_id}"));
                }
                mrna2range.insert(
                    mrna_id,
                    (
                        parse_python_bigint(&record.start)?,
                        parse_python_bigint(&record.end)?,
                    ),
                );
                continue;
            }
            let Some(parent) = first_attr(record, "Parent").filter(|parent| !parent.is_empty())
            else {
                continue;
            };
            let span = (
                parse_python_bigint(&record.start)?,
                parse_python_bigint(&record.end)?,
            );
            if EXON_RE.is_match(&record.feature) {
                mrna2exon.entry(parent).or_default().push(span);
            } else if CDS_RE.is_match(&record.feature) {
                mrna2cds.entry(parent).or_default().push(span);
            } else if UTR_RE.is_match(&record.feature) {
                mrna2utr.entry(parent).or_default().push(span);
            }
        }

        let mut chr2genes: HashMap<String, HashSet<String>> = HashMap::new();
        for (gene_id, chr_id) in &gene2chr {
            chr2genes
                .entry(chr_id.clone())
                .or_default()
                .insert(gene_id.clone());
        }

        let mut content = String::new();
        content.push_str(&format!("# Chr  Num:{}\n", chr2genes.len()));
        content.push_str(&format!("# Gene Num:{}\n", genes.len()));
        content.push_str(&format!("# mRNA Num:{}\n", mrna2range.len()));
        let header = [
            "GeneID",
            "Chr ID",
            "Gene Range",
            "Num of mRNA",
            "mRNA ID",
            "mRNA Range",
            "Num of Exon",
            "Exon Range",
            "Num of Intron",
            "Intron Range",
            "Num of CDS",
            "CDS Range",
            "Num of UTR",
            "UTR Range",
        ];
        content.push_str(&header.join("\t"));
        content.push('\n');
        let mut rows = 0usize;
        for gene_id in &gene_order {
            let gene = genes.get(gene_id).unwrap();
            if gene.mrnas.is_empty() {
                continue;
            }
            let mut gene_start: Option<BigInt> = None;
            let mut gene_end: Option<BigInt> = None;
            for mrna_id in &gene.mrnas {
                let (start, end) = mrna2range.get(mrna_id).unwrap();
                if gene_start.as_ref().is_none_or(|current| start < current) {
                    gene_start = Some(start.clone());
                }
                if gene_end.as_ref().is_none_or(|current| end > current) {
                    gene_end = Some(end.clone());
                }
            }
            let gene_start = gene_start.unwrap();
            let gene_end = gene_end.unwrap();
            for mrna_id in &gene.mrnas {
                let exon_arr = mrna2exon.get(mrna_id).cloned().unwrap_or_default();
                let cds_arr = mrna2cds.get(mrna_id).cloned().unwrap_or_default();
                let utr_arr = mrna2utr.get(mrna_id).cloned().unwrap_or_default();
                let (start, end) = mrna2range.get(mrna_id).unwrap();
                let mut introns = Vec::new();
                for index in 0..exon_arr.len().saturating_sub(1) {
                    introns.push((&exon_arr[index].1 + 1, &exon_arr[index + 1].0 - 1));
                }
                let columns = [
                    gene_id.clone(),
                    gene2chr.get(gene_id).cloned().unwrap_or_default(),
                    format!("{gene_start}:{gene_end}"),
                    gene.mrnas.len().to_string(),
                    mrna_id.clone(),
                    format!("{start}:{end}"),
                    exon_arr.len().to_string(),
                    range_string(&exon_arr),
                    introns.len().to_string(),
                    range_string(&introns),
                    cds_arr.len().to_string(),
                    range_string(&cds_arr),
                    utr_arr.len().to_string(),
                    range_string(&utr_arr),
                ];
                content.push_str(&columns.join("\t"));
                content.push('\n');
                rows += 1;
            }
        }
        std::fs::write(output_path, content).map_err(|error| error.to_string())?;
        Ok(StatStats {
            rows,
            genes: genes.len(),
            mrnas: mrna2range.len(),
            chr: chr2genes.len(),
        })
    })();
    let _ = std::fs::remove_dir_all(&temp_dir);
    result
}

fn input_stem(input: &str) -> String {
    super::python_stem::python_stem(input)
}

fn resolve_output_path(input: &str, output: &str) -> String {
    let derived = format!("{}.stat.xls", input_stem(input));
    if !output.is_empty() {
        if Path::new(output).is_dir() {
            return Path::new(output)
                .join(&derived)
                .to_string_lossy()
                .into_owned();
        }
        return output.to_string();
    }
    let input_path = Path::new(input);
    let parent = input_path
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    parent.join(derived).to_string_lossy().into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Stat page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_table_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_table_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_browse_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input GXF File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Stat Table",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_path = input_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFStat] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        let out_path = resolve_output_path(&in_path, &out_entry);
        append_log(
            &log_for_run,
            &format!("[GXFStat] Starting: {in_path} -> {out_path}"),
        );

        let input_for_worker = PathBuf::from(&in_path);
        let output_for_worker = PathBuf::from(&out_path);
        let log_for_update = log_for_run.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        let output_for_done = out_path;
        state.run_with_logs(
            move |logs: std::sync::mpsc::Sender<String>| {
                stat_gxf(
                    &input_for_worker,
                    &output_for_worker,
                    |message| {
                        let _ = logs.send(message.to_string());
                    },
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFStat] Finished: {} gene(s), {} mRNA(s) on {} chromosome(s).",
                            stats.genes, stats.mrnas, stats.chr
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFStat] Output: {output_for_done}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF Stat\nInput: {input_for_done}\nOutput: {output_for_done}\nChromosomes: {}\nGenes: {}\nmRNAs: {}\nTable rows: {}\n",
                            stats.chr, stats.genes, stats.mrnas, stats.rows
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFStat] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Stat\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });

    Ok(())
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

fn attach_input_drop(entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let Some(file) = file_list.files().into_iter().next() else {
            return false;
        };
        let Some(path) = file.path() else {
            return false;
        };
        if path.is_dir() {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn attach_output_drop(entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let Some(file) = file_list.files().into_iter().next() else {
            return false;
        };
        let Some(path) = file.path() else {
            return false;
        };
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let mode = match mode {
        ChooserMode::OpenFile => super::file_chooser::ChooserMode::Open,
        ChooserMode::SaveFile => super::file_chooser::ChooserMode::Save,
    };
    super::file_chooser::bind_entry_chooser(button, entry, window, mode, title);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-stat-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn run(name: &str, input_fixture: &str, output_fixture: &str, log_fixture: &str) -> StatStats {
        let root = temp_path(name);
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("input.gff3");
        let output_path = root.join("output.xls");
        std::fs::write(&input_path, input_fixture).unwrap();
        let mut logs = Vec::new();
        let stats = stat_gxf(&input_path, &output_path, |message| {
            logs.push(message.to_string());
        })
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output_path).unwrap(),
            output_fixture
        );
        let mut log_text = logs.join("\n");
        log_text.push('\n');
        assert_eq!(log_text, log_fixture);
        let _ = std::fs::remove_dir_all(root);
        stats
    }

    #[test]
    fn stat_outputs_and_logs_match_python() {
        let stats = run(
            "single",
            include_str!("../../tests/fixtures/gxf_fix/stat_single.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/stat_single.out.xls"),
            include_str!("../../tests/fixtures/gxf_fix/stat_single.logs.txt"),
        );
        assert_eq!(stats.rows, 2);
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.mrnas, 2);
        assert_eq!(stats.chr, 2);

        let stats = run(
            "multi",
            include_str!("../../tests/fixtures/gxf_fix/stat_multi.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/stat_multi.sorted.xls"),
            include_str!("../../tests/fixtures/gxf_fix/stat_multi.logs.txt"),
        );
        assert_eq!(stats.rows, 3);
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.mrnas, 3);
        assert_eq!(stats.chr, 1);
    }

    #[test]
    fn stat_errors_and_output_paths_match_python() {
        let root = temp_path("errors");
        std::fs::create_dir_all(&root).unwrap();
        let missing = root.join("missing.gff3");
        let output = root.join("output.xls");
        assert_eq!(
            stat_gxf(&missing, &output, |_| {}).unwrap_err(),
            format!("Input GXF file not found: {}", missing.display())
        );
        let directory = root.to_string_lossy();
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", ""),
            "/tmp/in/sample.stat.xls"
        );
        assert_eq!(resolve_output_path("sample.gff3", ""), "./sample.stat.xls");
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.stat.xls").to_string_lossy()
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", "/tmp/explicit.xls"),
            "/tmp/explicit.xls"
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn huge_coordinates_are_preserved_in_stat_ranges() {
        let root = temp_path("huge");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("huge.gff3");
        let output = root.join("out.xls");
        let start = "100000000000000000000000000000000000000000";
        let end = "100000000000000000000000000000000000000100";
        let gff = format!(
            "##gff-version 3\nchr1\tsrc\tgene\t{start}\t{end}\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t{start}\t{end}\t.\t+\t.\tID=m1;Parent=g1\nchr1\tsrc\texon\t{start}\t{end}\t.\t+\t.\tID=e1;Parent=m1\nchr1\tsrc\tCDS\t{start}\t{end}\t.\t+\t0\tID=c1;Parent=m1\n"
        );
        std::fs::write(&input, gff).unwrap();
        let stats = stat_gxf(&input, &output, |_| {}).unwrap();
        assert_eq!(stats.rows, 1);
        let text = std::fs::read_to_string(&output).unwrap();
        assert!(text.contains(&format!("{start}:{end}")), "{text}");
        assert!(!text.contains(&i64::MAX.to_string()));
        let _ = std::fs::remove_dir_all(root);
    }
}

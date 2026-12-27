use std::cell::Cell;
use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::prelude::*;
use num_bigint::BigInt;
use num_traits::ops::euclid::Euclid;

use super::RunState;
use super::gxf_io::{
    GxfType, detect_gxf_type, parse_gxf_records, parse_python_bigint, read_gxf_text,
};
use super::gxf_representative_gxf::representative_gxf;
use super::python_numeric::bigint_is_positive;
use super::sequence_pattern_locate::python_float_str;
use super::table_cast::{py_splitlines, python_repr};

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug)]
struct DensityStats {
    file_type: GxfType,
    genes: usize,
    bins: usize,
    chr: usize,
}

#[derive(Default)]
struct ChrBins {
    counts: HashMap<BigInt, usize>,
    order: Vec<BigInt>,
}

impl ChrBins {
    fn add(&mut self, bin: BigInt) {
        if let Some(count) = self.counts.get_mut(&bin) {
            *count += 1;
        } else {
            self.order.push(bin.clone());
            self.counts.insert(bin, 1);
        }
    }
}

#[derive(Default)]
struct OrderedMax {
    order: Vec<(String, BigInt)>,
    index: HashMap<String, usize>,
}

impl OrderedMax {
    fn update(&mut self, chr_id: &str, value: BigInt) {
        if let Some(index) = self.index.get(chr_id).copied() {
            if self.order[index].1 >= value {
                return;
            }
            self.order[index].1 = value;
        } else {
            self.index.insert(chr_id.to_string(), self.order.len());
            self.order.push((chr_id.to_string(), value));
        }
    }
}

fn is_mrna_feature(feature: &str) -> bool {
    feature.eq_ignore_ascii_case("mRNA") || feature.eq_ignore_ascii_case("transcript")
}

fn temp_gxf_path() -> PathBuf {
    let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!("gntools_density_{}_{}.gxf", std::process::id(), id))
}

fn write_bin(
    writer: &mut File,
    chr_id: &str,
    bin_size: &BigInt,
    max_end: &BigInt,
    cur_bin: &BigInt,
    count: usize,
) -> Result<(), String> {
    let start = bin_size * cur_bin;
    let mut end = bin_size * (cur_bin + BigInt::from(1));
    if end > *max_end {
        end = max_end.clone();
    }
    writeln!(
        writer,
        "{chr_id}\t{start}\t{end}\t{}",
        python_float_str(count as f64)
    )
    .map_err(|error| error.to_string())
}

fn gene_density_profile(
    in_path: &Path,
    out_path: &Path,
    feature_pattern: &str,
    bin_size: BigInt,
    chr_length_path: Option<&Path>,
) -> Result<DensityStats, String> {
    if !bigint_is_positive(&bin_size) {
        return Err("Bin Size must be a positive integer.".to_string());
    }
    let input_text = read_gxf_text(in_path)?;
    let Some(gxf_type) = detect_gxf_type(&input_text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };

    let tmp_gxf = temp_gxf_path();
    let representative_result = representative_gxf(in_path, &tmp_gxf, feature_pattern, "");
    let representative_text = match representative_result {
        Ok(_) => std::fs::read_to_string(&tmp_gxf).map_err(|error| error.to_string()),
        Err(error) => Err(error),
    };
    let _ = std::fs::remove_file(&tmp_gxf);
    let representative_text = representative_text?;
    let representative_type = detect_gxf_type(&representative_text).unwrap_or(GxfType::Gtf);
    let records = parse_gxf_records(&representative_text, representative_type)?;
    let mut rows: Vec<(String, BigInt, BigInt)> = Vec::new();
    for record in records {
        if !is_mrna_feature(&record.feature) {
            continue;
        }
        let start = parse_python_bigint(&record.start)?;
        let end = parse_python_bigint(&record.end)?;
        rows.push((record.chr, start, end));
    }

    let mut chr2max = OrderedMax::default();
    if let Some(path) = chr_length_path {
        let text = read_gxf_text(path)?;
        for line in py_splitlines(&text) {
            let columns: Vec<&str> = line.split('\t').collect();
            if columns.len() < 2 {
                continue;
            }
            let length = parse_python_bigint(columns[1])?;
            chr2max.update(columns[0], length);
        }
    } else {
        for (chr_id, _start, end) in &rows {
            chr2max.update(chr_id, end.clone());
        }
    }

    let mut chr2bin: HashMap<String, ChrBins> = HashMap::new();
    for (chr_id, start, end) in &rows {
        let two = BigInt::from(2);
        let middle = (start + end).div_euclid(&two);
        let cur_bin = middle.div_euclid(&bin_size);
        chr2bin.entry(chr_id.clone()).or_default().add(cur_bin);
    }

    let mut writer = File::create(out_path).map_err(|error| error.to_string())?;
    let mut genes = 0usize;
    let mut bins_written = 0usize;
    for (chr_id, max_end) in &chr2max.order {
        let bins = chr2bin.get(chr_id);
        if let Some(bins) = bins {
            genes += bins.counts.values().sum::<usize>();
        }
        if chr_length_path.is_some() {
            let last_bin = max_end.div_euclid(&bin_size);
            let mut cur_bin = BigInt::from(0);
            while cur_bin <= last_bin {
                let count = bins
                    .and_then(|bins| bins.counts.get(&cur_bin))
                    .copied()
                    .unwrap_or(0);
                write_bin(&mut writer, chr_id, &bin_size, max_end, &cur_bin, count)?;
                bins_written += 1;
                cur_bin += BigInt::from(1);
            }
        } else if let Some(bins) = bins {
            for cur_bin in &bins.order {
                let count = bins.counts.get(cur_bin).copied().unwrap_or(0);
                write_bin(&mut writer, chr_id, &bin_size, max_end, cur_bin, count)?;
                bins_written += 1;
            }
        }
    }
    writer.flush().map_err(|error| error.to_string())?;

    Ok(DensityStats {
        file_type: gxf_type,
        genes,
        bins: bins_written,
        chr: chr2max.order.len(),
    })
}

fn file_stem(path: &str) -> String {
    super::python_stem::python_stem(path)
}

fn derived_output(in_path: &str) -> String {
    let name = format!("{}.geneDensity.tab.xls", file_stem(in_path));
    let parent = Path::new(in_path).parent();
    let parent = match parent {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    parent.join(name).to_string_lossy().into_owned()
}

fn build_result_text(
    stats: &DensityStats,
    in_path: &str,
    out_path: &str,
    feature: &str,
    bin_size: &BigInt,
    chr_path: &str,
) -> String {
    format!(
        "# Gene Density Profile\nInput: {in_path}\nOutput: {out_path}\nInput format: {}\nTarget feature: {feature}\nBin size: {bin_size}\nChromosome length file: {}\nRepresentative genes: {}\nChromosomes: {}\nBins: {}\n",
        stats.file_type.name(),
        if chr_path.is_empty() {
            "(from the GXF)"
        } else {
            chr_path
        },
        stats.genes,
        stats.chr,
        stats.bins,
    )
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Gene Density Profile page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let feature_entry = widget::<gtk::Entry>(builder, "feature_entry")?;
    let bin_entry = widget::<gtk::Entry>(builder, "bin_size_entry")?;
    let chr_entry = widget::<gtk::Entry>(builder, "chr_length_entry")?;
    let chr_btn = widget::<gtk::Button>(builder, "chr_length_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_table_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_table_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_btn,
        &input_entry,
        window,
        false,
        "Select Input GFF3/GTF File",
    );
    bind_file_chooser(
        &chr_btn,
        &chr_entry,
        window,
        false,
        "Select Chromosome Length File",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Gene Density Table",
    );
    attach_drop_target(&input_entry, false);
    attach_drop_target(&chr_entry, false);
    attach_drop_target(&output_entry, true);

    let busy = Rc::new(Cell::new(false));
    let run_state = RunState::new(run_button.clone(), progress_bar.clone());
    {
        let busy = busy.clone();
        let input_entry = input_entry.clone();
        let feature_entry = feature_entry.clone();
        let bin_entry = bin_entry.clone();
        let chr_entry = chr_entry.clone();
        let output_entry = output_entry.clone();
        let result_textview = result_textview.clone();
        let log_textview = log_textview.clone();
        run_button.connect_clicked(move |_| {
            if busy.get() {
                return;
            }
            let in_path = input_entry.text().trim().to_string();
            if in_path.is_empty() || !Path::new(&in_path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFDensity] Error: input GXF file not found: {}",
                        if in_path.is_empty() {
                            "(not set)"
                        } else {
                            &in_path
                        }
                    ),
                );
                return;
            }
            let feature = {
                let value = feature_entry.text().trim().to_string();
                if value.is_empty() {
                    "CDS".to_string()
                } else {
                    value
                }
            };
            let bin_raw = bin_entry.text().trim().to_string();
            let Some(bin_size) = super::python_numeric::parse_python_bigint(&bin_raw)
                .filter(bigint_is_positive)
            else {
                append_log(
                    &log_textview,
                    "[GXFDensity] Error: Bin Size must be a positive integer.",
                );
                return;
            };
            let chr_path = chr_entry.text().trim().to_string();
            if !chr_path.is_empty() && !Path::new(&chr_path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFDensity] Error: chromosome length file not found: {chr_path}"
                    ),
                );
                return;
            }
            let mut out_path = output_entry.text().trim().to_string();
            if out_path.is_empty() {
                out_path = derived_output(&in_path);
            } else if Path::new(&out_path).is_dir() {
                out_path = Path::new(&out_path)
                    .join(format!(
                        "{}.geneDensity.tab.xls",
                        file_stem(&in_path)
                    ))
                    .to_string_lossy()
                    .into_owned();
            }

            append_log(
                &log_textview,
                &format!("[GXFDensity] Starting: {in_path} -> {out_path}"),
            );
            append_log(
                &log_textview,
                &format!(
                    "[GXFDensity] Target feature: {}, bin size: {bin_size}, chromosome lengths: {}",
                    python_repr(&feature),
                    if chr_path.is_empty() {
                        "(from the GXF)"
                    } else {
                        &chr_path
                    }
                ),
            );
            busy.set(true);

            let input_for_worker = PathBuf::from(&in_path);
            let output_for_worker = PathBuf::from(&out_path);
            let feature_for_worker = feature.clone();
            let chr_for_worker = if chr_path.is_empty() {
                None
            } else {
                Some(PathBuf::from(&chr_path))
            };
            let result_textview_done = result_textview.clone();
            let log_textview_done = log_textview.clone();
            let busy_done = busy.clone();
            let bin_size_for_worker = bin_size.clone();
            run_state.run(
                move || {
                    gene_density_profile(
                        &input_for_worker,
                        &output_for_worker,
                        &feature_for_worker,
                        bin_size_for_worker,
                        chr_for_worker.as_deref(),
                    )
                },
                move |outcome| {
                    busy_done.set(false);
                    match outcome {
                        Err(error) => {
                            append_log(
                                &log_textview_done,
                                &format!("[GXFDensity] Error: {error}"),
                            );
                            set_result(
                                &result_textview_done,
                                &format!("# Gene Density Profile\n\nError:\n{error}\n"),
                            );
                        }
                        Ok(stats) => {
                            append_log(
                                &log_textview_done,
                                &format!(
                                    "[GXFDensity] Finished: {} bin(s) for {} representative gene(s) on {} chromosome(s).",
                                    stats.bins, stats.genes, stats.chr
                                ),
                            );
                            append_log(
                                &log_textview_done,
                                &format!("[GXFDensity] Output: {out_path}"),
                            );
                            set_result(
                                &result_textview_done,
                                &build_result_text(
                                    &stats,
                                    &in_path,
                                    &out_path,
                                    &feature,
                                    &bin_size,
                                    &chr_path,
                                ),
                            );
                        }
                    }
                },
            );
        });
    }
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

fn attach_drop_target(entry: &gtk::Entry, is_output: bool) {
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
        if path.is_dir() && !is_output {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    save: bool,
    title: &'static str,
) {
    super::file_chooser::bind_entry_chooser(
        button,
        entry,
        window,
        if save {
            super::file_chooser::ChooserMode::Save
        } else {
            super::file_chooser::ChooserMode::Open
        },
        title,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-gene-density-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/gxf_gene_density")
            .join(name)
    }

    fn read_fixture(name: &str) -> String {
        std::fs::read_to_string(fixture(name)).unwrap()
    }

    fn stats_text(stats: &DensityStats) -> String {
        format!(
            "type={}\ngenes={}\nbins={}\nchr={}\n",
            stats.file_type.name(),
            stats.genes,
            stats.bins,
            stats.chr
        )
    }

    #[test]
    fn density_outputs_match_python_for_both_bin_orders_and_gtf() {
        for (name, input, chr_file) in [
            ("gff3.bins100", "gff3.input.gff3", None),
            ("gff3.chrlen", "gff3.input.gff3", Some("chr_lengths.txt")),
            ("gtf.bins100", "gtf.input.gtf", None),
        ] {
            let work_dir = temp_path(name);
            std::fs::create_dir_all(&work_dir).unwrap();
            let output = work_dir.join("out.tab");
            let chr_path = chr_file.map(fixture);
            let stats = gene_density_profile(
                &fixture(input),
                &output,
                "CDS",
                BigInt::from(100),
                chr_path.as_deref(),
            )
            .unwrap();
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                read_fixture(&format!("{name}.tab")),
                "{name} output"
            );
            assert_eq!(
                stats_text(&stats),
                read_fixture(&format!("{name}.stats.txt")),
                "{name} stats"
            );
            assert_eq!(
                build_result_text(
                    &stats,
                    input,
                    "out.tab",
                    "CDS",
                    &BigInt::from(100),
                    chr_file.unwrap_or(""),
                ),
                read_fixture(&format!("{name}.result.txt")),
                "{name} result"
            );
            let _ = std::fs::remove_dir_all(work_dir);
        }
    }

    #[test]
    fn density_errors_and_paths_match_python() {
        let work_dir = temp_path("errors");
        std::fs::create_dir_all(&work_dir).unwrap();
        let output = work_dir.join("out.tab");
        assert_eq!(
            gene_density_profile(
                &fixture("gff3.input.gff3"),
                &output,
                "CDS",
                BigInt::from(0),
                None,
            )
            .unwrap_err(),
            "Bin Size must be a positive integer."
        );

        let comments = work_dir.join("comments.gff3");
        std::fs::write(&comments, "# no records\n").unwrap();
        assert_eq!(
            gene_density_profile(&comments, &output, "CDS", BigInt::from(100), None).unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );

        let bad_pattern = gene_density_profile(
            &fixture("gff3.input.gff3"),
            &output,
            "(",
            BigInt::from(100),
            None,
        )
        .unwrap_err();
        assert!(
            bad_pattern.starts_with("Invalid target feature pattern: "),
            "{bad_pattern:?}"
        );

        let bad_lengths = work_dir.join("bad_lengths.txt");
        std::fs::write(&bad_lengths, "chr1\tnot-a-number\n").unwrap();
        assert!(
            gene_density_profile(
                &fixture("gff3.input.gff3"),
                &output,
                "CDS",
                BigInt::from(100),
                Some(&bad_lengths),
            )
            .is_err()
        );
        assert_eq!(derived_output("input.gff3"), "./input.geneDensity.tab.xls");
        assert_eq!(
            derived_output("dir/input.gff3"),
            "dir/input.geneDensity.tab.xls"
        );
        assert_eq!(file_stem("dir/foo.bar.gff3"), "foo.bar");
        let _ = std::fs::remove_dir_all(work_dir);
    }

    #[test]
    fn cr_only_line_endings_match_python() {
        let work_dir = temp_path("cr-only");
        std::fs::create_dir_all(&work_dir).unwrap();
        let cr_gff = work_dir.join("input.gff3");
        let cr_chr = work_dir.join("chr_lengths.txt");
        std::fs::write(&cr_gff, read_fixture("gff3.input.gff3").replace('\n', "\r")).unwrap();
        std::fs::write(&cr_chr, read_fixture("chr_lengths.txt").replace('\n', "\r")).unwrap();
        let output = work_dir.join("out.tab");
        let stats = gene_density_profile(&cr_gff, &output, "CDS", BigInt::from(100), Some(&cr_chr))
            .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            read_fixture("gff3.chrlen.tab")
        );
        assert_eq!(stats_text(&stats), read_fixture("gff3.chrlen.stats.txt"));
        let _ = std::fs::remove_dir_all(work_dir);
    }

    #[test]
    fn huge_bin_sizes_are_preserved_in_results() {
        let work_dir = temp_path("huge-bin");
        std::fs::create_dir_all(&work_dir).unwrap();
        let output = work_dir.join("out.tab");
        let big = "100000000000000000000000000000000000000000";
        let bin_size = crate::pages::python_numeric::parse_python_bigint(big).unwrap();
        let stats = gene_density_profile(
            &fixture("gff3.input.gff3"),
            &output,
            "CDS",
            bin_size.clone(),
            None,
        )
        .unwrap();
        let result = build_result_text(&stats, "gff3.input.gff3", "out.tab", "CDS", &bin_size, "");
        assert!(result.contains(&format!("Bin size: {big}")), "{result}");
        let table = std::fs::read_to_string(&output).unwrap();
        assert!(!table.contains(&i64::MAX.to_string()));
        assert!(stats.bins >= 1);
        let _ = std::fs::remove_dir_all(work_dir);
    }
}

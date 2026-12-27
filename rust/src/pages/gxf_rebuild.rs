use std::cell::Cell;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::rc::Rc;

use gtk::prelude::*;
use losat::api::{FastaRecord, Inputs, Program, Role, read_fasta, run_collect, validate};
use num_bigint::BigInt;
use num_traits::Signed;

use super::RunState;
use super::python_numeric::{bigint_is_positive, parse_python_bigint};

const PREVIEW_LIMIT: usize = 1_000_000;
const THREADS: usize = 2;

#[derive(Clone, Debug, Default)]
struct FastaIndex {
    records: HashMap<String, Vec<char>>,
}

impl FastaIndex {
    fn from_bytes(bytes: &[u8]) -> Self {
        let text = String::from_utf8_lossy(bytes);
        let mut records: HashMap<String, Vec<char>> = HashMap::new();
        let mut header: Option<String> = None;
        let mut sequence: Vec<char> = Vec::new();
        for line in text.lines() {
            if let Some(metadata) = line.strip_prefix('>') {
                if let Some(previous) = header.take() {
                    add_index_record(&mut records, &previous, &sequence);
                }
                header = Some(metadata.trim().to_string());
                sequence.clear();
            } else if header.is_some() {
                sequence.extend(line.chars().filter(|character| !character.is_whitespace()));
            }
        }
        if let Some(previous) = header {
            add_index_record(&mut records, &previous, &sequence);
        }
        Self { records }
    }

    fn sequence(&self, seq_id: &str) -> Option<&Vec<char>> {
        self.records.get(seq_id)
    }

    fn subseq(&self, seq_id: &str, start: BigInt, end: BigInt) -> Vec<char> {
        let Some(sequence) = self.records.get(seq_id) else {
            return Vec::new();
        };
        let mut start = start;
        let mut end = end;
        let is_rc = start > end;
        if is_rc {
            std::mem::swap(&mut start, &mut end);
        }
        let one = BigInt::from(1);
        if start < one {
            start = one;
        }
        let length = BigInt::from(sequence.len());
        if end > length {
            end = length.clone();
        }
        if start > length || start > end {
            return Vec::new();
        }
        let start_index = usize::try_from(&start - 1).unwrap_or(0);
        let end_index = usize::try_from(&end).unwrap_or(0);
        let mut bases = sequence[start_index..end_index].to_vec();
        if is_rc {
            bases = reverse_complement(&bases);
        }
        bases
    }
}

fn add_index_record(records: &mut HashMap<String, Vec<char>>, header: &str, sequence: &[char]) {
    let Some(seq_id) = header.split_whitespace().next() else {
        return;
    };
    if seq_id.is_empty() || records.contains_key(seq_id) {
        return;
    }
    records.insert(seq_id.to_string(), sequence.to_vec());
}

fn reverse_complement(sequence: &[char]) -> Vec<char> {
    sequence
        .iter()
        .rev()
        .filter_map(|character| match character {
            'A' => Some('T'),
            'a' => Some('t'),
            'T' => Some('A'),
            't' => Some('a'),
            'C' => Some('G'),
            'c' => Some('g'),
            'G' => Some('C'),
            'g' => Some('c'),
            'U' => Some('A'),
            'u' => Some('a'),
            '-' => Some('-'),
            character if character.is_whitespace() => None,
            character if character.is_lowercase() => Some('n'),
            _ => Some('N'),
        })
        .collect()
}

fn uppercase_chars(sequence: &[char]) -> Vec<char> {
    sequence
        .iter()
        .filter(|character| !character.is_whitespace())
        .flat_map(|character| character.to_uppercase())
        .collect()
}

fn normalize_subject(sequence: &[char]) -> Vec<char> {
    uppercase_chars(sequence)
}

fn find_chars(haystack: &[char], needle: &[char], start: usize) -> Option<usize> {
    if needle.is_empty() {
        return Some(start.min(haystack.len()));
    }
    if start > haystack.len() || haystack.len().saturating_sub(start) < needle.len() {
        return None;
    }
    haystack[start..]
        .windows(needle.len())
        .position(|window| window == needle)
        .map(|position| position + start)
}

fn first_token(value: &str) -> String {
    value.split_whitespace().next().unwrap_or("").to_string()
}

fn record_def(record: &FastaRecord) -> String {
    let title = String::from_utf8_lossy(record.title()).trim().to_string();
    if title.is_empty() {
        record.local_id.clone()
    } else {
        title
    }
}

#[derive(Clone, Copy, Debug)]
struct Hsp {
    qstart: i64,
    qend: i64,
    sstart: i64,
    send: i64,
    evalue: f64,
}

#[derive(Clone, Debug, Default)]
struct RebuildResult {
    queries: usize,
    reconstructed: usize,
    no_good: usize,
    exons: usize,
    gff3_text: String,
    nogood_text: String,
}

fn make_exon(
    chr_id: &str,
    start: BigInt,
    end: BigInt,
    strand: &str,
    exon_id: i64,
    parent: &str,
    info: &[i64],
) -> String {
    let info_text = info
        .iter()
        .map(i64::to_string)
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{chr_id}\tTBtools\texon\t{start}\t{end}\t.\t{strand}\t.\tID=exon{exon_id};Parent={parent};Info={info_text}"
    )
}

fn reconstruct_gxf(
    mrna_path: &Path,
    genome_path: &Path,
    gff3_path: Option<&Path>,
    no_good_path: Option<&Path>,
    search_range: BigInt,
    max_pre_hits: BigInt,
    threads: usize,
    mut log: impl FnMut(&str),
) -> Result<RebuildResult, String> {
    for (label, path) in [("DNA", genome_path), ("mRNA", mrna_path)] {
        if !path.is_file() {
            return Err(format!("Input {label} file not found: {}", path.display()));
        }
    }

    let mrna_bytes = std::fs::read(mrna_path).map_err(|error| error.to_string())?;
    let genome_bytes = std::fs::read(genome_path).map_err(|error| error.to_string())?;
    let mrna_index = FastaIndex::from_bytes(&mrna_bytes);
    let genome_index = FastaIndex::from_bytes(&genome_bytes);
    let query_records =
        read_fasta(Program::Blastn, Role::Query, &mrna_bytes).map_err(|error| error.to_string())?;
    let subject_records = read_fasta(Program::Blastn, Role::Subject, &genome_bytes)
        .map_err(|error| error.to_string())?;

    log("[GXFReBuild] Building BLAST database for the genome FASTA...");
    log(&format!(
        "[GXFReBuild] Running blastn (max pre-hits {max_pre_hits}, {threads} thread(s))..."
    ));
    let max_pre_hits_text = max_pre_hits.to_string();
    let threads_text = threads.to_string();
    let search = validate(
        Program::Blastn,
        &[
            "-num_threads",
            threads_text.as_str(),
            "-evalue",
            "10",
            "-max_target_seqs",
            max_pre_hits_text.as_str(),
            "-ungapped",
            "-dust",
            "no",
        ],
    )
    .map_err(|error| error.to_string())?;
    let outcome = run_collect(
        &search,
        Inputs::new(&query_records, &subject_records),
        &["6"],
    )
    .map_err(|error| error.to_string())?;
    log("[GXFReBuild] Reconstructing gene structures...");

    let mut gff_lines = vec!["##gff-version 3".to_string()];
    let mut no_good_lines: Vec<String> = Vec::new();
    let mut result = RebuildResult::default();

    for (q_idx, record) in query_records.iter().enumerate() {
        result.queries += 1;
        let query_def = record_def(record);
        let mut query_len = record.seq().len() as i64;
        if query_len == 0 {
            no_good_lines.push(query_def);
            result.no_good += 1;
            continue;
        }

        let mut btr: Vec<Hsp> = Vec::new();
        let mut positive = vec![0u8; query_len as usize];
        let mut negative = vec![0u8; query_len as usize];
        let mut first_subject_idx: Option<usize> = None;
        if let Some(query_hits) = outcome.query(q_idx) {
            if let Some(subject) = query_hits.subjects().next() {
                first_subject_idx = Some(subject.s_idx);
                for hsp in subject.hsps {
                    let item = Hsp {
                        qstart: hsp.q_start as i64,
                        qend: hsp.q_end as i64,
                        sstart: hsp.s_start as i64,
                        send: hsp.s_end as i64,
                        evalue: hsp.e_value,
                    };
                    btr.push(item);
                    if item.send - item.sstart > 0 {
                        for position in item.qstart..item.qend {
                            if position >= 0 && position < query_len {
                                positive[position as usize] = 1;
                            }
                        }
                    } else {
                        for position in item.qstart..item.qend {
                            if position >= 0 && position < query_len {
                                negative[position as usize] = 1;
                            }
                        }
                    }
                }
            }
        }

        if btr.is_empty() {
            log(&format!("[GXFReBuild] No BLAST match: {query_def}"));
            no_good_lines.push(query_def);
            result.no_good += 1;
            continue;
        }

        let is_rc = positive.iter().sum::<u8>() < negative.iter().sum::<u8>();
        let mut kept: Vec<Hsp> = btr
            .iter()
            .copied()
            .filter(|item| (item.send < item.sstart) == is_rc)
            .collect();
        if kept.is_empty() {
            no_good_lines.push(query_def);
            result.no_good += 1;
            continue;
        }

        let best_start = kept[0].sstart;
        kept.retain(|item| BigInt::from(item.sstart - best_start).abs() <= search_range);
        kept.sort_by_key(|item| (item.qstart, -(item.qend - item.qstart + 1)));
        if kept.is_empty() {
            no_good_lines.push(query_def);
            result.no_good += 1;
            continue;
        }

        let mrna_id = first_token(&query_def);
        let genome_id = first_subject_idx
            .and_then(|index| subject_records.get(index))
            .map(record_def)
            .map(|definition| first_token(&definition))
            .unwrap_or_default();
        let query_seq = mrna_index
            .sequence(&mrna_id)
            .map(|sequence| uppercase_chars(sequence))
            .unwrap_or_default();
        if query_seq.is_empty() {
            log(&format!(
                "[GXFReBuild] mRNA sequence not found for '{mrna_id}'"
            ));
            no_good_lines.push(query_def);
            result.no_good += 1;
            continue;
        }
        if query_seq.len() as i64 != query_len {
            query_len = query_seq.len() as i64;
        }

        let mut exon_id = 0i64;
        let first = kept[0];

        if first.qstart > 1 {
            if is_rc {
                let start_seq = uppercase_chars(&reverse_complement(
                    &query_seq[..(first.qstart - 1) as usize],
                ));
                let subject = normalize_subject(&genome_index.subseq(
                    &genome_id,
                    BigInt::from(first.sstart),
                    BigInt::from(first.sstart) + &search_range,
                ));
                let found = find_chars(&subject, &start_seq, 0)
                    .map(|position| position as i64)
                    .unwrap_or(-1);
                if found <= 0 {
                    no_good_lines.push(query_def.clone());
                    result.no_good += 1;
                }
                let cur_pos = first.sstart + found + 1;
                gff_lines.push(make_exon(
                    &genome_id,
                    BigInt::from(cur_pos),
                    BigInt::from(cur_pos + start_seq.len() as i64),
                    "-",
                    exon_id,
                    &mrna_id,
                    &[1, first.qstart - 1],
                ));
                exon_id += 1;
                result.exons += 1;
            } else {
                let start_seq = &query_seq[..(first.qstart - 1) as usize];
                let subject = normalize_subject(&genome_index.subseq(
                    &genome_id,
                    BigInt::from(first.sstart) - &search_range,
                    BigInt::from(first.sstart - 1),
                ));
                let mut max_k: i64 = 0;
                let mut cur_k: i64 = 0;
                while cur_k != -1 {
                    max_k = cur_k;
                    cur_k = find_chars(&subject, start_seq, (cur_k + 1) as usize)
                        .map(|position| position as i64)
                        .unwrap_or(-1);
                }
                if cur_k <= 0 {
                    no_good_lines.push(query_def.clone());
                    result.no_good += 1;
                }
                let max_k_coord = BigInt::from(max_k + first.sstart) - &search_range;
                gff_lines.push(make_exon(
                    &genome_id,
                    &max_k_coord + 1,
                    &max_k_coord + BigInt::from(first.qstart - 1),
                    "+",
                    exon_id,
                    &mrna_id,
                    &[1, first.qstart - 1],
                ));
                exon_id += 1;
                result.exons += 1;
            }
        }

        let mut included: Vec<usize> = Vec::new();
        let mut used: Vec<usize> = vec![0, 0];
        let mut cur_index = 1usize;
        while cur_index < kept.len() {
            let pre_index = *used.last().unwrap();
            let pre_pre_index = used[used.len() - 2];
            let mut pre = kept[pre_index];
            let pre_pre = kept[pre_pre_index];
            let mut cur = kept[cur_index];

            if pre.qend >= cur.qend {
                included.push(cur_index);
                cur_index += 1;
                continue;
            }
            if cur_index < kept.len() - 1
                && pre.qend + 1 >= kept[cur_index + 1].qstart
                && kept[cur_index + 1].qend > cur.qend
            {
                included.push(cur_index);
                cur_index += 1;
                continue;
            }
            if pre_index > 1 && pre_pre.qend > cur.qstart && pre.qend < cur.qend {
                included.push(pre_index);
                used.pop();
                cur_index -= 1;
                continue;
            }
            if cur.qstart < pre.qstart && pre.qend < cur.qend {
                included.push(pre_index);
                used.pop();
                cur_index -= 1;
                continue;
            }
            if !is_rc {
                if BigInt::from(pre.send - cur.sstart).abs() > search_range {
                    included.push(cur_index);
                    cur_index += 1;
                    continue;
                }
            } else if BigInt::from(pre.sstart - cur.send).abs() > search_range {
                included.push(cur_index);
                cur_index += 1;
                continue;
            }
            if pre.qend >= cur.qstart {
                let step = pre.qend - cur.qstart + 1;
                if pre.evalue < cur.evalue {
                    cur.qstart += step;
                    if !is_rc {
                        cur.sstart += step;
                    } else {
                        cur.sstart -= step;
                    }
                } else {
                    pre.qend -= step;
                    if !is_rc {
                        pre.send -= step;
                    } else {
                        pre.send += step;
                    }
                }
            } else if pre.qend < cur.qstart - 1 {
                let search_seq_slice = &query_seq[pre.qend as usize..cur.qstart as usize];
                let search_seq = if is_rc {
                    uppercase_chars(&reverse_complement(search_seq_slice))
                } else {
                    search_seq_slice.to_vec()
                };
                let subject = normalize_subject(&genome_index.subseq(
                    &genome_id,
                    BigInt::from(pre.send),
                    BigInt::from(cur.sstart - 1),
                ));
                let found = find_chars(&subject, &search_seq, 0)
                    .map(|position| position as i64)
                    .unwrap_or(-1);
                let cur_start = found + pre.send + 1;
                let strand = if is_rc { "-" } else { "+" };
                gff_lines.push(make_exon(
                    &genome_id,
                    BigInt::from(cur_start + 1),
                    BigInt::from(cur_start + search_seq.len() as i64 - 1),
                    strand,
                    exon_id,
                    &mrna_id,
                    &[pre.qend + 1, cur.qstart - 1],
                ));
                exon_id += 1;
                result.exons += 1;
            }
            kept[pre_index] = pre;
            kept[cur_index] = cur;
            used.push(cur_index);
            cur_index += 1;
        }

        let included_set: HashSet<usize> = included.into_iter().collect();
        let clean: Vec<Hsp> = kept
            .iter()
            .enumerate()
            .filter(|(index, _)| !included_set.contains(index))
            .map(|(_, item)| *item)
            .collect();
        if clean.is_empty() {
            no_good_lines.push(query_def);
            result.no_good += 1;
            continue;
        }

        for item in &clean {
            if is_rc {
                gff_lines.push(make_exon(
                    &genome_id,
                    BigInt::from(item.send),
                    BigInt::from(item.sstart),
                    "-",
                    exon_id,
                    &mrna_id,
                    &[item.qstart, item.qend],
                ));
            } else {
                gff_lines.push(make_exon(
                    &genome_id,
                    BigInt::from(item.sstart),
                    BigInt::from(item.send),
                    "+",
                    exon_id,
                    &mrna_id,
                    &[item.qstart, item.qend],
                ));
            }
            exon_id += 1;
            result.exons += 1;
        }

        let last = *clean.last().unwrap();
        if last.qend < query_seq.len() as i64 {
            if is_rc {
                let end_seq =
                    uppercase_chars(&reverse_complement(&query_seq[last.qend as usize..]));
                let subject = normalize_subject(&genome_index.subseq(
                    &genome_id,
                    BigInt::from(last.send) - &search_range,
                    BigInt::from(last.send),
                ));
                let mut found = find_chars(&subject, &end_seq, 0)
                    .map(|position| position as i64)
                    .unwrap_or(-1);
                if found == -1 {
                    log(&format!(
                        "[GXFReBuild] Warning: query '{mrna_id}' and genome '{genome_id}' do not match at the 3' end."
                    ));
                    found = 100;
                    no_good_lines.push(query_def);
                    result.no_good += 1;
                }
                let end_pos = BigInt::from(found + last.send) - &search_range;
                gff_lines.push(make_exon(
                    &genome_id,
                    &end_pos + 1,
                    &end_pos + BigInt::from(end_seq.len()),
                    "-",
                    exon_id,
                    &mrna_id,
                    &[last.qend + 1, query_len],
                ));
            } else {
                let end_seq = &query_seq[last.qend as usize..];
                let subject = normalize_subject(&genome_index.subseq(
                    &genome_id,
                    BigInt::from(last.send),
                    BigInt::from(last.send) + &search_range,
                ));
                let mut found = find_chars(&subject, end_seq, 0)
                    .map(|position| position as i64)
                    .unwrap_or(-1);
                if found == -1 {
                    log(&format!(
                        "[GXFReBuild] Warning: query '{mrna_id}' and genome '{genome_id}' do not match at the 3' end."
                    ));
                    found = 100;
                    no_good_lines.push(query_def);
                    result.no_good += 1;
                }
                let end_pos = found + last.send;
                gff_lines.push(make_exon(
                    &genome_id,
                    BigInt::from(end_pos),
                    BigInt::from(end_pos + end_seq.len() as i64),
                    "+",
                    exon_id,
                    &mrna_id,
                    &[last.qend + 1, query_len],
                ));
            }
            result.exons += 1;
        }

        result.reconstructed += 1;
    }

    result.gff3_text = format!("{}\n", gff_lines.join("\n"));
    result.nogood_text = no_good_lines
        .iter()
        .map(|line| format!("{line}\n"))
        .collect();
    if let Some(path) = gff3_path {
        std::fs::write(path, &result.gff3_text).map_err(|error| error.to_string())?;
    }
    if let Some(path) = no_good_path {
        std::fs::write(path, &result.nogood_text).map_err(|error| error.to_string())?;
    }
    Ok(result)
}

fn format_preview(text: &str) -> String {
    let characters: Vec<char> = text.chars().collect();
    if characters.len() > PREVIEW_LIMIT {
        let mut preview: String = characters[..PREVIEW_LIMIT].iter().collect();
        preview.push_str(
            "\n# ... Result truncated at 1,000,000 characters. Set an output file to save the full content.\n",
        );
        preview
    } else {
        text.to_string()
    }
}

fn build_result_text(
    result: &RebuildResult,
    mrna_path: &str,
    dna_path: &str,
    gff3_path: Option<&Path>,
    nogood_path: Option<&Path>,
) -> String {
    let gff3_inline = gff3_path.is_none();
    let nogood_inline = nogood_path.is_none();
    let mut lines = vec![
        "# GXF Re-build from Sequences".to_string(),
        format!("Queries: {}", result.queries),
        format!("Reconstructed: {}", result.reconstructed),
        format!("Not good IDs: {}", result.no_good),
        format!("Exon records: {}", result.exons),
        String::new(),
        format!("mRNA input: {mrna_path}"),
        format!("Genome input: {dna_path}"),
        format!(
            "GFF3 output: {}",
            if gff3_inline {
                "(Result tab only)".to_string()
            } else {
                gff3_path.unwrap().to_string_lossy().into_owned()
            }
        ),
        format!(
            "Not good ID output: {}",
            if nogood_inline {
                "(Result tab only)".to_string()
            } else {
                nogood_path.unwrap().to_string_lossy().into_owned()
            }
        ),
    ];
    if gff3_inline || nogood_inline {
        lines.push(String::new());
        lines.push(
            "Note: TBtools also reports genes whose ends were extended as 'not good'; the list follows its rule exactly."
                .to_string(),
        );
    }
    if gff3_inline {
        lines.push(String::new());
        lines.push("--- Reconstructed GFF3 ---".to_string());
        lines.push(format_preview(&result.gff3_text));
    }
    if nogood_inline {
        lines.push(String::new());
        lines.push("--- Not good IDs ---".to_string());
        lines.push(format_preview(&result.nogood_text));
    }
    format!("{}\n", lines.join("\n"))
}

fn file_stem(path: &str) -> String {
    super::python_stem::python_stem(path)
}

fn resolve_output(text: &str, default_name: &str) -> Option<PathBuf> {
    let text = text.trim();
    if text.is_empty() {
        return None;
    }
    let path = Path::new(text);
    if path.is_dir() {
        Some(path.join(default_name))
    } else {
        Some(path.to_path_buf())
    }
}

fn parse_positive_int(text: &str) -> Option<BigInt> {
    let text = text.trim();
    if text.is_empty() {
        return None;
    }
    let value = parse_python_bigint(text)?;
    bigint_is_positive(&value).then_some(value)
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Re-build from Sequences page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let mrna_entry = widget::<gtk::Entry>(builder, "mrna_entry")?;
    let mrna_browse_btn = widget::<gtk::Button>(builder, "mrna_browse_btn")?;
    let dna_entry = widget::<gtk::Entry>(builder, "dna_entry")?;
    let dna_browse_btn = widget::<gtk::Button>(builder, "dna_browse_btn")?;
    let output_gff3_entry = widget::<gtk::Entry>(builder, "output_gff3_entry")?;
    let output_gff3_btn = widget::<gtk::Button>(builder, "output_gff3_btn")?;
    let output_nogood_entry = widget::<gtk::Entry>(builder, "output_nogood_entry")?;
    let output_nogood_btn = widget::<gtk::Button>(builder, "output_nogood_btn")?;
    let search_range_entry = widget::<gtk::Entry>(builder, "search_range_entry")?;
    let max_pre_hits_entry = widget::<gtk::Entry>(builder, "max_pre_hits_entry")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &mrna_browse_btn,
        &mrna_entry,
        window,
        false,
        "Select Input mRNA Fasta File",
    );
    bind_file_chooser(
        &dna_browse_btn,
        &dna_entry,
        window,
        false,
        "Select Input DNA Fasta File",
    );
    bind_file_chooser(
        &output_gff3_btn,
        &output_gff3_entry,
        window,
        true,
        "Save Output GFF3 File",
    );
    bind_file_chooser(
        &output_nogood_btn,
        &output_nogood_entry,
        window,
        true,
        "Save Not Good ID File",
    );
    attach_drop_target(&mrna_entry, false);
    attach_drop_target(&dna_entry, false);
    attach_drop_target(&output_gff3_entry, true);
    attach_drop_target(&output_nogood_entry, true);

    let busy = Rc::new(Cell::new(false));
    let run_state = RunState::new(run_button.clone(), progress_bar.clone());
    {
        let busy = busy.clone();
        let mrna_entry = mrna_entry.clone();
        let dna_entry = dna_entry.clone();
        let output_gff3_entry = output_gff3_entry.clone();
        let output_nogood_entry = output_nogood_entry.clone();
        let search_range_entry = search_range_entry.clone();
        let max_pre_hits_entry = max_pre_hits_entry.clone();
        let run_button = run_button.clone();
        let result_textview = result_textview.clone();
        let log_textview = log_textview.clone();
        run_button.connect_clicked(move |_| {
            if busy.get() {
                return;
            }
            let mrna_path = mrna_entry.text().trim().to_string();
            let dna_path = dna_entry.text().trim().to_string();
            if mrna_path.is_empty() || !Path::new(&mrna_path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFReBuild] Error: mRNA FASTA file not found: {}",
                        if mrna_path.is_empty() {
                            "(not set)"
                        } else {
                            &mrna_path
                        }
                    ),
                );
                return;
            }
            if dna_path.is_empty() || !Path::new(&dna_path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFReBuild] Error: DNA FASTA file not found: {}",
                        if dna_path.is_empty() {
                            "(not set)"
                        } else {
                            &dna_path
                        }
                    ),
                );
                return;
            }
            let search_raw = search_range_entry.text().trim().to_string();
            let Some(search_range) = parse_positive_int(&search_raw) else {
                append_log(
                    &log_textview,
                    "[GXFReBuild] Error: Search Range must be a positive integer.",
                );
                return;
            };
            let max_raw = max_pre_hits_entry.text().trim().to_string();
            let Some(max_pre_hits) = parse_positive_int(&max_raw) else {
                append_log(
                    &log_textview,
                    "[GXFReBuild] Error: Max Pre Hits must be a positive integer.",
                );
                return;
            };

            let stem = file_stem(&mrna_path);
            let gff3_name = format!("{stem}.rebuilt.gff3");
            let nogood_name = format!("{stem}.noGoodIDs.txt");
            let gff3_path =
                resolve_output(&output_gff3_entry.text(), &gff3_name);
            let nogood_path =
                resolve_output(&output_nogood_entry.text(), &nogood_name);
            busy.set(true);
            append_log(
                &log_textview,
                &format!("[GXFReBuild] Starting: mRNA={mrna_path} genome={dna_path}"),
            );
            append_log(
                &log_textview,
                &format!(
                    "[GXFReBuild] Options: Search Range={search_range}, Max Pre Hits={max_pre_hits}"
                ),
            );

            let mrna_for_worker = mrna_path.clone();
            let dna_for_worker = dna_path.clone();
            let gff3_for_worker = gff3_path.clone();
            let nogood_for_worker = nogood_path.clone();
            let result_textview_done = result_textview.clone();
            let log_textview_done = log_textview.clone();
            let log_textview_for_done = log_textview.clone();
            let busy_done = busy.clone();
            run_state.run_with_logs(
                move |logs| {
                    reconstruct_gxf(
                        Path::new(&mrna_for_worker),
                        Path::new(&dna_for_worker),
                        gff3_for_worker.as_deref(),
                        nogood_for_worker.as_deref(),
                        search_range,
                        max_pre_hits,
                        THREADS,
                        |message| {
                            let _ = logs.send(message.to_string());
                        },
                    )
                },
                move |message| append_log(&log_textview_done, &message),
                move |outcome| {
                    busy_done.set(false);
                    match outcome {
                        Err(error) => {
                            append_log(
                                &log_textview_for_done,
                                &format!("[GXFReBuild] Error: {error}"),
                            );
                            set_result(
                                &result_textview_done,
                                &format!(
                                    "# GXF Re-build from Sequences\n\nError:\n{error}\n"
                                ),
                            );
                        }
                        Ok(result) => {
                            set_result(
                                &result_textview_done,
                                &build_result_text(
                                    &result,
                                    &mrna_path,
                                    &dna_path,
                                    gff3_path.as_deref(),
                                    nogood_path.as_deref(),
                                ),
                            );
                            append_log(
                                &log_textview_for_done,
                                &format!(
                                    "[GXFReBuild] Finished: {} reconstructed, {} not good, {} exon record(s).",
                                    result.reconstructed, result.no_good, result.exons
                                ),
                            );
                            if let Some(path) = &gff3_path {
                                append_log(
                                    &log_textview_for_done,
                                    &format!(
                                        "[GXFReBuild] GFF3 written to: {}",
                                        path.display()
                                    ),
                                );
                            }
                            if let Some(path) = &nogood_path {
                                append_log(
                                    &log_textview_for_done,
                                    &format!(
                                        "[GXFReBuild] Not good IDs written to: {}",
                                        path.display()
                                    ),
                                );
                            }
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-rebuild-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/gxf_rebuild")
            .join(name)
    }

    fn read_fixture(name: &str) -> String {
        std::fs::read_to_string(fixture(name)).unwrap()
    }

    fn result_from_fixtures() -> RebuildResult {
        RebuildResult {
            queries: 5,
            reconstructed: 4,
            no_good: 5,
            exons: 10,
            gff3_text: read_fixture("result.gff3"),
            nogood_text: read_fixture("result.noGoodIDs.txt"),
        }
    }

    #[test]
    fn losat_reconstruction_matches_python_outputs_and_events() {
        let work_dir = temp_path("work");
        std::fs::create_dir_all(&work_dir).unwrap();
        let gff3 = work_dir.join("result.gff3");
        let nogood = work_dir.join("result.noGoodIDs.txt");
        let mut events = Vec::new();
        let result = reconstruct_gxf(
            &fixture("mrna.fa"),
            &fixture("genome.fa"),
            Some(&gff3),
            Some(&nogood),
            BigInt::from(20_000),
            BigInt::from(500),
            2,
            |message| events.push(message.to_string()),
        )
        .unwrap();
        let stats = format!(
            "queries={}\nreconstructed={}\nno_good={}\nexons={}\n",
            result.queries, result.reconstructed, result.no_good, result.exons
        );
        assert_eq!(stats, read_fixture("stats.txt"));
        assert_eq!(
            std::fs::read_to_string(&gff3).unwrap(),
            read_fixture("result.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(&nogood).unwrap(),
            read_fixture("result.noGoodIDs.txt")
        );
        assert_eq!(result.gff3_text, read_fixture("result.gff3"));
        assert_eq!(result.nogood_text, read_fixture("result.noGoodIDs.txt"));
        assert!(
            events.iter().any(|event| {
                event.contains("Running blastn (max pre-hits 500, 2 thread(s))...")
            })
        );
        for event in read_fixture("expected_events.txt").lines() {
            assert!(
                events.iter().any(|line| line == event),
                "missing event: {event:?} in {events:?}"
            );
        }
        let _ = std::fs::remove_dir_all(work_dir);
    }

    #[test]
    fn result_text_and_preview_match_python() {
        let result = result_from_fixtures();
        assert_eq!(
            build_result_text(&result, "mrna.fa", "genome.fa", None, None),
            read_fixture("result.inline.txt")
        );
        assert_eq!(
            build_result_text(
                &result,
                "mrna.fa",
                "genome.fa",
                Some(Path::new("out.gff3")),
                Some(Path::new("out.noGoodIDs.txt")),
            ),
            read_fixture("result.files.txt")
        );
        let preview = format_preview(&"A".repeat(PREVIEW_LIMIT + 1));
        assert_eq!(
            preview,
            format!(
                "{}\n# ... Result truncated at 1,000,000 characters. Set an output file to save the full content.\n",
                "A".repeat(PREVIEW_LIMIT)
            )
        );
        assert_eq!(
            format_preview("short"),
            "short",
            "shorter content is not truncated"
        );
    }

    #[test]
    fn fasta_index_and_validation_helpers_match_python() {
        let index =
            FastaIndex::from_bytes(b">chr1 first\nACGT acgt\n>chr1 duplicate\nTTTT\n>chr2\nNN\n");
        assert_eq!(
            index.sequence("chr1").unwrap().iter().collect::<String>(),
            "ACGTacgt"
        );
        assert_eq!(
            index
                .subseq("chr1", BigInt::from(2), BigInt::from(4))
                .iter()
                .collect::<String>(),
            "CGT"
        );
        assert_eq!(
            index
                .subseq("chr1", BigInt::from(4), BigInt::from(2))
                .iter()
                .collect::<String>(),
            "ACG"
        );
        assert_eq!(
            index
                .subseq("chr1", BigInt::from(0), BigInt::from(100))
                .iter()
                .collect::<String>(),
            "ACGTacgt"
        );
        assert!(
            index
                .subseq("missing", BigInt::from(1), BigInt::from(2))
                .is_empty()
        );
        assert_eq!(
            index.sequence("chr2").unwrap().iter().collect::<String>(),
            "NN"
        );
        assert_eq!(format_preview(""), "");

        let work_dir = temp_path("validation");
        std::fs::create_dir_all(&work_dir).unwrap();
        let mrna = work_dir.join("mrna.fa");
        std::fs::write(&mrna, ">q\nACGT\n").unwrap();
        let missing = work_dir.join("missing.fa");
        assert_eq!(
            reconstruct_gxf(
                &mrna,
                &missing,
                None,
                None,
                BigInt::from(20_000),
                BigInt::from(500),
                2,
                |_| {}
            )
            .unwrap_err(),
            format!("Input DNA file not found: {}", missing.display())
        );
        assert_eq!(file_stem("dir/foo.bar.fa"), "foo.bar");
        assert_eq!(
            resolve_output("", "x").as_deref(),
            None,
            "blank output stays inline"
        );
        let directory = resolve_output(&work_dir.to_string_lossy(), "default.gff3").unwrap();
        assert_eq!(directory, work_dir.join("default.gff3"));
        assert_eq!(parse_positive_int("20_000").unwrap().to_string(), "20000");
        assert_eq!(parse_positive_int("0"), None);
        assert_eq!(parse_positive_int("bad"), None);
        let _ = std::fs::remove_dir_all(work_dir);
    }
}

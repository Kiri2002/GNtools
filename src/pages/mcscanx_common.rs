use std::collections::HashMap;
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU64, Ordering};

use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};

use super::blast_defaults::{BLASTDB_LOCK, format_plain_evalue};
use super::fasta_id_utils::{format_fasta_record, read_fasta_file};
use super::gxf_io::{GxfType, detect_gxf_type, parse_gxf_records, read_gxf_text};
use super::orf_utils::{reverse_complement, translate_sequence};
use super::python_numeric::parse_python_float;

const MCSCANX_LABEL: &str = "[MCScanX]";
static NEXT_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Engine {
    External,
    Java,
}

impl Engine {
    pub(crate) fn label(self) -> &'static str {
        match self {
            Self::External => "external MCScanX",
            Self::Java => "Java MCScanX",
        }
    }
}

#[derive(Debug, Clone)]
pub(crate) struct McscanxRun {
    pub(crate) engine: &'static str,
    pub(crate) output_dir: String,
    pub(crate) collinearity: String,
}

#[derive(Debug, Clone)]
pub(crate) struct OneStepResult {
    pub(crate) engine: &'static str,
    pub(crate) output_dir: String,
    pub(crate) collinearity: String,
    pub(crate) species1_genes: usize,
    pub(crate) species2_genes: usize,
    pub(crate) blast_hits: usize,
    pub(crate) prefix1: String,
    pub(crate) prefix2: String,
}

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new(prefix: &str) -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
            let path =
                std::env::temp_dir().join(format!("gntools-{prefix}-{}-{id}", std::process::id()));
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
            .unwrap_or_else(|| "could not create a temporary workspace".to_string()))
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempWorkspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

struct BlastdbGuard {
    previous: Option<OsString>,
}

impl BlastdbGuard {
    fn new(path: &Path) -> Self {
        let previous = std::env::var_os("BLASTDB");
        unsafe {
            std::env::set_var("BLASTDB", path);
        }
        Self { previous }
    }
}

impl Drop for BlastdbGuard {
    fn drop(&mut self) {
        unsafe {
            match &self.previous {
                Some(value) => std::env::set_var("BLASTDB", value),
                None => std::env::remove_var("BLASTDB"),
            }
        }
    }
}

fn executable_on_path(name: &str) -> Option<PathBuf> {
    let path = std::env::var_os("PATH")?;
    for directory in std::env::split_paths(&path) {
        let candidate = directory.join(name);
        if candidate.is_file() {
            return Some(candidate);
        }
    }
    None
}

fn env_file(variable: &str) -> Result<Option<PathBuf>, String> {
    let Some(value) = std::env::var_os(variable) else {
        return Ok(None);
    };
    let path = PathBuf::from(value);
    if !path.is_file() {
        return Err(format!(
            "{variable} does not point to a file: {}",
            path.display()
        ));
    }
    Ok(Some(path))
}

fn external_mcscanx_program() -> Result<PathBuf, String> {
    if let Some(path) = env_file("GNTOOLS_MCSCANX")? {
        return Ok(path);
    }
    executable_on_path("MCScanX").ok_or_else(|| {
        "MCScanX was not found on PATH. Install MCScanX or set GNTOOLS_MCSCANX.".to_string()
    })
}

fn java_program() -> Result<PathBuf, String> {
    if let Some(path) = env_file("GNTOOLS_JAVA")? {
        return Ok(path);
    }
    executable_on_path("java")
        .ok_or_else(|| "java was not found on PATH. Install Java or set GNTOOLS_JAVA.".to_string())
}

fn find_jar_in_tools_dir(directory: &Path) -> Option<PathBuf> {
    if directory.join("TBtools_JRE1.6.jar").is_file() {
        return Some(directory.join("TBtools_JRE1.6.jar"));
    }
    let entries = fs::read_dir(directory).ok()?;
    let mut candidates: Vec<PathBuf> = entries
        .flatten()
        .map(|entry| entry.path())
        .filter(|path| path.is_dir())
        .collect();
    candidates.sort();
    for candidate in candidates {
        let jar = candidate.join("TBtools_JRE1.6.jar");
        if jar.is_file() {
            return Some(jar);
        }
    }
    None
}

fn mcscanx_jar() -> Result<PathBuf, String> {
    for variable in ["GNTOOLS_MCSCANX_JAR", "MCSCANX_JAR", "TBTOOLS_JAR"] {
        if let Some(path) = env_file(variable)? {
            return Ok(path);
        }
    }
    let mut directories = Vec::new();
    if let Ok(current) = std::env::current_dir() {
        directories.push(current.join("tb_tools"));
    }
    if let Some(home) = std::env::var_os("HOME") {
        let home = PathBuf::from(home);
        directories.push(home.join("tb_tools"));
        directories.push(home.join("TBtools"));
    }
    for directory in directories {
        if let Some(path) = find_jar_in_tools_dir(&directory) {
            return Ok(path);
        }
    }
    Err(
        "MCScanX jar not found. Set GNTOOLS_MCSCANX_JAR to a TBtools jar containing org.mcscanx.MCScanX."
            .to_string(),
    )
}

fn command_output(
    program: &Path,
    arguments: &[String],
    cwd: Option<&Path>,
) -> Result<Output, String> {
    let mut command = Command::new(program);
    command.args(arguments);
    if let Some(cwd) = cwd {
        command.current_dir(cwd);
    }
    command
        .output()
        .map_err(|error| format!("Could not run {}: {error}", program.display()))
}

fn command_failed(label: &str, output: &Output) -> String {
    let stderr = String::from_utf8_lossy(&output.stderr).trim().to_string();
    let stdout = String::from_utf8_lossy(&output.stdout).trim().to_string();
    let detail = if !stderr.is_empty() { stderr } else { stdout };
    if detail.is_empty() {
        format!("{label} failed")
    } else {
        format!("{label} failed: {detail}")
    }
}

fn copy_recursive(source: &Path, target: &Path) -> Result<(), String> {
    if source.is_dir() {
        fs::create_dir_all(target).map_err(|error| error.to_string())?;
        for entry in fs::read_dir(source).map_err(|error| error.to_string())? {
            let entry = entry.map_err(|error| error.to_string())?;
            copy_recursive(&entry.path(), &target.join(entry.file_name()))?;
        }
    } else {
        fs::copy(source, target).map_err(|error| error.to_string())?;
    }
    Ok(())
}

fn run_engine(
    gff_path: &Path,
    blast_path: &Path,
    out_dir: &Path,
    stem: &str,
    engine: Engine,
    log: &mut dyn FnMut(&str),
) -> Result<McscanxRun, String> {
    if !gff_path.is_file() {
        return Err(format!("GFF file not found: {}", gff_path.display()));
    }
    if !blast_path.is_file() {
        return Err(format!("BLAST file not found: {}", blast_path.display()));
    }
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;
    if !out_dir.is_dir() {
        return Err(format!(
            "Output directory is not a directory: {}",
            out_dir.display()
        ));
    }
    let safe_stem = if stem.trim().is_empty() {
        "mcscanx"
    } else {
        stem.trim()
    };
    let collinearity = out_dir.join(format!("{safe_stem}.collinearity"));
    match engine {
        Engine::External => {
            let program = external_mcscanx_program()?;
            let workspace = TempWorkspace::new("mcscanx")?;
            let local_gff = workspace.path().join(format!("{safe_stem}.gff"));
            let local_blast = workspace.path().join(format!("{safe_stem}.blast"));
            fs::copy(gff_path, &local_gff).map_err(|error| error.to_string())?;
            fs::copy(blast_path, &local_blast).map_err(|error| error.to_string())?;
            log(&format!("{MCSCANX_LABEL} Running {} ...", engine.label()));
            let output =
                command_output(&program, &[safe_stem.to_string()], Some(workspace.path()))?;
            if !output.status.success() {
                return Err(command_failed("MCScanX", &output));
            }
            let local_collinearity = workspace.path().join(format!("{safe_stem}.collinearity"));
            if !local_collinearity.is_file() {
                return Err(format!(
                    "MCScanX did not create {}",
                    local_collinearity.display()
                ));
            }
            for entry in fs::read_dir(workspace.path()).map_err(|error| error.to_string())? {
                let entry = entry.map_err(|error| error.to_string())?;
                let name = entry.file_name();
                let name_text = name.to_string_lossy();
                if name_text == format!("{safe_stem}.gff")
                    || name_text == format!("{safe_stem}.blast")
                {
                    continue;
                }
                copy_recursive(&entry.path(), &out_dir.join(name))?;
            }
        }
        Engine::Java => {
            let java = java_program()?;
            let jar = mcscanx_jar()?;
            let _ = fs::remove_file(&collinearity);
            log(&format!("{MCSCANX_LABEL} Running {} ...", engine.label()));
            let arguments = vec![
                "-cp".to_string(),
                jar.to_string_lossy().into_owned(),
                "org.mcscanx.MCScanX".to_string(),
                "--gff".to_string(),
                gff_path.to_string_lossy().into_owned(),
                "--blast".to_string(),
                blast_path.to_string_lossy().into_owned(),
                "--output".to_string(),
                collinearity.to_string_lossy().into_owned(),
            ];
            let output = command_output(&java, &arguments, None)?;
            if !output.status.success() {
                return Err(command_failed("MCScanX Java", &output));
            }
            if !collinearity.is_file() {
                return Err(format!(
                    "MCScanX Java did not create {}",
                    collinearity.display()
                ));
            }
        }
    }
    log(&format!("{MCSCANX_LABEL} Wrote {}", collinearity.display()));
    Ok(McscanxRun {
        engine: engine.label(),
        output_dir: out_dir.display().to_string(),
        collinearity: collinearity.display().to_string(),
    })
}

pub(crate) fn quick_run_mcscanx(
    blast_path: &Path,
    gff_path: &Path,
    out_dir: &Path,
    engine: Engine,
    log: &mut dyn FnMut(&str),
) -> Result<McscanxRun, String> {
    let stem = gff_path
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_else(|| "mcscanx".to_string());
    run_engine(gff_path, blast_path, out_dir, &stem, engine, log)
}

#[derive(Debug)]
struct SpeciesExtract {
    genome_out: PathBuf,
    cds_out: PathBuf,
    pep_out: PathBuf,
    gff_out: PathBuf,
    proteins: Vec<(String, String)>,
    gff_lines: Vec<String>,
    genes: usize,
}

fn first_attribute(attributes: &[(String, Vec<String>)], keys: &[&str]) -> Option<String> {
    for key in keys {
        if let Some((_, values)) = attributes
            .iter()
            .find(|(attribute_key, _)| attribute_key == key)
        {
            if let Some(value) = values.first() {
                if !value.is_empty() {
                    return Some(value.clone());
                }
            }
        }
    }
    None
}

fn species_stem(prefix: &str, fallback: &str) -> String {
    let cleaned: String = prefix
        .trim()
        .chars()
        .map(|character| {
            if character.is_ascii_alphanumeric() || matches!(character, '_' | '-' | '.') {
                character
            } else {
                '_'
            }
        })
        .collect();
    if cleaned.trim_matches('_').is_empty() {
        fallback.to_string()
    } else {
        cleaned
    }
}

fn extract_species(
    genome_path: &Path,
    gff_path: &Path,
    prefix: &str,
    out_dir: &Path,
    label: &str,
    log: &mut dyn FnMut(&str),
) -> Result<SpeciesExtract, String> {
    if !genome_path.is_file() {
        return Err(format!(
            "{label} genome FASTA not found: {}",
            genome_path.display()
        ));
    }
    if !gff_path.is_file() {
        return Err(format!("{label} GFF/GTF not found: {}", gff_path.display()));
    }
    let genome_records = read_fasta_file(genome_path)?;
    if genome_records.is_empty() {
        return Err(format!(
            "No FASTA records were found in {}",
            genome_path.display()
        ));
    }
    let mut genome_map: HashMap<String, String> = HashMap::new();
    let mut genome_lines = String::new();
    for (header, sequence) in &genome_records {
        let identifier = header.split_whitespace().next().unwrap_or(header);
        genome_map.insert(identifier.to_string(), sequence.clone());
        genome_lines.push_str(&format_fasta_record(
            &format!("{prefix}{identifier}"),
            sequence,
        ));
    }
    let text = read_gxf_text(gff_path)?;
    let gxf_type = detect_gxf_type(&text).unwrap_or(GxfType::Gtf);
    let records = parse_gxf_records(&text, gxf_type)?;
    struct Piece {
        chromosome: String,
        start: i64,
        end: i64,
        strand: String,
    }
    let mut group_order: Vec<String> = Vec::new();
    let mut groups: HashMap<String, Vec<Piece>> = HashMap::new();
    for record in &records {
        if !record.feature.to_lowercase().contains("cds") {
            continue;
        }
        let Some(parent) = first_attribute(&record.attributes, &["Parent", "transcript_id"]) else {
            continue;
        };
        let (Some(start), Some(end)) = (
            parse_python_float(&record.start),
            parse_python_float(&record.end),
        ) else {
            continue;
        };
        if !groups.contains_key(&parent) {
            group_order.push(parent.clone());
        }
        groups.entry(parent).or_default().push(Piece {
            chromosome: record.chr.clone(),
            start: start as i64,
            end: end as i64,
            strand: record.strand.clone(),
        });
    }
    let stem = species_stem(prefix, label);
    let genome_out = out_dir.join(format!("{stem}.genome.fa"));
    let cds_out = out_dir.join(format!("{stem}.cds.fa"));
    let pep_out = out_dir.join(format!("{stem}.pep.fa"));
    let gff_out = out_dir.join(format!("{stem}.gff"));

    let mut cds_lines = String::new();
    let mut pep_lines = String::new();
    let mut proteins = Vec::new();
    let mut gff_lines = Vec::new();
    for parent in &group_order {
        let Some(pieces) = groups.get(parent) else {
            continue;
        };
        let Some(first) = pieces.first() else {
            continue;
        };
        let Some(genome_sequence) = genome_map.get(&first.chromosome) else {
            log(&format!(
                "{MCSCANX_LABEL} Missing chromosome {} for {parent}",
                first.chromosome
            ));
            continue;
        };
        let mut pieces_sorted = pieces.iter().collect::<Vec<_>>();
        pieces_sorted.sort_by_key(|piece| (piece.start, piece.end));
        let sequence: Vec<char> = genome_sequence.chars().collect();
        let mut cds = String::new();
        for piece in &pieces_sorted {
            if piece.start < 1 {
                continue;
            }
            let start = (piece.start - 1) as usize;
            let take = piece.end.saturating_sub(piece.start - 1).max(0) as usize;
            cds.extend(sequence.iter().skip(start).take(take));
        }
        if cds.is_empty() {
            continue;
        }
        let plus = first.strand != "-";
        if !plus {
            cds = reverse_complement(&cds);
        }
        let protein = translate_sequence(&cds);
        let identifier = format!("{prefix}{parent}");
        cds_lines.push_str(&format_fasta_record(&identifier, &cds));
        pep_lines.push_str(&format_fasta_record(&identifier, &protein));
        proteins.push((identifier.clone(), protein));
        let start = pieces_sorted
            .iter()
            .map(|piece| piece.start)
            .min()
            .unwrap_or(0);
        let end = pieces_sorted
            .iter()
            .map(|piece| piece.end)
            .max()
            .unwrap_or(0);
        gff_lines.push(format!(
            "{}{}\t{identifier}\t{start}\t{end}",
            prefix, first.chromosome
        ));
    }
    if proteins.is_empty() {
        return Err(format!("No CDS features could be extracted for {label}."));
    }
    fs::write(&genome_out, genome_lines).map_err(|error| error.to_string())?;
    fs::write(&cds_out, cds_lines).map_err(|error| error.to_string())?;
    fs::write(&pep_out, pep_lines).map_err(|error| error.to_string())?;
    fs::write(&gff_out, format!("{}\n", gff_lines.join("\n")))
        .map_err(|error| error.to_string())?;
    log(&format!(
        "{MCSCANX_LABEL} {label}: {} gene(s)",
        proteins.len()
    ));
    let genes = proteins.len();
    Ok(SpeciesExtract {
        genome_out,
        cds_out,
        pep_out,
        gff_out,
        proteins,
        gff_lines,
        genes,
    })
}

fn run_blastp(
    query_path: &Path,
    output_path: &Path,
    evalue: f64,
    threads: usize,
    max_hits: usize,
) -> Result<usize, String> {
    let workspace = TempWorkspace::new("mcscanx-blast")?;
    let genome_text = query_path.to_string_lossy().into_owned();
    let database_path = workspace.path().join("proteins");
    let database_text = database_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    run_makeblastdb(
        &[
            "-blastdb_version",
            "4",
            "-in",
            genome_text.as_str(),
            "-input_type",
            "fasta",
            "-dbtype",
            "prot",
            "-out",
            database_text.as_str(),
            "-parse_seqids",
        ],
        &mut std::io::empty(),
        &mut stdout,
        &mut stderr,
    )
    .map_err(|error| error.to_string())?;
    let query_bytes = fs::read(query_path).map_err(|error| error.to_string())?;
    let query = read_fasta(Program::Blastp, Role::Query, &query_bytes)
        .map_err(|error| error.to_string())?;
    let threads_text = threads.max(1).to_string();
    let max_hits_text = max_hits.max(1).to_string();
    let evalue_text = format_plain_evalue(evalue);
    let search = validate(
        Program::Blastp,
        &[
            "-num_threads",
            threads_text.as_str(),
            "-evalue",
            evalue_text.as_str(),
            "-max_target_seqs",
            max_hits_text.as_str(),
        ],
    )
    .map_err(|error| error.to_string())?;
    let _lock = BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(workspace.path());
    let outcome = run_collect(&search, Inputs::database(&query, "proteins"), &["6"])
        .map_err(|error| error.to_string())?;
    let report = outcome
        .reports
        .first()
        .ok_or_else(|| "LOSAT returned no tabular report".to_string())?;
    let text = String::from_utf8_lossy(&report.bytes);
    let mut filtered = String::new();
    let mut hits = 0usize;
    for line in text.lines() {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 12 {
            continue;
        }
        if columns[0] == columns[1] {
            continue;
        }
        filtered.push_str(line);
        filtered.push('\n');
        hits += 1;
    }
    if hits == 0 {
        return Err("No BLASTP hit passed the E-value threshold.".to_string());
    }
    fs::write(output_path, filtered).map_err(|error| error.to_string())?;
    Ok(hits)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn one_step_mcscanx(
    query_genome: &Path,
    query_gff: &Path,
    prefix1: &str,
    subject_genome: &Path,
    subject_gff: &Path,
    prefix2: &str,
    out_dir: &Path,
    evalue: f64,
    threads: usize,
    max_hits: usize,
    engine: Engine,
    log: &mut dyn FnMut(&str),
) -> Result<OneStepResult, String> {
    if prefix1.trim().is_empty() || prefix2.trim().is_empty() {
        return Err("Enter prefixes for both species.".to_string());
    }
    if prefix1.trim() == prefix2.trim() {
        return Err("Species prefixes must be different.".to_string());
    }
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;
    if !out_dir.is_dir() {
        return Err(format!(
            "Output directory is not a directory: {}",
            out_dir.display()
        ));
    }
    let species1 = extract_species(
        query_genome,
        query_gff,
        prefix1.trim(),
        out_dir,
        "Species 1",
        log,
    )?;
    let species2 = extract_species(
        subject_genome,
        subject_gff,
        prefix2.trim(),
        out_dir,
        "Species 2",
        log,
    )?;
    let combined_gff_path = out_dir.join("combined.gff");
    let combined_pep_path = out_dir.join("combined.pep.fa");
    let combined_blast_path = out_dir.join("combined.blast");
    let mut gff_lines = species1.gff_lines;
    gff_lines.extend(species2.gff_lines);
    fs::write(&combined_gff_path, format!("{}\n", gff_lines.join("\n")))
        .map_err(|error| error.to_string())?;
    let mut pep_lines = String::new();
    for (identifier, protein) in species1.proteins.iter().chain(species2.proteins.iter()) {
        pep_lines.push_str(&format_fasta_record(identifier, protein));
    }
    fs::write(&combined_pep_path, pep_lines).map_err(|error| error.to_string())?;
    log(&format!(
        "{MCSCANX_LABEL} Running BLASTP with {} thread(s) ...",
        threads.max(1)
    ));
    let blast_hits = run_blastp(
        &combined_pep_path,
        &combined_blast_path,
        evalue,
        threads,
        max_hits,
    )?;
    log(&format!("{MCSCANX_LABEL} BLASTP: {blast_hits} hit(s)"));
    let run = run_engine(
        &combined_gff_path,
        &combined_blast_path,
        out_dir,
        "combined",
        engine,
        log,
    )?;
    log(&format!(
        "{MCSCANX_LABEL} Species 1 outputs: {}, {}, {}, {}",
        species1.genome_out.display(),
        species1.cds_out.display(),
        species1.pep_out.display(),
        species1.gff_out.display()
    ));
    log(&format!(
        "{MCSCANX_LABEL} Species 2 outputs: {}, {}, {}, {}",
        species2.genome_out.display(),
        species2.cds_out.display(),
        species2.pep_out.display(),
        species2.gff_out.display()
    ));
    Ok(OneStepResult {
        engine: run.engine,
        output_dir: run.output_dir,
        collinearity: run.collinearity,
        species1_genes: species1.genes,
        species2_genes: species2.genes,
        blast_hits,
        prefix1: prefix1.trim().to_string(),
        prefix2: prefix2.trim().to_string(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;
    use std::sync::Mutex;

    static ENV_LOCK: Mutex<()> = Mutex::new(());

    struct EnvGuard {
        key: &'static str,
        previous: Option<OsString>,
    }

    impl EnvGuard {
        fn set(key: &'static str, value: &Path) -> Self {
            let previous = std::env::var_os(key);
            unsafe {
                std::env::set_var(key, value);
            }
            Self { key, previous }
        }
    }

    impl Drop for EnvGuard {
        fn drop(&mut self) {
            unsafe {
                match &self.previous {
                    Some(value) => std::env::set_var(self.key, value),
                    None => std::env::remove_var(self.key),
                }
            }
        }
    }

    fn temp_dir(name: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-mcscanx-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn write_script(path: &Path, content: &str) {
        fs::write(path, content).unwrap();
        let mut permissions = fs::metadata(path).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(path, permissions).unwrap();
    }

    fn gene_sequences() -> Vec<String> {
        const CODONS: [&str; 16] = [
            "GCT", "CGT", "GAA", "TTC", "CAA", "ATG", "GTT", "TAT", "AAT", "GAT", "TGT", "GGT",
            "CAT", "ATT", "CTT", "AAA",
        ];
        (1..=6u64)
            .map(|seed| {
                let mut state = seed.wrapping_mul(6364136223846793005);
                let mut dna = String::new();
                for _ in 0..30 {
                    state = state
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    let index = ((state >> 33) as usize) % CODONS.len();
                    dna.push_str(CODONS[index]);
                }
                dna
            })
            .collect()
    }

    fn make_species(work: &Path, name: &str, sequences: &[String]) -> (PathBuf, PathBuf) {
        let genome_path = work.join(format!("{name}.fa"));
        let gff_path = work.join(format!("{name}.gff3"));
        let mut genome_text = String::new();
        let mut gff_text = String::from("##gff-version 3\n");
        for (chromosome_index, chromosome) in ["chr1", "chr2"].iter().enumerate() {
            let mut sequence = String::new();
            let mut position = 1i64;
            let genes = if chromosome_index == 0 { 0..3 } else { 3..6 };
            for (offset, gene_index) in genes.enumerate() {
                if offset > 0 {
                    sequence.push_str("NNNNNNNNNN");
                    position += 10;
                }
                let start = position;
                let end = start + sequences[gene_index].len() as i64 - 1;
                sequence.push_str(&sequences[gene_index]);
                position = end + 1;
                gff_text.push_str(&format!(
                    "{chromosome}\t.\tCDS\t{start}\t{end}\t.\t+\t0\tParent=G{}\n",
                    gene_index + 1
                ));
            }
            genome_text.push_str(&format!(">{chromosome}\n{sequence}\n"));
        }
        fs::write(&genome_path, genome_text).unwrap();
        fs::write(&gff_path, gff_text).unwrap();
        (genome_path, gff_path)
    }

    #[test]
    fn runs_external_and_java_quick_engines() {
        let _lock = ENV_LOCK
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let work = temp_dir("quick");
        let gff = work.join("merged.gff");
        fs::write(&gff, "chr1\tg1\t1\t100\n").unwrap();
        let blast = work.join("merged.blast");
        fs::write(
            &blast,
            "g1\tg2\t99\t100\t0\t0\t1\t100\t1\t100\t1e-30\t200\n",
        )
        .unwrap();
        let external_script = work.join("MCScanX");
        write_script(
            &external_script,
            "#!/bin/sh\nprintf '0-0\\tg1\\tg2\\n' > \"$1.collinearity\"\nmkdir -p \"$1.html\"\nprintf 'ok' > \"$1.html/index.html\"\n",
        );
        let _external = EnvGuard::set("GNTOOLS_MCSCANX", &external_script);
        let out_dir = work.join("external-out");
        let mut logs = Vec::new();
        let run = quick_run_mcscanx(&blast, &gff, &out_dir, Engine::External, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(run.engine, "external MCScanX");
        assert!(out_dir.join("merged.collinearity").is_file());
        assert!(out_dir.join("merged.html/index.html").is_file());
        assert!(
            logs.iter()
                .any(|line| line.contains("Running external MCScanX"))
        );
        drop(_external);

        let java_script = work.join("fake-java");
        write_script(
            &java_script,
            "#!/bin/sh\nout=''\nprev=''\nfor arg in \"$@\"; do\n  if [ \"$prev\" = '--output' ]; then out=\"$arg\"; fi\n  prev=\"$arg\"\ndone\n[ -n \"$out\" ] || exit 1\nprintf '0-0\\tg1\\tg2\\n' > \"$out\"\n",
        );
        let jar = work.join("TBtools_JRE1.6.jar");
        fs::write(&jar, "dummy").unwrap();
        let _java = EnvGuard::set("GNTOOLS_JAVA", &java_script);
        let _jar = EnvGuard::set("GNTOOLS_MCSCANX_JAR", &jar);
        let java_out = work.join("java-out");
        let run = quick_run_mcscanx(&blast, &gff, &java_out, Engine::Java, &mut |_| {}).unwrap();
        assert_eq!(run.engine, "Java MCScanX");
        assert!(java_out.join("merged.collinearity").is_file());
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn one_step_extracts_species_runs_blastp_and_calls_engine() {
        let _lock = ENV_LOCK
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let work = temp_dir("one-step");
        let sequences = gene_sequences();
        let (genome1, gff1) = make_species(&work, "species1", &sequences);
        let (genome2, gff2) = make_species(&work, "species2", &sequences);
        let external_script = work.join("MCScanX");
        write_script(
            &external_script,
            "#!/bin/sh\nprintf '0-0\\tSpA_G1\\tSpB_G1\\n' > \"$1.collinearity\"\n",
        );
        let _external = EnvGuard::set("GNTOOLS_MCSCANX", &external_script);
        let out_dir = work.join("result");
        let mut logs = Vec::new();
        let result = one_step_mcscanx(
            &genome1,
            &gff1,
            "SpA_",
            &genome2,
            &gff2,
            "SpB_",
            &out_dir,
            1e-5,
            1,
            5,
            Engine::External,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result.engine, "external MCScanX");
        assert_eq!(result.species1_genes, 6);
        assert_eq!(result.species2_genes, 6);
        assert!(result.blast_hits >= 6, "{:?}", result.blast_hits);
        assert!(out_dir.join("combined.collinearity").is_file());
        assert!(out_dir.join("combined.gff").is_file());
        assert!(out_dir.join("combined.blast").is_file());
        assert!(out_dir.join("SpA_.genome.fa").is_file());
        assert!(out_dir.join("SpB_.pep.fa").is_file());
        assert!(
            logs.iter()
                .any(|line| line.contains("[MCScanX] Species 1: 6 gene(s)")),
            "{logs:?}"
        );
        assert!(
            logs.iter().any(|line| line.contains("[MCScanX] BLASTP:")),
            "{logs:?}"
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_missing_inputs_and_tool_discovery_errors() {
        let _lock = ENV_LOCK
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        let work = temp_dir("errors");
        let missing = work.join("missing.gff");
        let blast = work.join("blasts.blast");
        fs::write(&blast, "x").unwrap();
        let mut log = |_message: &str| {};
        assert_eq!(
            quick_run_mcscanx(&blast, &missing, &work.join("out"), Engine::Java, &mut log)
                .unwrap_err(),
            format!("GFF file not found: {}", missing.display())
        );
        let previous = std::env::var_os("GNTOOLS_MCSCANX");
        unsafe {
            std::env::set_var("GNTOOLS_MCSCANX", work.join("missing-tool"));
        }
        let gff = work.join("genes.gff");
        fs::write(&gff, "chr1\tg1\t1\t100\n").unwrap();
        assert!(
            quick_run_mcscanx(&blast, &gff, &work.join("out"), Engine::External, &mut log)
                .unwrap_err()
                .starts_with("GNTOOLS_MCSCANX does not point to a file:")
        );
        unsafe {
            match previous {
                Some(value) => std::env::set_var("GNTOOLS_MCSCANX", value),
                None => std::env::remove_var("GNTOOLS_MCSCANX"),
            }
        }
        let _ = fs::remove_dir_all(work);
    }
}

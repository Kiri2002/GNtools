use std::collections::VecDeque;
use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::Stdio;
use std::sync::mpsc;
use std::thread;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::external_tools;
use super::file_chooser::{ChooserMode, bind_entry_chooser};
use super::python_stem::python_stem;

const PREFIX: &str = "[KaKs]";
const TOOL_LABEL: &str = "kaks";
const PREVIEW_LINES: usize = 500;
const PREVIEW_CHARS: usize = 100_000;

const METHODS: [(&str, &str); 12] = [
    ("NG", "NG - Nei & Gojobori (1986)"),
    ("NONE", "NONE - uncorrected NG"),
    ("LWL", "LWL - Li, Wu & Luo (1985)"),
    ("LPB", "LPB - Li (1993) / Pamilo & Bianchi (1993)"),
    ("MLWL", "MLWL - Tzeng, Pan & Li (2004)"),
    ("MLPB", "MLPB - Tzeng, Pan & Li (2004)"),
    ("GY", "GY - Goldman & Yang (1994)"),
    ("YN", "YN - Yang & Nielsen (2000)"),
    ("MYN", "MYN - Zhang, Li & Yu (2006)"),
    ("MS", "MS - model selection (14 models)"),
    ("MA", "MA - model averaging (14 models)"),
    ("ALL", "ALL - all methods except NONE"),
];

const CODES: [(u8, &str); 25] = [
    (1, "1 - Standard Code"),
    (2, "2 - Vertebrate Mitochondrial"),
    (3, "3 - Yeast Mitochondrial"),
    (4, "4 - Mold/Protozoan Mitochondrial"),
    (5, "5 - Invertebrate Mitochondrial"),
    (6, "6 - Ciliate/Dasycladacean/Hexamita Nuclear"),
    (9, "9 - Echinoderm/Flatworm Mitochondrial"),
    (10, "10 - Euplotid Nuclear"),
    (11, "11 - Bacterial/Archaeal/Plant Plastid"),
    (12, "12 - Alternative Yeast Nuclear"),
    (13, "13 - Ascidian Mitochondrial"),
    (14, "14 - Alternative Flatworm Mitochondrial"),
    (16, "16 - Chlorophycean Mitochondrial"),
    (21, "21 - Trematode Mitochondrial"),
    (22, "22 - Scenedesmus obliquus Mitochondrial"),
    (23, "23 - Thraustochytrium Mitochondrial"),
    (24, "24 - Rhabdopleuridae Mitochondrial"),
    (25, "25 - Candidate Division SR1/Gracilibacteria"),
    (26, "26 - Pachysolen tannophilus Nuclear"),
    (27, "27 - Karyorelict Nuclear"),
    (28, "28 - Condylostoma Nuclear"),
    (29, "29 - Mesodinium Nuclear"),
    (30, "30 - Peritrich Nuclear"),
    (31, "31 - Blastocrithidia Nuclear"),
    (33, "33 - Cephalodiscidae Mitochondrial UAA-Tyr"),
];

#[derive(Debug, Clone)]
pub(crate) struct KaksStats {
    pub(crate) input_path: String,
    pub(crate) out_path: String,
    pub(crate) details_path: Option<String>,
    pub(crate) method: String,
    pub(crate) code_label: String,
    pub(crate) rows: usize,
    pub(crate) columns: usize,
    pub(crate) preview: String,
}

fn supports_details(method: &str) -> bool {
    matches!(method, "MS" | "MA" | "ALL")
}

fn default_stem(input: &Path) -> String {
    let stem = python_stem(input);
    if stem.is_empty() {
        "input".to_string()
    } else {
        stem
    }
}

pub(crate) fn resolve_output_path(input: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            input
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .map(Path::to_path_buf)
                .unwrap_or_else(|| PathBuf::from("."))
        } else {
            PathBuf::from(output)
        };
        directory.join(format!("{}.kaks", default_stem(input)))
    } else {
        PathBuf::from(output)
    }
}

pub(crate) fn resolve_details_path(input: &Path, details: &str) -> Option<PathBuf> {
    let details = details.trim();
    if details.is_empty() {
        return None;
    }
    if Path::new(details).is_dir() {
        Some(Path::new(details).join(format!("{}.kaks.details", default_stem(input))))
    } else {
        Some(PathBuf::from(details))
    }
}

fn real_path(path: &Path) -> PathBuf {
    if let Ok(canonical) = fs::canonicalize(path) {
        return canonical;
    }
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path)
    };
    if let Some(parent) = absolute.parent() {
        if let Ok(canonical_parent) = fs::canonicalize(parent) {
            if let Some(name) = absolute.file_name() {
                return canonical_parent.join(name);
            }
        }
    }
    absolute
}

fn ensure_parent(path: &Path) -> Result<(), String> {
    if let Some(parent) = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
    {
        fs::create_dir_all(parent).map_err(|error| {
            format!(
                "Could not create output directory {}: {error}",
                parent.display()
            )
        })?;
    }
    Ok(())
}

/// Find the `kaks` executable: explicit override, bundled Windows executable,
/// then PATH.
pub(crate) fn kaks_program() -> PathBuf {
    external_tools::configured_path(&["GNTOOLS_KAKS"])
        .or_else(|| external_tools::bundled_on_windows("kaks"))
        .or_else(|| external_tools::find_in_path("kaks"))
        .unwrap_or_else(|| PathBuf::from("kaks"))
}

fn run_tool(program: &Path, args: &[OsString], log: &mut dyn FnMut(&str)) -> Result<(), String> {
    let mut rendered = vec![program.to_string_lossy().into_owned()];
    rendered.extend(args.iter().map(|arg| arg.to_string_lossy().into_owned()));
    log(&format!("[{TOOL_LABEL}] {}", rendered.join(" ")));

    let mut command = external_tools::command(program);
    command
        .args(args)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = command.spawn().map_err(|error| {
        format!(
            "Could not start {TOOL_LABEL} ({}): {error}. Install the Kiri2002/kaks v0.1.1 release or set GNTOOLS_KAKS.",
            program.display()
        )
    })?;

    let (sender, receiver) = mpsc::channel::<String>();
    let mut readers = Vec::new();
    if let Some(stdout) = child.stdout.take() {
        let sender = sender.clone();
        readers.push(thread::spawn(move || {
            for line in BufReader::new(stdout).lines() {
                let Ok(line) = line else {
                    break;
                };
                if sender.send(line).is_err() {
                    break;
                }
            }
        }));
    }
    if let Some(stderr) = child.stderr.take() {
        let sender = sender.clone();
        readers.push(thread::spawn(move || {
            for line in BufReader::new(stderr).lines() {
                let Ok(line) = line else {
                    break;
                };
                if sender.send(line).is_err() {
                    break;
                }
            }
        }));
    }
    drop(sender);

    let mut tail = VecDeque::new();
    while let Ok(line) = receiver.recv() {
        let line = line.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        log(&format!("[{TOOL_LABEL}] {line}"));
        if tail.len() >= 80 {
            tail.pop_front();
        }
        tail.push_back(line.to_string());
    }

    let status = child
        .wait()
        .map_err(|error| format!("Could not wait for {TOOL_LABEL}: {error}"))?;
    for reader in readers {
        let _ = reader.join();
    }
    if !status.success() {
        let details = tail.into_iter().collect::<Vec<_>>().join("\n");
        return Err(format!(
            "{TOOL_LABEL} failed with {status}. Last output:\n{details}"
        ));
    }
    Ok(())
}

fn read_output_summary(
    path: &Path,
    max_lines: usize,
    max_chars: usize,
) -> Result<(usize, usize, String), String> {
    let file = File::open(path)
        .map_err(|error| format!("Could not read result table {}: {error}", path.display()))?;
    let mut header_seen = false;
    let mut rows = 0usize;
    let mut columns = 0usize;
    let mut preview = String::new();
    let mut preview_lines = 0usize;
    let mut preview_chars = 0usize;
    let mut truncated = false;

    for line in BufReader::new(file).lines() {
        let line = line
            .map_err(|error| format!("Could not read result table {}: {error}", path.display()))?;
        let line = line.trim_end_matches('\r');

        if !header_seen {
            if line.is_empty() {
                continue;
            }
            header_seen = true;
            columns = line.split('\t').count();
        } else if !line.is_empty() {
            rows += 1;
        }

        if preview_lines < max_lines && preview_chars < max_chars {
            let remaining = max_chars - preview_chars;
            let remaining_chars = line.chars().count();
            let take = remaining_chars.min(remaining);
            let snippet: String = line.chars().take(take).collect();
            preview.push_str(&snippet);
            preview.push('\n');
            preview_chars += snippet.chars().count() + 1;
            preview_lines += 1;
            if take < remaining_chars {
                truncated = true;
            }
        } else {
            truncated = true;
        }
    }

    if truncated {
        if !preview.ends_with('\n') {
            preview.push('\n');
        }
        preview.push_str("... [preview truncated]\n");
    }
    Ok((rows, columns, preview))
}

pub(crate) fn run_kaks(
    program: &Path,
    input: &Path,
    output: &Path,
    details: Option<&Path>,
    method: &str,
    genetic_code: u8,
    log: &mut dyn FnMut(&str),
) -> Result<KaksStats, String> {
    if !METHODS.iter().any(|(id, _)| *id == method) {
        return Err(format!("Unsupported kaks method '{method}'."));
    }
    if !CODES.iter().any(|(code, _)| *code == genetic_code) {
        return Err(format!("Unsupported NCBI genetic code {genetic_code}."));
    }
    if details.is_some() && !supports_details(method) {
        return Err("The details file is only written by the MS, MA and ALL methods.".to_string());
    }
    if !input.is_file() {
        return Err(format!("Input AXT file not found: {}", input.display()));
    }
    if real_path(output) == real_path(input) {
        return Err("Output table must not overwrite the input AXT file.".to_string());
    }
    if let Some(details) = details {
        if real_path(details) == real_path(input) {
            return Err("Details file must not overwrite the input AXT file.".to_string());
        }
        if real_path(details) == real_path(output) {
            return Err("The result table and details file must be different files.".to_string());
        }
    }

    ensure_parent(output)?;
    if let Some(details) = details {
        ensure_parent(details)?;
    }

    let mut args = vec![
        OsString::from("-i"),
        input.as_os_str().to_os_string(),
        OsString::from("-o"),
        output.as_os_str().to_os_string(),
        OsString::from("-m"),
        OsString::from(method),
        OsString::from("-c"),
        OsString::from(genetic_code.to_string()),
    ];
    if let Some(details) = details {
        args.push(OsString::from("-d"));
        args.push(details.as_os_str().to_os_string());
    }
    run_tool(program, &args, log)?;

    if !output.is_file() || fs::metadata(output).map(|data| data.len()).unwrap_or(0) == 0 {
        return Err(format!(
            "{TOOL_LABEL} did not produce a non-empty result table: {}",
            output.display()
        ));
    }
    if let Some(details) = details {
        if !details.is_file() || fs::metadata(details).map(|data| data.len()).unwrap_or(0) == 0 {
            return Err(format!(
                "{TOOL_LABEL} did not produce the details file: {}",
                details.display()
            ));
        }
    }

    let (rows, columns, preview) = read_output_summary(output, PREVIEW_LINES, PREVIEW_CHARS)?;
    if rows == 0 {
        return Err(format!(
            "{TOOL_LABEL} produced no result rows in {}",
            output.display()
        ));
    }
    let code_label = CODES
        .iter()
        .find(|(code, _)| *code == genetic_code)
        .map(|(_, label)| (*label).to_string())
        .unwrap_or_else(|| genetic_code.to_string());

    Ok(KaksStats {
        input_path: input.to_string_lossy().into_owned(),
        out_path: output.to_string_lossy().into_owned(),
        details_path: details.map(|path| path.to_string_lossy().into_owned()),
        method: method.to_string(),
        code_label,
        rows,
        columns,
        preview,
    })
}

#[cfg(all(test, unix))]
pub(crate) fn install_test_tool(work: &Path) -> Result<PathBuf, String> {
    use std::os::unix::fs::PermissionsExt;

    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("kaks")
        .join("stubs")
        .join("kaks");
    let destination = work.join("stub-tools");
    fs::create_dir_all(&destination).map_err(|error| error.to_string())?;
    let target = destination.join("kaks");
    fs::copy(&source, &target).map_err(|error| error.to_string())?;
    let mut permissions = fs::metadata(&target)
        .map_err(|error| error.to_string())?
        .permissions();
    permissions.set_mode(0o755);
    fs::set_permissions(&target, permissions).map_err(|error| error.to_string())?;
    Ok(target)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Simple Ka/Ks Calculator page is missing widget #{name}"))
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

fn add_drop_target(entry: &gtk::Entry) {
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

fn set_dropdown(dropdown: &gtk::DropDown, labels: &[&str]) {
    let model = gtk::StringList::new(labels);
    dropdown.set_model(Some(&model));
    dropdown.set_selected(0);
}

fn selected_method(dropdown: &gtk::DropDown) -> &'static str {
    let index = dropdown.selected() as usize;
    METHODS
        .get(index)
        .map(|(method, _)| *method)
        .unwrap_or(METHODS[0].0)
}

fn selected_code(dropdown: &gtk::DropDown) -> u8 {
    let index = dropdown.selected() as usize;
    CODES
        .get(index)
        .map(|(code, _)| *code)
        .unwrap_or(CODES[0].0)
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let method_dropdown = widget::<gtk::DropDown>(builder, "method_dropdown")?;
    let code_dropdown = widget::<gtk::DropDown>(builder, "code_dropdown")?;
    let details_entry = widget::<gtk::Entry>(builder, "details_entry")?;
    let details_button = widget::<gtk::Button>(builder, "details_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    let method_labels = METHODS.iter().map(|(_, label)| *label).collect::<Vec<_>>();
    let code_labels = CODES.iter().map(|(_, label)| *label).collect::<Vec<_>>();
    set_dropdown(&method_dropdown, &method_labels);
    set_dropdown(&code_dropdown, &code_labels);

    bind_entry_chooser(
        &input_button,
        &input_entry,
        window,
        ChooserMode::Open,
        "Select AXT File",
    );
    bind_entry_chooser(
        &details_button,
        &details_entry,
        window,
        ChooserMode::Save,
        "Save Model Selection Details",
    );
    bind_entry_chooser(
        &output_button,
        &output_entry,
        window,
        ChooserMode::Save,
        "Save Ka/Ks Results",
    );
    add_drop_target(&input_entry);
    add_drop_target(&details_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input_text = input_entry.text().trim().to_string();
        if input_text.is_empty() || !Path::new(&input_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select an input AXT file."),
            );
            return;
        }

        let input_path = PathBuf::from(&input_text);
        let method = selected_method(&method_dropdown);
        let genetic_code = selected_code(&code_dropdown);
        let details = resolve_details_path(&input_path, &details_entry.text());
        let output_path = resolve_output_path(&input_path, &output_entry.text());
        let program = kaks_program();

        append_log(
            &log_view,
            &format!(
                "{PREFIX} Running {input_text} with {method} (genetic code {genetic_code}) ..."
            ),
        );

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                run_kaks(
                    &program,
                    &input_path,
                    &output_path,
                    details.as_deref(),
                    method,
                    genetic_code,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let details = stats.details_path.as_deref().unwrap_or("(not written)");
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Simple Ka/Ks Calculator\n\
                             Input: {}\n\
                             Output: {}\n\
                             Method: {}\n\
                             Genetic code: {}\n\
                             Details: {}\n\
                             Result rows: {}\n\
                             Result columns: {}\n\
                             \n\
                             Result preview:\n{}",
                            stats.input_path,
                            stats.out_path,
                            stats.method,
                            stats.code_label,
                            details,
                            stats.rows,
                            stats.columns,
                            stats.preview
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Simple Ka/Ks Calculator\n\nError:\n{error}\n"),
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

    fn temp_dir(name: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-kaks-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        ));
        let _ = fs::remove_dir_all(&path);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join("kaks")
            .join(name)
    }

    #[test]
    fn resolves_default_output_and_details_paths() {
        let work = temp_dir("paths");
        let input = work.join("genes.axt");
        fs::write(&input, b"input").unwrap();
        assert_eq!(resolve_output_path(&input, ""), work.join("genes.kaks"));
        assert_eq!(
            resolve_output_path(&input, &work.to_string_lossy()),
            work.join("genes.kaks")
        );
        let explicit = work.join("custom.tsv");
        assert_eq!(
            resolve_output_path(&input, &explicit.to_string_lossy()),
            explicit
        );
        assert_eq!(resolve_details_path(&input, ""), None);
        assert_eq!(
            resolve_details_path(&input, &work.to_string_lossy()),
            Some(work.join("genes.kaks.details"))
        );
        let details = work.join("details.txt");
        assert_eq!(
            resolve_details_path(&input, &details.to_string_lossy()),
            Some(details)
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reads_result_header_rows_and_preview() {
        let work = temp_dir("summary");
        let path = work.join("result.kaks");
        fs::write(&path, "A\tB\tC\n1\t2\t3\n\n4\t5\t6\n").unwrap();
        let (rows, columns, preview) = read_output_summary(&path, 10, 1000).unwrap();
        assert_eq!(rows, 2);
        assert_eq!(columns, 3);
        assert!(preview.contains("A\tB\tC"));
        assert!(preview.contains("4\t5\t6"));
        let (_, _, short) = read_output_summary(&path, 2, 1000).unwrap();
        assert!(short.contains("[preview truncated]"));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validates_methods_codes_details_and_input() {
        let mut log = |_: &str| {};
        let missing = Path::new("no-such-kaks-program");
        let input = fixture("tiny.axt");
        let output = std::env::temp_dir().join(format!("kaks-invalid-{}.kaks", std::process::id()));
        let error = run_kaks(missing, &input, &output, None, "BAD", 1, &mut log).unwrap_err();
        assert!(error.contains("Unsupported kaks method"));
        let error = run_kaks(missing, &input, &output, None, "NG", 7, &mut log).unwrap_err();
        assert!(error.contains("Unsupported NCBI genetic code"));
        let error = run_kaks(
            missing,
            &input,
            &output,
            Some(Path::new("details.txt")),
            "NG",
            1,
            &mut log,
        )
        .unwrap_err();
        assert!(error.contains("only written by the MS, MA and ALL methods"));
        let error = run_kaks(
            missing,
            Path::new("missing-input.axt"),
            &output,
            None,
            "NG",
            1,
            &mut log,
        )
        .unwrap_err();
        assert!(error.contains("Input AXT file not found"));
        let _ = fs::remove_file(output);
    }

    #[test]
    fn refuses_to_overwrite_the_input() {
        let mut log = |_: &str| {};
        let input = fixture("tiny.axt");
        let error = run_kaks(
            Path::new("no-such-kaks-program"),
            &input,
            &input,
            None,
            "NG",
            1,
            &mut log,
        )
        .unwrap_err();
        assert!(error.contains("must not overwrite"));
    }

    #[test]
    #[ignore = "requires the Kiri2002/kaks v0.1.1 release binary on PATH or GNTOOLS_KAKS"]
    fn live_release_binary_calculates_tiny_axt() {
        let work = temp_dir("live");
        let input = fixture("tiny.axt");
        let output = work.join("tiny.kaks");
        let program = kaks_program();
        let stats = run_kaks(&program, &input, &output, None, "NG", 1, &mut |_| {})
            .unwrap_or_else(|error| {
                panic!(
                    "Live kaks test failed: {error}\nSet GNTOOLS_KAKS to the v0.1.1 binary or put kaks on PATH."
                )
            });
        assert_eq!(stats.rows, 2);
        assert_eq!(stats.columns, 22);
        assert!(stats.preview.contains("pair1"));
        assert!(stats.preview.contains("pair2"));
        let _ = fs::remove_dir_all(work);
    }

    #[cfg(unix)]
    mod fake_tool {
        use super::*;

        #[test]
        fn fake_kaks_receives_arguments_and_writes_details() {
            let work = temp_dir("fake");
            let program = install_test_tool(&work).unwrap();
            let input = fixture("tiny.axt");
            let output = work.join("results.kaks");
            let details = work.join("results.details");
            let mut lines = Vec::new();
            let stats = run_kaks(
                &program,
                &input,
                &output,
                Some(&details),
                "MS",
                11,
                &mut |line| lines.push(line.to_string()),
            )
            .unwrap();
            assert_eq!(stats.rows, 1);
            assert_eq!(stats.columns, 5);
            assert_eq!(stats.method, "MS");
            assert!(stats.code_label.starts_with("11 - "));
            assert!(stats.preview.contains("pair1\tMS\t0.1\t0.2\t0.5"));
            assert!(output.is_file());
            assert!(details.is_file());
            assert!(lines.iter().any(|line| line.contains("[kaks]")));

            let calls = fs::read_to_string(program.parent().unwrap().join("calls.log")).unwrap();
            assert!(calls.contains(&format!("-i {}", input.display())));
            assert!(calls.contains(&format!("-o {}", output.display())));
            assert!(calls.contains("-m MS"));
            assert!(calls.contains("-c 11"));
            assert!(calls.contains(&format!("-d {}", details.display())));
            let _ = fs::remove_dir_all(work);
        }

        #[test]
        fn fake_kaks_without_details_uses_the_default_method() {
            let work = temp_dir("fake-ng");
            let program = install_test_tool(&work).unwrap();
            let input = fixture("tiny.axt");
            let output = work.join("results.kaks");
            let stats = run_kaks(&program, &input, &output, None, "NG", 1, &mut |_| {}).unwrap();
            assert_eq!(stats.rows, 1);
            assert!(stats.details_path.is_none());
            let calls = fs::read_to_string(program.parent().unwrap().join("calls.log")).unwrap();
            assert!(calls.contains("-m NG"));
            assert!(calls.contains("-c 1"));
            assert!(!calls.contains(" -d "));
            let _ = fs::remove_dir_all(work);
        }
    }
}

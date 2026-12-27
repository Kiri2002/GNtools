use std::collections::VecDeque;
use std::ffi::OsString;
use std::fs;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::mpsc;
use std::thread;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;

const PREFIX: &str = "[MLTree]";
const PREVIEW_LIMIT: usize = 100_000;

#[derive(Debug, Clone)]
pub(crate) struct MlTreeOptions {
    pub model: String,
    pub bootstrap: usize,
    pub ultrafast: bool,
    pub threads: usize,
    pub free_rate: bool,
    pub asc: bool,
}

#[derive(Debug, Clone)]
pub(crate) struct MlTreeStats {
    pub model: String,
    pub bootstrap: usize,
    pub ultrafast: bool,
    pub threads: usize,
    pub alignment_path: String,
    pub trimmed_path: String,
    pub tree_path: String,
    pub tree_text: String,
}

fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut value = path.as_os_str().to_os_string();
    value.push(suffix);
    PathBuf::from(value)
}

fn resolve_output_prefix(input: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    if output.is_empty() {
        let directory = input
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let stem = input
            .file_stem()
            .and_then(|value| value.to_str())
            .filter(|value| !value.is_empty())
            .unwrap_or("input");
        return directory.join(format!("{stem}.MLTree"));
    }
    let path = Path::new(output);
    if path.is_dir() {
        path.join("TBtools")
    } else {
        path.to_path_buf()
    }
}

fn ensure_parent(path: &Path) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|error| format!("Could not create {}: {error}", parent.display()))?;
        }
    }
    Ok(())
}

fn tool_program(tool_dir: Option<&Path>, name: &str) -> PathBuf {
    match tool_dir {
        Some(directory) => directory.join(name),
        None => PathBuf::from(name),
    }
}

fn muscle_major_version(program: &Path) -> u32 {
    let Ok(output) = Command::new(program)
        .arg("-version")
        .stdin(Stdio::null())
        .output()
    else {
        return 3;
    };
    let mut text = String::from_utf8_lossy(&output.stdout).into_owned();
    text.push_str(&String::from_utf8_lossy(&output.stderr));
    let lower = text.to_ascii_lowercase();
    if let Some(position) = lower.find("muscle ") {
        let rest = &lower[position + 7..];
        let digits: String = rest
            .chars()
            .take_while(|character| character.is_ascii_digit())
            .collect();
        if let Ok(major) = digits.parse::<u32>() {
            return major;
        }
    }
    3
}

fn final_model(options: &MlTreeOptions) -> String {
    let base = options.model.trim();
    let mut model = if base.is_empty() || base.eq_ignore_ascii_case("auto") {
        "MFP".to_string()
    } else {
        base.to_string()
    };
    if options.free_rate {
        model.push_str("+R");
    }
    if options.asc {
        model.push_str("+ASC");
    }
    model
}

fn threads_label(threads: usize) -> String {
    if threads == 0 {
        "AUTO".to_string()
    } else {
        threads.to_string()
    }
}

fn bootstrap_label(bootstrap: usize, ultrafast: bool) -> String {
    if bootstrap == 0 {
        "off".to_string()
    } else if ultrafast {
        format!("{bootstrap} (UltraFast)")
    } else {
        format!("{bootstrap} (Standard)")
    }
}

fn check_output(path: &Path, label: &str) -> Result<(), String> {
    let metadata = fs::metadata(path)
        .map_err(|error| format!("{label} did not produce {}: {error}", path.display()))?;
    if !metadata.is_file() || metadata.len() == 0 {
        return Err(format!(
            "{label} did not produce a non-empty output file: {}",
            path.display()
        ));
    }
    Ok(())
}

fn run_tool(
    program: &Path,
    args: &[OsString],
    label: &str,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    let mut rendered = vec![program.to_string_lossy().into_owned()];
    rendered.extend(args.iter().map(|arg| arg.to_string_lossy().into_owned()));
    log(&format!("[{label}] {}", rendered.join(" ")));

    let mut command = Command::new(program);
    command
        .args(args)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = command.spawn().map_err(|error| {
        format!(
            "Could not start {label} ({}): {error}. Install it or put it on PATH.",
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

    let mut tail: VecDeque<String> = VecDeque::new();
    while let Ok(line) = receiver.recv() {
        let clean = line.trim_end_matches('\r').to_string();
        if clean.is_empty() {
            continue;
        }
        log(&format!("[{label}] {clean}"));
        if tail.len() >= 80 {
            tail.pop_front();
        }
        tail.push_back(clean);
    }
    let status = child
        .wait()
        .map_err(|error| format!("Failed to wait for {label}: {error}"))?;
    for reader in readers {
        let _ = reader.join();
    }
    if !status.success() {
        let details = tail.into_iter().collect::<Vec<_>>().join("\n");
        return Err(format!("{label} failed with {status}:\n{details}"));
    }
    Ok(())
}

fn read_tree_text(path: &Path) -> Result<String, String> {
    let bytes =
        fs::read(path).map_err(|error| format!("Could not read {}: {error}", path.display()))?;
    let text = String::from_utf8_lossy(&bytes).into_owned();
    if text.chars().count() <= PREVIEW_LIMIT {
        return Ok(text);
    }
    let preview: String = text.chars().take(PREVIEW_LIMIT).collect();
    Ok(format!(
        "{preview}\n... [truncated at {PREVIEW_LIMIT} characters]"
    ))
}

pub(crate) fn build_ml_tree(
    input: &Path,
    output_prefix: &Path,
    options: &MlTreeOptions,
    tool_dir: Option<&Path>,
    log: &mut dyn FnMut(&str),
) -> Result<MlTreeStats, String> {
    if !input.is_file() {
        return Err(format!("Input FASTA file not found: {}", input.display()));
    }
    ensure_parent(output_prefix)?;
    let alignment = append_suffix(output_prefix, ".aln");
    let trimmed = append_suffix(output_prefix, ".trimAl.fa");
    let iqtree_prefix = append_suffix(output_prefix, ".IQtree");
    let tree = append_suffix(&iqtree_prefix, ".treefile");
    let model = final_model(options);
    let threads = threads_label(options.threads);

    log(&format!("{PREFIX} Input: {}", input.display()));
    log(&format!(
        "{PREFIX} Output prefix: {}",
        output_prefix.display()
    ));
    log(&format!("{PREFIX} Model: {model}"));
    log(&format!(
        "{PREFIX} Bootstrap: {}",
        bootstrap_label(options.bootstrap, options.ultrafast)
    ));
    log(&format!("{PREFIX} Threads: {threads}"));

    let muscle = tool_program(tool_dir, "muscle");
    let muscle_major = muscle_major_version(&muscle);
    let muscle_args = if muscle_major >= 5 {
        log(&format!(
            "{PREFIX} Detected MUSCLE {muscle_major}; using the v5 -align command."
        ));
        vec![
            OsString::from("-align"),
            input.as_os_str().to_os_string(),
            OsString::from("-output"),
            alignment.as_os_str().to_os_string(),
        ]
    } else {
        vec![
            OsString::from("-in"),
            input.as_os_str().to_os_string(),
            OsString::from("-out"),
            alignment.as_os_str().to_os_string(),
            OsString::from("-maxiters"),
            OsString::from("100"),
        ]
    };
    log(&format!("{PREFIX} Running MUSCLE alignment ..."));
    run_tool(&muscle, &muscle_args, "MUSCLE", log)?;
    check_output(&alignment, "MUSCLE")?;
    log(&format!("{PREFIX} Wrote {}", alignment.display()));

    let trimal = tool_program(tool_dir, "trimal");
    let trimal_args = vec![
        OsString::from("-in"),
        alignment.as_os_str().to_os_string(),
        OsString::from("-out"),
        trimmed.as_os_str().to_os_string(),
        OsString::from("-fasta"),
        OsString::from("-automated1"),
        OsString::from("-keepheader"),
    ];
    log(&format!("{PREFIX} Running trimAL ..."));
    run_tool(&trimal, &trimal_args, "trimAL", log)?;
    check_output(&trimmed, "trimAL")?;
    log(&format!("{PREFIX} Wrote {}", trimmed.display()));

    let _ = fs::remove_file(&tree);
    let iqtree = tool_program(tool_dir, "iqtree");
    let mut iqtree_args = vec![
        OsString::from("-s"),
        trimmed.as_os_str().to_os_string(),
        OsString::from("-pre"),
        iqtree_prefix.as_os_str().to_os_string(),
    ];
    if options.bootstrap > 0 {
        if options.ultrafast {
            iqtree_args.push(OsString::from("-bb"));
            iqtree_args.push(OsString::from(options.bootstrap.to_string()));
            iqtree_args.push(OsString::from("-bnni"));
        } else {
            iqtree_args.push(OsString::from("-b"));
            iqtree_args.push(OsString::from(options.bootstrap.to_string()));
        }
    }
    iqtree_args.extend([
        OsString::from("-m"),
        OsString::from(&model),
        OsString::from("-redo"),
        OsString::from("-nt"),
        OsString::from(&threads),
    ]);
    log(&format!("{PREFIX} Running IQ-TREE ..."));
    run_tool(&iqtree, &iqtree_args, "IQ-TREE", log)?;
    check_output(&tree, "IQ-TREE")?;
    let tree_text = read_tree_text(&tree)?;
    log(&format!("{PREFIX} Wrote {}", tree.display()));

    Ok(MlTreeStats {
        model,
        bootstrap: options.bootstrap,
        ultrafast: options.ultrafast,
        threads: options.threads,
        alignment_path: alignment.to_string_lossy().into_owned(),
        trimmed_path: trimmed.to_string_lossy().into_owned(),
        tree_path: tree.to_string_lossy().into_owned(),
        tree_text,
    })
}

fn result_text(stats: &MlTreeStats) -> String {
    format!(
        "# One Step Build a ML Tree\nModel: {}\nBootstrap: {}\nThreads: {}\nAlignment: {}\nTrimmed: {}\nTree: {}\n\n{}\n",
        stats.model,
        bootstrap_label(stats.bootstrap, stats.ultrafast),
        threads_label(stats.threads),
        stats.alignment_path,
        stats.trimmed_path,
        stats.tree_path,
        stats.tree_text.trim()
    )
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("One Step Build a ML Tree page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let tool_dir = std::env::var_os("GNTOOLS_ML_TREE_TOOL_DIR")
        .filter(|value| !value.is_empty())
        .map(PathBuf::from);
    setup_with_tools(builder, window, tool_dir)
}

pub(crate) fn setup_with_tools(
    builder: &gtk::Builder,
    window: &gtk::Window,
    tool_dir: Option<PathBuf>,
) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let model_entry = widget::<gtk::Entry>(builder, "model_entry")?;
    let bootstrap_spin = widget::<gtk::SpinButton>(builder, "bootstrap_spin")?;
    let threads_spin = widget::<gtk::SpinButton>(builder, "threads_spin")?;
    let bootstrap_combo = widget::<gtk::DropDown>(builder, "bootstrap_combo")?;
    let free_rate_check = widget::<gtk::CheckButton>(builder, "free_rate_check")?;
    let asc_check = widget::<gtk::CheckButton>(builder, "asc_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_button,
        &input_entry,
        window,
        false,
        "Select Input FASTA",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Choose ML Tree Output Prefix",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input_text = input_entry.text().trim().to_string();
        if input_text.is_empty() || !Path::new(&input_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select an input FASTA file."),
            );
            return;
        }
        let input = PathBuf::from(&input_text);
        let output_prefix = resolve_output_prefix(&input, &output_entry.text());
        let options = MlTreeOptions {
            model: model_entry.text().trim().to_string(),
            bootstrap: bootstrap_spin.value().max(0.0).round() as usize,
            ultrafast: bootstrap_combo.selected() == 0,
            threads: threads_spin.value().max(0.0).round() as usize,
            free_rate: free_rate_check.is_active(),
            asc: asc_check.is_active(),
        };
        append_log(
            &log_view,
            &format!("{PREFIX} Building tree for {input_text} ..."),
        );

        let tool_dir = tool_dir.clone();
        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                build_ml_tree(
                    &input,
                    &output_prefix,
                    &options,
                    tool_dir.as_deref(),
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(&result_for_done, &result_text(&stats));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# One Step Build a ML Tree\n\nError:\n{error}\n"),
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

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    save: bool,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        if save {
            dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        } else {
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        }
    });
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

#[cfg(all(test, unix))]
pub(crate) fn install_test_tools(work: &Path) -> Result<PathBuf, String> {
    use std::os::unix::fs::PermissionsExt;

    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("one_step_ml_tree")
        .join("stubs");
    let destination = work.join("stub-tools");
    fs::create_dir_all(&destination).map_err(|error| error.to_string())?;
    for name in ["muscle", "trimal", "iqtree"] {
        let target = destination.join(name);
        fs::copy(source.join(name), &target).map_err(|error| error.to_string())?;
        let mut permissions = fs::metadata(&target)
            .map_err(|error| error.to_string())?
            .permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&target, permissions).map_err(|error| error.to_string())?;
    }
    Ok(destination)
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-mltree-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn write_input(work: &Path) -> PathBuf {
        let input = work.join("input.fa");
        fs::write(
            &input,
            ">A\nACGTACGTACGTACGTACGTACGTACGTAC\n>B\nACGTACGTACGTACGTACGTACGTACGTAT\n>C\nACGTACGTACGTACGTACGTACGTACGTAG\n>D\nACGTACGTACGTACGTACGTACGTACGTAA\n",
        )
        .unwrap();
        input
    }

    fn calls(tool_dir: &Path) -> Vec<String> {
        fs::read_to_string(tool_dir.join("calls.log"))
            .unwrap()
            .lines()
            .map(ToString::to_string)
            .collect()
    }

    #[test]
    fn custom_options_construct_the_expected_pipeline() {
        let work = temp_dir("custom");
        let tool_dir = install_test_tools(&work).unwrap();
        let input = write_input(&work);
        let prefix = work.join("out").join("tree");
        let options = MlTreeOptions {
            model: "GTR+G".to_string(),
            bootstrap: 1000,
            ultrafast: true,
            threads: 4,
            free_rate: true,
            asc: true,
        };
        let mut logs = Vec::new();
        let stats = build_ml_tree(&input, &prefix, &options, Some(&tool_dir), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.model, "GTR+G+R+ASC");
        assert_eq!(stats.bootstrap, 1000);
        assert!(stats.ultrafast);
        assert_eq!(stats.threads, 4);
        let alignment = append_suffix(&prefix, ".aln");
        let trimmed = append_suffix(&prefix, ".trimAl.fa");
        let tree = append_suffix(&append_suffix(&prefix, ".IQtree"), ".treefile");
        assert_eq!(stats.alignment_path, alignment.to_string_lossy());
        assert_eq!(stats.trimmed_path, trimmed.to_string_lossy());
        assert_eq!(stats.tree_path, tree.to_string_lossy());
        assert_eq!(stats.tree_text, "(A:1,B:1);\n");
        assert!(alignment.is_file());
        assert!(trimmed.is_file());
        assert!(tree.is_file());
        assert_eq!(
            calls(&tool_dir),
            vec![
                format!(
                    "muscle -in {} -out {} -maxiters 100",
                    input.display(),
                    alignment.display()
                ),
                format!(
                    "trimal -in {} -out {} -fasta -automated1 -keepheader",
                    alignment.display(),
                    trimmed.display()
                ),
                format!(
                    "iqtree -s {} -pre {} -bb 1000 -bnni -m GTR+G+R+ASC -redo -nt 4",
                    trimmed.display(),
                    append_suffix(&prefix, ".IQtree").display()
                ),
            ]
        );
        assert!(logs.iter().any(|line| line == "[MUSCLE] MUSCLE stub ok"));
        assert!(
            logs.iter()
                .any(|line| line == "[IQ-TREE] IQ-TREE stub model GTR+G+R+ASC")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn auto_model_standard_bootstrap_and_auto_threads() {
        let work = temp_dir("auto");
        let tool_dir = install_test_tools(&work).unwrap();
        let input = write_input(&work);
        let prefix = work.join("auto-tree");
        let options = MlTreeOptions {
            model: "Auto".to_string(),
            bootstrap: 1500,
            ultrafast: false,
            threads: 0,
            free_rate: false,
            asc: false,
        };
        build_ml_tree(&input, &prefix, &options, Some(&tool_dir), &mut |_| {}).unwrap();
        let trimmed = append_suffix(&prefix, ".trimAl.fa");
        let lines = calls(&tool_dir);
        assert_eq!(
            lines[2],
            format!(
                "iqtree -s {} -pre {} -b 1500 -m MFP -redo -nt AUTO",
                trimmed.display(),
                append_suffix(&prefix, ".IQtree").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn zero_bootstrap_skips_bootstrap_flags() {
        let work = temp_dir("zero");
        let tool_dir = install_test_tools(&work).unwrap();
        let input = write_input(&work);
        let prefix = work.join("zero-tree");
        let options = MlTreeOptions {
            model: "JC".to_string(),
            bootstrap: 0,
            ultrafast: true,
            threads: 1,
            free_rate: false,
            asc: false,
        };
        build_ml_tree(&input, &prefix, &options, Some(&tool_dir), &mut |_| {}).unwrap();
        let trimmed = append_suffix(&prefix, ".trimAl.fa");
        let lines = calls(&tool_dir);
        assert_eq!(
            lines[2],
            format!(
                "iqtree -s {} -pre {} -m JC -redo -nt 1",
                trimmed.display(),
                append_suffix(&prefix, ".IQtree").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn muscle_v5_uses_the_align_command() {
        use std::os::unix::fs::PermissionsExt;

        let work = temp_dir("v5");
        let tool_dir = install_test_tools(&work).unwrap();
        let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join("one_step_ml_tree")
            .join("stubs")
            .join("muscle-v5");
        let target = tool_dir.join("muscle");
        fs::copy(source, &target).unwrap();
        let mut permissions = fs::metadata(&target).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&target, permissions).unwrap();
        let input = write_input(&work);
        let prefix = work.join("v5-tree");
        let options = MlTreeOptions {
            model: "Auto".to_string(),
            bootstrap: 1000,
            ultrafast: true,
            threads: 0,
            free_rate: false,
            asc: false,
        };
        let mut logs = Vec::new();
        build_ml_tree(&input, &prefix, &options, Some(&tool_dir), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        let alignment = append_suffix(&prefix, ".aln");
        let lines = calls(&tool_dir);
        assert_eq!(
            lines[0],
            format!(
                "muscle -align {} -output {}",
                input.display(),
                alignment.display()
            )
        );
        assert!(
            logs.iter()
                .any(|line| line == "[MLTree] Detected MUSCLE 5; using the v5 -align command.")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validation_missing_tools_and_output_prefixes() {
        let work = temp_dir("validate");
        let input = write_input(&work);
        let options = MlTreeOptions {
            model: "Auto".to_string(),
            bootstrap: 1000,
            ultrafast: true,
            threads: 0,
            free_rate: false,
            asc: false,
        };
        let prefix = work.join("tree");
        assert!(
            build_ml_tree(
                &work.join("missing.fa"),
                &prefix,
                &options,
                None,
                &mut |_| {}
            )
            .unwrap_err()
            .starts_with("Input FASTA file not found: ")
        );

        let empty_tools = work.join("empty-tools");
        fs::create_dir_all(&empty_tools).unwrap();
        let error =
            build_ml_tree(&input, &prefix, &options, Some(&empty_tools), &mut |_| {}).unwrap_err();
        assert!(error.starts_with("Could not start MUSCLE ("), "{error}");

        assert_eq!(resolve_output_prefix(&input, ""), work.join("input.MLTree"));
        let directory = work.join("results");
        fs::create_dir_all(&directory).unwrap();
        assert_eq!(
            resolve_output_prefix(&input, &directory.to_string_lossy()),
            directory.join("TBtools")
        );
        assert_eq!(
            resolve_output_prefix(&input, &work.join("chosen.prefix").to_string_lossy()),
            work.join("chosen.prefix")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    #[ignore = "requires muscle, trimal and iqtree on PATH"]
    fn real_tools_build_a_tree() {
        let work = temp_dir("real");
        let input = write_input(&work);
        let prefix = work.join("real-tree");
        let options = MlTreeOptions {
            model: "JC".to_string(),
            bootstrap: 0,
            ultrafast: true,
            threads: 1,
            free_rate: false,
            asc: false,
        };
        let stats = build_ml_tree(&input, &prefix, &options, None, &mut |_| {}).unwrap();
        assert!(Path::new(&stats.tree_path).is_file());
        assert!(stats.tree_text.trim_end().ends_with(';'));
        let _ = fs::remove_dir_all(work);
    }
}

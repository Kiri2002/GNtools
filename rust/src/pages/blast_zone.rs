#![allow(deprecated)]

use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::rc::Rc;
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};
use std::sync::mpsc;
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Duration;

use gtk::prelude::*;
use gtk::{gio, glib};
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, validate};
use mafft_rs::{Mafft, SilentProgress};

use super::blast_defaults::{
    BLASTDB_LOCK, RESULT_PREVIEW_LINES, apply_blast_defaults, evalue_text, head_lines, max_threads,
};
use super::blast_tree::draw_blast_tree;
use super::blast_xml;
use super::blast_zone_core::{
    DbGroups, blast_db_dir, build_blast_database, compact_tree_name, database_fasta_path,
    detect_sequence_type_file, fasta_record_count, group_get, group_remove, group_remove_group,
    group_rename_database, group_rename_group, group_set, load_db_groups, merge_blast_xml,
    save_db_groups, translate_fasta_to_protein, write_unique_reference_fasta, xml_hit_ids,
};
use super::sequence_manipulate::python_abspath;

const FORMAT_ORDER: [&str; 4] = ["tabular", "xml", "json", "fasta"];
const FASTA_SUFFIXES: [&str; 6] = [".fasta", ".fa", ".faa", ".fna", ".ffn", ".frn"];
const MIXED_TREE_TOOLTIP: &str = "Mixed DNA/Protein databases detected. For tree building, DNA subject sequences will be translated to protein (six-frame translation, longest ORF). Fasta extract keeps the original sequences. For reliable trees, use databases of the same type.";

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone)]
struct BlastInfo {
    xmls: Vec<String>,
    db_names: Vec<String>,
    db_types: HashMap<String, String>,
    primary: String,
    outputs: Vec<(String, String)>,
    queries: usize,
    hits: usize,
}

enum ZoneEvent {
    Log(String),
    ResultSet(String),
    ResultAppend(String),
    TreeProgress {
        fraction: f64,
        text: String,
    },
    BlastDone {
        success: bool,
        message: String,
        info: Option<BlastInfo>,
    },
    TreeDone {
        message: String,
        support_path: Option<String>,
    },
    DbBuildDone {
        success: bool,
        output: String,
        db_name: String,
    },
    VisualizeDone(Result<String, String>),
}

struct ZoneState {
    db_dir: PathBuf,
    db_groups: DbGroups,
    auto_output_base: String,
    updating_output: bool,
    last_blast_xmls: Vec<String>,
    last_blast_db_names: Vec<String>,
    last_blast_db_types: HashMap<String, String>,
    last_blast_primary: String,
    zone_xml_cache: Option<PathBuf>,
    current_tree_path: Option<String>,
    tx: mpsc::Sender<ZoneEvent>,
    rx: mpsc::Receiver<ZoneEvent>,
}

#[derive(Clone)]
struct ZoneUi {
    window: gtk::Window,
    page_root: gtk::Widget,
    db_treeview: gtk::TreeView,
    db_store: gtk::TreeStore,
    db_add_button: gtk::Button,
    db_remove_button: gtk::Button,
    db_new_group_button: gtk::Button,
    query_file_entry: gtk::Entry,
    query_file_button: gtk::Button,
    query_paste_view: gtk::TextView,
    blast_type_label: gtk::Label,
    hits_entry: gtk::Entry,
    evalue_entry: gtk::Entry,
    outfmt_tabular_check: gtk::CheckButton,
    outfmt_xml_check: gtk::CheckButton,
    outfmt_json_check: gtk::CheckButton,
    fasta_extract_check: gtk::CheckButton,
    merge_check: gtk::CheckButton,
    output_entry: gtk::Entry,
    output_browse_button: gtk::Button,
    output_temp_button: gtk::Button,
    output_suffix_label: gtk::Label,
    output_db_suffix_label: gtk::Label,
    run_button: gtk::Button,
    stop_blast_button: gtk::Button,
    blast_progress: gtk::ProgressBar,
    build_tree_button: gtk::Button,
    stop_tree_button: gtk::Button,
    tree_progress: gtk::ProgressBar,
    tree_top_entry: gtk::Entry,
    tree_step_label: gtk::Label,
    result_view: gtk::TextView,
    log_view: gtk::TextView,
    visualize_button: gtk::Button,
    context_popover: Rc<RefCell<Option<gtk::Popover>>>,
    tree_pid: Arc<Mutex<Option<u32>>>,
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Blast Zone page is missing widget #{name}"))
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

fn append_result(view: &gtk::TextView, message: &str) {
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SuffixState {
    Empty,
    None,
    Directory,
    Tabular,
    Xml,
    Json,
    Fasta,
    Unsupported,
}

impl SuffixState {
    fn kind(self) -> Option<&'static str> {
        match self {
            SuffixState::Tabular => Some("tabular"),
            SuffixState::Xml => Some("xml"),
            SuffixState::Json => Some("json"),
            SuffixState::Fasta => Some("fasta"),
            _ => None,
        }
    }
}

#[derive(Debug, Clone)]
struct SplitOutput {
    base: String,
    suffix: String,
    state: SuffixState,
}

fn split_extension(text: &str) -> (String, String) {
    let separator = text.rfind('/');
    let basename_start = separator.map_or(0, |index| index + 1);
    let Some(dot_offset) = text[basename_start..].rfind('.') else {
        return (text.to_string(), String::new());
    };
    let dot = basename_start + dot_offset;
    if dot <= basename_start {
        return (text.to_string(), String::new());
    }
    if text[basename_start..dot]
        .chars()
        .all(|character| character == '.')
    {
        return (text.to_string(), String::new());
    }
    (text[..dot].to_string(), text[dot..].to_string())
}

fn basename_python(text: &str) -> &str {
    match text.rfind('/') {
        Some(index) => &text[index + 1..],
        None => text,
    }
}

fn join_path(directory: &str, name: &str) -> String {
    if name.starts_with('/') {
        return name.to_string();
    }
    if directory.is_empty() {
        return name.to_string();
    }
    if directory == "/" {
        return format!("/{name}");
    }
    if directory.ends_with('/') {
        return format!("{directory}{name}");
    }
    format!("{directory}/{name}")
}

fn expanduser_text(text: &str) -> String {
    if text == "~" {
        return std::env::var("HOME").unwrap_or_else(|_| text.to_string());
    }
    if let Some(rest) = text.strip_prefix("~/") {
        if let Ok(home) = std::env::var("HOME") {
            return format!("{home}/{rest}");
        }
    }
    text.to_string()
}

fn selected_formats(ui: &ZoneUi) -> Vec<String> {
    let mut formats = Vec::new();
    if ui.outfmt_tabular_check.is_active() {
        formats.push("tabular".to_string());
    }
    if ui.outfmt_xml_check.is_active() {
        formats.push("xml".to_string());
    }
    if ui.outfmt_json_check.is_active() {
        formats.push("json".to_string());
    }
    if ui.fasta_extract_check.is_active() {
        formats.push("fasta".to_string());
    }
    formats
}

fn split_output_text(text: &str, auto_base: &str) -> SplitOutput {
    let text = text.trim();
    if text.is_empty() {
        return SplitOutput {
            base: String::new(),
            suffix: String::new(),
            state: SuffixState::Empty,
        };
    }
    if !auto_base.is_empty() && text == auto_base {
        return SplitOutput {
            base: text.to_string(),
            suffix: String::new(),
            state: SuffixState::None,
        };
    }
    let expanded = expanduser_text(text);
    if Path::new(&expanded).is_dir() {
        return SplitOutput {
            base: expanded,
            suffix: String::new(),
            state: SuffixState::Directory,
        };
    }
    let (base, extension) = split_extension(text);
    if !extension.is_empty() {
        let lower = extension.to_ascii_lowercase();
        let state = match lower.as_str() {
            ".tsv" => SuffixState::Tabular,
            ".xml" => SuffixState::Xml,
            ".json" => SuffixState::Json,
            value if FASTA_SUFFIXES.contains(&value) => SuffixState::Fasta,
            _ => SuffixState::Unsupported,
        };
        if state == SuffixState::Unsupported {
            return SplitOutput {
                base: text.to_string(),
                suffix: extension,
                state,
            };
        }
        return SplitOutput {
            base,
            suffix: extension,
            state,
        };
    }
    SplitOutput {
        base: text.to_string(),
        suffix: String::new(),
        state: SuffixState::None,
    }
}

fn default_suffix(kind: &str) -> String {
    match kind {
        "tabular" => ".tsv".to_string(),
        "xml" => ".xml".to_string(),
        "json" => ".json".to_string(),
        "fasta" => ".fasta".to_string(),
        other => format!(".{other}"),
    }
}

fn output_suffix_map(
    formats: &[String],
    typed_suffix: &str,
    typed_kind: Option<&str>,
) -> HashMap<String, String> {
    let mut suffixes = HashMap::new();
    for kind in formats {
        if kind == "fasta"
            && typed_kind == Some("fasta")
            && FASTA_SUFFIXES.contains(&typed_suffix.to_ascii_lowercase().as_str())
        {
            suffixes.insert(kind.clone(), typed_suffix.to_string());
        } else {
            suffixes.insert(kind.clone(), default_suffix(kind));
        }
    }
    suffixes
}

fn current_paste_text(ui: &ZoneUi) -> String {
    let buffer = ui.query_paste_view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
}

fn query_output_info(ui: &ZoneUi) -> (Option<PathBuf>, String) {
    let query_file = ui.query_file_entry.text().trim().to_string();
    if !query_file.is_empty() {
        let absolute = python_abspath(Path::new(&query_file));
        let directory = absolute
            .parent()
            .map(Path::to_path_buf)
            .unwrap_or_else(|| PathBuf::from("."));
        let stem = split_extension(basename_python(&query_file)).0;
        return (
            Some(directory),
            if stem.is_empty() {
                "query".to_string()
            } else {
                stem
            },
        );
    }
    if !current_paste_text(ui).trim().is_empty() {
        let directory = std::env::current_dir().unwrap_or_else(|_| PathBuf::from("."));
        return (Some(directory), "query".to_string());
    }
    (None, "query".to_string())
}

fn default_output_base(ui: &ZoneUi) -> String {
    let (directory, stem) = query_output_info(ui);
    let Some(directory) = directory else {
        return String::new();
    };
    join_path(&directory.to_string_lossy(), &format!("{stem}_blast"))
}

fn update_output_default(state: &mut ZoneState, ui: &ZoneUi) {
    if state.updating_output {
        return;
    }
    let default_base = default_output_base(ui);
    if default_base.is_empty() {
        return;
    }
    let current = ui.output_entry.text().trim().to_string();
    if current.is_empty() || current == state.auto_output_base {
        state.updating_output = true;
        ui.output_entry.set_text(&default_base);
        state.updating_output = false;
        state.auto_output_base = default_base;
    }
}

fn update_suffix_preview(state: &ZoneState, ui: &ZoneUi) {
    let split = split_output_text(&ui.output_entry.text(), &state.auto_output_base);
    let formats = selected_formats(ui);
    let typed_kind = split.state.kind();
    let suffixes = output_suffix_map(&formats, &split.suffix, typed_kind);
    let mut parts: Vec<String> = Vec::new();
    for kind in FORMAT_ORDER {
        if let Some(suffix) = suffixes.get(kind) {
            parts.push(suffix.clone());
        }
    }
    let text = if parts.is_empty() {
        "(no output selected)".to_string()
    } else {
        parts.join(" ")
    };
    let color = if !split.suffix.is_empty() && split.state.kind().is_some() {
        "#26a269"
    } else if !split.suffix.is_empty() && split.state == SuffixState::Unsupported {
        "#c01c28"
    } else {
        "#3584e4"
    };
    ui.output_suffix_label.set_markup(&format!(
        "<span foreground=\"{color}\">{}</span>",
        glib::markup_escape_text(&text)
    ));
}

fn tree_store_string(store: &gtk::TreeStore, iter: &gtk::TreeIter, column: i32) -> String {
    store
        .get_value(iter, column)
        .get::<String>()
        .unwrap_or_default()
}

fn selected_databases(ui: &ZoneUi) -> Vec<(String, String)> {
    fn traverse(
        store: &gtk::TreeStore,
        parent: Option<&gtk::TreeIter>,
        selected: &mut Vec<(String, String)>,
    ) {
        let mut child = store.iter_children(parent);
        while let Some(iter) = child {
            let checked = store.get_value(&iter, 0).get::<bool>().unwrap_or(false);
            let kind = tree_store_string(store, &iter, 2);
            if kind != "GROUP" && checked {
                let name = tree_store_string(store, &iter, 3);
                selected.push((name, kind));
            }
            if store.iter_has_child(&iter) {
                traverse(store, Some(&iter), selected);
            }
            let mut next = iter;
            if !store.iter_next(&mut next) {
                break;
            }
            child = Some(next);
        }
    }
    let mut selected = Vec::new();
    traverse(&ui.db_store, None, &mut selected);
    selected
}

fn update_db_suffix_preview(state: &ZoneState, ui: &ZoneUi) {
    let _ = state;
    if ui.merge_check.is_active() {
        ui.output_db_suffix_label.set_visible(false);
        return;
    }
    let names: Vec<String> = selected_databases(ui)
        .into_iter()
        .map(|(name, _kind)| name)
        .collect();
    let (text, tooltip) = if names.is_empty() {
        (
            "_<subjectdb>".to_string(),
            "Select database(s) to show the per-file database suffix.".to_string(),
        )
    } else if names.len() == 1 {
        let mut text = format!("_{}", names[0]);
        if text.chars().count() > 20 {
            let shortened: String = text.chars().take(19).collect();
            text = format!("{shortened}…");
        }
        (
            text,
            format!("One file per selected database: {}", names.join(", ")),
        )
    } else {
        let extra = format!(" +{}", names.len() - 1);
        let mut first = names[0].clone();
        let available = (20usize).saturating_sub(extra.chars().count()).max(1);
        if first.chars().count() > available {
            let take = available.saturating_sub(1).max(1);
            let shortened: String = first.chars().take(take).collect();
            first = format!("{shortened}…");
        }
        (
            format!("_{first}{extra}"),
            format!("One file per selected database: {}", names.join(", ")),
        )
    };
    ui.output_db_suffix_label.set_visible(true);
    ui.output_db_suffix_label.set_tooltip_text(Some(&tooltip));
    ui.output_db_suffix_label.set_markup(&format!(
        "<span foreground=\"#e66100\">Per-database suffix: {}</span>",
        glib::markup_escape_text(&text)
    ));
}

fn mixed_db_types(state: &ZoneState, ui: &ZoneUi) -> bool {
    let selected_types: HashSet<String> = selected_databases(ui)
        .into_iter()
        .map(|(_name, kind)| kind)
        .collect();
    let last_types: HashSet<String> = state.last_blast_db_types.values().cloned().collect();
    let has_both = |types: &HashSet<String>| types.contains("DNA") && types.contains("Protein");
    has_both(&selected_types) || has_both(&last_types)
}

fn update_tree_tooltip(state: &ZoneState, ui: &ZoneUi) {
    if mixed_db_types(state, ui) {
        ui.build_tree_button
            .set_tooltip_text(Some(MIXED_TREE_TOOLTIP));
    } else {
        ui.build_tree_button.set_tooltip_text(None);
    }
}

fn update_output_ui(state: &mut ZoneState, ui: &ZoneUi) {
    update_output_default(state, ui);
    update_suffix_preview(state, ui);
    update_db_suffix_preview(state, ui);
    update_tree_tooltip(state, ui);
}

fn create_temp_file(suffix: &str) -> Result<PathBuf, String> {
    let temp_dir = std::env::temp_dir();
    for _ in 0..100 {
        let id = NEXT_TEMP_ID.fetch_add(1, AtomicOrdering::Relaxed);
        let path = temp_dir.join(format!(
            "gntools_zone_tmp_{}_{}.{}",
            std::process::id(),
            id,
            suffix
        ));
        match fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
        {
            Ok(_) => return Ok(path),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(error.to_string()),
        }
    }
    Err("could not create a temporary file".to_string())
}

fn create_temp_dir(prefix: &str) -> Result<PathBuf, String> {
    let temp_dir = std::env::temp_dir();
    for _ in 0..100 {
        let id = NEXT_TEMP_ID.fetch_add(1, AtomicOrdering::Relaxed);
        let path = temp_dir.join(format!("{prefix}_{}_{}", std::process::id(), id));
        match fs::create_dir(&path) {
            Ok(()) => return Ok(path),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(error.to_string()),
        }
    }
    Err("could not create a temporary directory".to_string())
}

fn query_sequence_type(ui: &ZoneUi) -> String {
    let path = ui.query_file_entry.text().trim().to_string();
    if !path.is_empty() && Path::new(&path).is_file() {
        return detect_sequence_type_file(Path::new(&path));
    }
    let text = current_paste_text(ui);
    let text = text.trim();
    if text.is_empty() {
        return String::new();
    }
    let suffix = if text.starts_with('@') { "fq" } else { "fa" };
    let Ok(temp_path) = create_temp_file(suffix) else {
        return String::new();
    };
    let mut content = text.to_string();
    if !content.ends_with('\n') {
        content.push('\n');
    }
    let result = fs::write(&temp_path, content)
        .map(|_| detect_sequence_type_file(&temp_path))
        .unwrap_or_default();
    let _ = fs::remove_file(&temp_path);
    result
}

fn update_mode_label(ui: &ZoneUi) {
    let selected = selected_databases(ui);
    if selected.is_empty() {
        ui.blast_type_label.set_text("Auto");
        return;
    }
    let query_type = query_sequence_type(ui);
    if query_type.is_empty() {
        ui.blast_type_label.set_text("Auto");
        return;
    }
    let mut programs: BTreeSet<&'static str> = BTreeSet::new();
    for (_name, db_type) in selected {
        if db_type == "Protein" {
            programs.insert(if query_type == "nucl" {
                "blastx"
            } else {
                "blastp"
            });
        } else {
            programs.insert(if query_type == "nucl" {
                "blastn"
            } else {
                "tblastn"
            });
        }
    }
    ui.blast_type_label
        .set_text(&programs.into_iter().collect::<Vec<_>>().join(" / "));
}

fn discover_databases(db_dir: &Path) -> Vec<(String, String)> {
    let mut names: Vec<String> = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    let Ok(entries) = fs::read_dir(db_dir) else {
        return Vec::new();
    };
    for entry in entries.flatten() {
        let path = entry.path();
        let extension = path
            .extension()
            .map(|value| value.to_string_lossy().to_string())
            .unwrap_or_default();
        if extension != "pin" && extension != "nin" {
            continue;
        }
        let Some(stem) = path.file_stem() else {
            continue;
        };
        let name = stem.to_string_lossy().into_owned();
        if seen.insert(name.clone()) {
            names.push(name);
        }
    }
    names
        .into_iter()
        .map(|name| {
            let kind = if db_dir.join(format!("{name}.pin")).is_file() {
                "Protein"
            } else {
                "DNA"
            };
            (name, kind.to_string())
        })
        .collect()
}

fn refresh_databases(state: &mut ZoneState, ui: &ZoneUi) {
    ui.db_store.clear();
    if !state.db_dir.exists() {
        update_mode_label(ui);
        update_output_ui(state, ui);
        return;
    }
    let real_dbs = discover_databases(&state.db_dir);
    let mut group_order: Vec<String> = Vec::new();
    let mut grouped: Vec<(String, Vec<(String, String)>)> = Vec::new();
    for (key, group_name) in state.db_groups.iter() {
        if key.starts_with("__empty_group_") && !group_order.contains(group_name) {
            group_order.push(group_name.clone());
            grouped.push((group_name.clone(), Vec::new()));
        }
    }
    for (db_name, db_type) in real_dbs {
        let group = group_get(&state.db_groups, &db_name)
            .unwrap_or("Other Databases")
            .to_string();
        let index = if let Some(index) = group_order.iter().position(|name| name == &group) {
            index
        } else {
            group_order.push(group.clone());
            grouped.push((group.clone(), Vec::new()));
            grouped.len() - 1
        };
        grouped[index].1.push((db_name, db_type));
    }
    for (group_name, dbs) in grouped {
        let parent = ui.db_store.append(None);
        let group_markup = format!("<b>{}</b>", glib::markup_escape_text(&group_name));
        ui.db_store.set_value(&parent, 0, &false.to_value());
        ui.db_store.set_value(&parent, 1, &group_name.to_value());
        ui.db_store.set_value(&parent, 2, &"GROUP".to_value());
        ui.db_store.set_value(&parent, 3, &group_name.to_value());
        ui.db_store
            .set_value(&parent, 4, &"folder-symbolic".to_value());
        ui.db_store.set_value(&parent, 5, &group_markup.to_value());
        for (name, db_type) in dbs {
            let color = if db_type == "Protein" {
                "#e01b24"
            } else if db_type == "DNA" {
                "#3584e4"
            } else {
                "gray"
            };
            let markup = format!(
                "{} <span size=\"small\" foreground=\"{}\">[{}]</span>",
                glib::markup_escape_text(&name),
                color,
                glib::markup_escape_text(&db_type)
            );
            let child = ui.db_store.append(Some(&parent));
            ui.db_store.set_value(&child, 0, &false.to_value());
            ui.db_store
                .set_value(&child, 1, &format!("{name} [{db_type}]").to_value());
            ui.db_store.set_value(&child, 2, &db_type.to_value());
            ui.db_store.set_value(&child, 3, &name.to_value());
            ui.db_store
                .set_value(&child, 4, &"text-x-generic-symbolic".to_value());
            ui.db_store.set_value(&child, 5, &markup.to_value());
        }
    }
    ui.db_treeview.expand_all();
    update_mode_label(ui);
    update_output_ui(state, ui);
}

type TextCallback = Rc<RefCell<Option<Box<dyn FnOnce(Option<String>)>>>>;

fn prompt_text(
    ui: &ZoneUi,
    title: &str,
    message: &str,
    initial: &str,
    placeholder: &str,
    ok_label: &'static str,
    callback: impl FnOnce(Option<String>) + 'static,
) {
    let dialog = gtk::Dialog::new();
    dialog.set_title(Some(title));
    dialog.set_transient_for(Some(&ui.window));
    dialog.set_modal(true);
    dialog.set_default_size(360, 140);
    dialog.add_button("Cancel", gtk::ResponseType::Cancel);
    dialog.add_button(ok_label, gtk::ResponseType::Ok);
    dialog.set_default_response(gtk::ResponseType::Ok);
    let content = dialog.content_area();
    content.set_spacing(8);
    content.set_margin_top(12);
    content.set_margin_bottom(12);
    content.set_margin_start(12);
    content.set_margin_end(12);
    let label = gtk::Label::new(Some(message));
    label.set_xalign(0.0);
    label.set_wrap(true);
    let entry = gtk::Entry::new();
    entry.set_placeholder_text(Some(placeholder));
    entry.set_text(initial);
    entry.set_activates_default(true);
    entry.set_hexpand(true);
    content.append(&label);
    content.append(&entry);
    let callback_cell: TextCallback = Rc::new(RefCell::new(Some(Box::new(callback))));
    let entry_for_response = entry.clone();
    let dialog_for_response = dialog.clone();
    dialog.connect_response(move |_dialog, response| {
        let value = if response == gtk::ResponseType::Ok {
            let text = entry_for_response.text().trim().to_string();
            if text.is_empty() { None } else { Some(text) }
        } else {
            None
        };
        dialog_for_response.close();
        if let Some(callback) = callback_cell.borrow_mut().take() {
            callback(value);
        }
    });
    dialog.present();
}

fn save_groups_logged(state: &mut ZoneState, ui: &ZoneUi) {
    if let Err(error) = save_db_groups(&state.db_dir, &state.db_groups) {
        append_log(&ui.log_view, &format!("Failed to save db groups: {error}"));
    }
}

fn database_files(db_dir: &Path, db_name: &str) -> Vec<PathBuf> {
    let prefix = format!("{db_name}.");
    let Ok(entries) = fs::read_dir(db_dir) else {
        return Vec::new();
    };
    entries
        .flatten()
        .map(|entry| entry.path())
        .filter(|path| {
            path.is_file()
                && path
                    .file_name()
                    .map(|name| name.to_string_lossy().starts_with(&prefix))
                    .unwrap_or(false)
        })
        .collect()
}

fn rename_database(state: &mut ZoneState, ui: &ZoneUi, old_name: &str, new_name: &str) -> bool {
    if new_name.is_empty()
        || new_name != basename_python(new_name)
        || new_name == "."
        || new_name == ".."
    {
        append_log(
            &ui.log_view,
            &format!("[Databases] Invalid database name: '{new_name}'"),
        );
        return false;
    }
    let sources = database_files(&state.db_dir, old_name);
    if sources.is_empty() {
        append_log(
            &ui.log_view,
            &format!("[Databases] Error: no BLAST files found for '{old_name}'."),
        );
        return false;
    }
    if !database_files(&state.db_dir, new_name).is_empty() {
        append_log(
            &ui.log_view,
            &format!("[Databases] Error: database '{new_name}' already exists."),
        );
        return false;
    }
    let mut moves: Vec<(PathBuf, PathBuf)> = Vec::new();
    for source in sources {
        let name = source
            .file_name()
            .map(|value| value.to_string_lossy().into_owned())
            .unwrap_or_default();
        let rest = name.strip_prefix(old_name).unwrap_or("");
        let destination = state.db_dir.join(format!("{new_name}{rest}"));
        if destination.exists() {
            append_log(
                &ui.log_view,
                &format!(
                    "[Databases] Error: '{}' already exists.",
                    destination
                        .file_name()
                        .unwrap_or_default()
                        .to_string_lossy()
                ),
            );
            return false;
        }
        moves.push((source, destination));
    }
    for (source, destination) in moves {
        if let Err(error) = fs::rename(&source, &destination) {
            append_log(
                &ui.log_view,
                &format!("[Databases] Error renaming '{}': {error}", source.display()),
            );
            return false;
        }
    }
    if group_get(&state.db_groups, old_name).is_some() {
        group_rename_database(&mut state.db_groups, old_name, new_name);
        save_groups_logged(state, ui);
    }
    refresh_databases(state, ui);
    append_log(
        &ui.log_view,
        &format!("[Databases] Renamed database '{old_name}' -> '{new_name}'."),
    );
    true
}

fn delete_database(state: &mut ZoneState, ui: &ZoneUi, name: &str) {
    for path in database_files(&state.db_dir, name) {
        if let Err(error) = fs::remove_file(&path) {
            append_log(
                &ui.log_view,
                &format!(
                    "[Databases] Error deleting '{}': {error}",
                    path.file_name().unwrap_or_default().to_string_lossy()
                ),
            );
        }
    }
    if group_remove(&mut state.db_groups, name).is_some() {
        save_groups_logged(state, ui);
    }
    refresh_databases(state, ui);
    append_log(
        &ui.log_view,
        &format!("[Databases] Deleted database '{name}'."),
    );
}

fn start_build_database(
    state_rc: &Rc<RefCell<ZoneState>>,
    ui: &ZoneUi,
    input_file: PathBuf,
    db_name: String,
) {
    append_log(
        &ui.log_view,
        &format!("Building BLAST database '{db_name}'..."),
    );
    let (db_dir, sender) = {
        let state = state_rc.borrow();
        (state.db_dir.clone(), state.tx.clone())
    };
    thread::spawn(move || {
        let log_sender = sender.clone();
        let mut log = move |message: &str| {
            let _ = log_sender.send(ZoneEvent::Log(message.to_string()));
        };
        let (success, output) = build_blast_database(&input_file, &db_name, &db_dir, &mut log);
        let _ = sender.send(ZoneEvent::DbBuildDone {
            success,
            output,
            db_name,
        });
    });
}

fn open_new_database_chooser(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi) {
    let dialog = gtk::FileDialog::new();
    dialog.set_title("Select FASTA or FastQ File to Build Database");
    dialog.set_modal(true);
    let state_for_dialog = state_rc.clone();
    let ui_for_dialog = ui.clone();
    dialog.open(Some(&ui.window), None::<&gio::Cancellable>, move |result| {
        let Ok(file) = result else {
            return;
        };
        let Some(path) = file.path() else {
            return;
        };
        let default_name = split_extension(basename_python(&path.to_string_lossy())).0;
        let state_for_name = state_for_dialog.clone();
        let ui_for_name = ui_for_dialog.clone();
        prompt_text(
            &ui_for_dialog,
            "Database Name",
            "Enter a name for the new BLAST database:",
            &default_name,
            "Database name",
            "Create",
            move |value| {
                if let Some(name) = value {
                    start_build_database(&state_for_name, &ui_for_name, path, name);
                }
            },
        );
    });
}

fn prompt_new_group(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi) {
    let state_for_callback = state_rc.clone();
    let ui_for_callback = ui.clone();
    prompt_text(
        ui,
        "New Group",
        "Enter a name for the database group:",
        "",
        "Group name",
        "Create",
        move |value| {
            let Some(name) = value else {
                return;
            };
            let Ok(mut state) = state_for_callback.try_borrow_mut() else {
                return;
            };
            group_set(
                &mut state.db_groups,
                &format!("__empty_group_{name}"),
                &name,
            );
            save_groups_logged(&mut state, &ui_for_callback);
            refresh_databases(&mut state, &ui_for_callback);
        },
    );
}

fn prompt_rename_group(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi, old_name: String) {
    let state_for_callback = state_rc.clone();
    let ui_for_callback = ui.clone();
    let initial_name = old_name.clone();
    prompt_text(
        ui,
        "Rename Group",
        "Enter the new group name:",
        &initial_name,
        "Group name",
        "Save",
        move |value| {
            let Some(new_name) = value else {
                return;
            };
            if new_name == old_name {
                return;
            }
            let Ok(mut state) = state_for_callback.try_borrow_mut() else {
                return;
            };
            group_rename_group(&mut state.db_groups, &old_name, &new_name);
            save_groups_logged(&mut state, &ui_for_callback);
            refresh_databases(&mut state, &ui_for_callback);
        },
    );
}

fn prompt_rename_database(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi, old_name: String) {
    let state_for_callback = state_rc.clone();
    let ui_for_callback = ui.clone();
    let initial_name = old_name.clone();
    prompt_text(
        ui,
        "Rename",
        "Enter the new database name:",
        &initial_name,
        "Database name",
        "Save",
        move |value| {
            let Some(new_name) = value else {
                return;
            };
            if new_name == old_name {
                return;
            }
            let Ok(mut state) = state_for_callback.try_borrow_mut() else {
                return;
            };
            rename_database(&mut state, &ui_for_callback, &old_name, &new_name);
        },
    );
}

fn confirm_delete(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi, is_group: bool, name: String) {
    let message = if is_group {
        format!("Delete group '{name}'? The databases themselves are not deleted.")
    } else {
        format!("Delete BLAST database '{name}' and all its files?")
    };
    let dialog = gtk::AlertDialog::builder()
        .message(message)
        .modal(true)
        .cancel_button(0)
        .build();
    dialog.set_buttons(&["Cancel", "Delete"]);
    let state_for_callback = state_rc.clone();
    let ui_for_callback = ui.clone();
    dialog.choose(Some(&ui.window), None::<&gio::Cancellable>, move |result| {
        if result != Ok(1) {
            return;
        }
        let Ok(mut state) = state_for_callback.try_borrow_mut() else {
            return;
        };
        if is_group {
            group_remove_group(&mut state.db_groups, &name);
            save_groups_logged(&mut state, &ui_for_callback);
            refresh_databases(&mut state, &ui_for_callback);
        } else {
            delete_database(&mut state, &ui_for_callback, &name);
        }
    });
}

fn show_db_context_menu(
    ui: &ZoneUi,
    state_rc: &Rc<RefCell<ZoneState>>,
    is_group: bool,
    name: Option<String>,
    x: f64,
    y: f64,
) {
    if let Some(previous) = ui.context_popover.borrow_mut().take() {
        previous.popdown();
        previous.unparent();
    }
    let popover = gtk::Popover::new();
    popover.set_parent(&ui.page_root);
    popover.set_has_arrow(false);
    if let Some((page_x, page_y)) = ui.db_treeview.translate_coordinates(&ui.page_root, x, y) {
        popover.set_pointing_to(Some(&gtk::gdk::Rectangle::new(
            page_x as i32,
            page_y as i32,
            1,
            1,
        )));
    }
    let content = gtk::Box::new(gtk::Orientation::Vertical, 4);
    content.set_margin_top(6);
    content.set_margin_bottom(6);
    content.set_margin_start(6);
    content.set_margin_end(6);
    let add_action = |label: &str, destructive: bool, callback: Box<dyn Fn() + 'static>| {
        let button = gtk::Button::with_label(label);
        if destructive {
            button.add_css_class("destructive-action");
        }
        button.connect_clicked(move |_| callback());
        content.append(&button);
    };
    let state_for_new_group = state_rc.clone();
    let ui_for_new_group = ui.clone();
    let state_for_new_db = state_rc.clone();
    let ui_for_new_db = ui.clone();
    let state_for_rename = state_rc.clone();
    let ui_for_rename = ui.clone();
    let state_for_delete = state_rc.clone();
    let ui_for_delete = ui.clone();
    let popover_for_buttons = popover.clone();
    let name_for_actions = name.clone();
    let make_button = |label: &str, destructive: bool, closure: Box<dyn Fn() + 'static>| {
        let button = gtk::Button::with_label(label);
        if destructive {
            button.add_css_class("destructive-action");
        }
        let popover_for_button = popover_for_buttons.clone();
        button.connect_clicked(move |_| {
            popover_for_button.popdown();
            closure();
        });
        content.append(&button);
    };
    let _ = add_action;
    match (name_for_actions, is_group) {
        (Some(group_name), true) => {
            let state = state_for_rename.clone();
            let ui = ui_for_rename.clone();
            let group_name_for_rename = group_name.clone();
            make_button(
                "Rename Group",
                false,
                Box::new(move || prompt_rename_group(&state, &ui, group_name_for_rename.clone())),
            );
            let state = state_for_delete.clone();
            let ui = ui_for_delete.clone();
            make_button(
                "Delete Group",
                true,
                Box::new(move || confirm_delete(&state, &ui, true, group_name.clone())),
            );
        }
        (Some(db_name), false) => {
            let state = state_for_rename.clone();
            let ui = ui_for_rename.clone();
            let db_name_for_rename = db_name.clone();
            make_button(
                "Rename Database",
                false,
                Box::new(move || prompt_rename_database(&state, &ui, db_name_for_rename.clone())),
            );
            let state = state_for_delete.clone();
            let ui = ui_for_delete.clone();
            make_button(
                "Delete Database",
                true,
                Box::new(move || confirm_delete(&state, &ui, false, db_name.clone())),
            );
        }
        (None, _) => {
            let state = state_for_new_group.clone();
            let ui = ui_for_new_group.clone();
            make_button(
                "New Group",
                false,
                Box::new(move || prompt_new_group(&state, &ui)),
            );
            let state = state_for_new_db.clone();
            let ui = ui_for_new_db.clone();
            make_button(
                "New Database",
                false,
                Box::new(move || open_new_database_chooser(&state, &ui)),
            );
        }
    }
    popover.set_child(Some(&content));
    let popover_for_closed = popover.clone();
    popover.connect_closed(move |_| {
        popover_for_closed.unparent();
    });
    *ui.context_popover.borrow_mut() = Some(popover.clone());
    popover.popup();
}

fn setup_db_treeview(ui: &ZoneUi, state_rc: &Rc<RefCell<ZoneState>>) {
    ui.db_treeview.set_model(Some(&ui.db_store));
    ui.db_treeview.set_enable_tree_lines(true);
    ui.db_treeview.set_headers_visible(true);
    ui.db_treeview.set_tooltip_column(3);

    let toggle = gtk::CellRendererToggle::new();
    let toggle_column = gtk::TreeViewColumn::new();
    toggle_column.set_title("Select");
    toggle_column.pack_start(&toggle, false);
    toggle_column.add_attribute(&toggle, "active", 0);
    ui.db_treeview.append_column(&toggle_column);
    {
        let store = ui.db_store.clone();
        let state = state_rc.clone();
        let ui_for_toggle = ui.clone();
        toggle.connect_toggled(move |_renderer, path| {
            let Some(iter) = store.iter(&path) else {
                return;
            };
            let old = store.get_value(&iter, 0).get::<bool>().unwrap_or(false);
            let new_value = !old;
            store.set_value(&iter, 0, &new_value.to_value());
            let kind = tree_store_string(&store, &iter, 2);
            if kind == "GROUP" {
                let mut child = store.iter_children(Some(&iter));
                while let Some(child_iter) = child {
                    store.set_value(&child_iter, 0, &new_value.to_value());
                    let mut next = child_iter;
                    if !store.iter_next(&mut next) {
                        break;
                    }
                    child = Some(next);
                }
            } else if let Some(parent) = store.iter_parent(&iter) {
                let mut all_checked = true;
                let mut child = store.iter_children(Some(&parent));
                while let Some(child_iter) = child {
                    if !store
                        .get_value(&child_iter, 0)
                        .get::<bool>()
                        .unwrap_or(false)
                    {
                        all_checked = false;
                        break;
                    }
                    let mut next = child_iter;
                    if !store.iter_next(&mut next) {
                        break;
                    }
                    child = Some(next);
                }
                store.set_value(&parent, 0, &all_checked.to_value());
            }
            update_mode_label(&ui_for_toggle);
            if let Ok(mut state) = state.try_borrow_mut() {
                update_output_ui(&mut state, &ui_for_toggle);
            }
        });
    }

    let text_renderer = gtk::CellRendererText::new();
    let text_column = gtk::TreeViewColumn::new();
    text_column.set_title("Database Group / Name");
    text_column.pack_start(&text_renderer, true);
    text_column.set_cell_data_func(&text_renderer, |_column, cell, model, iter| {
        let name = model.get_value(iter, 3).get::<String>().unwrap_or_default();
        let kind = model.get_value(iter, 2).get::<String>().unwrap_or_default();
        let markup = if kind == "GROUP" {
            format!(
                "<b>{}</b>",
                glib::markup_escape_text(&compact_tree_name(&name, 20))
            )
        } else {
            let color = if kind == "Protein" {
                "#e01b24"
            } else if kind == "DNA" {
                "#3584e4"
            } else {
                "gray"
            };
            format!(
                "{} <span size=\"small\" foreground=\"{}\">[{}]</span>",
                glib::markup_escape_text(&compact_tree_name(&name, 12)),
                color,
                glib::markup_escape_text(&kind),
            )
        };
        cell.set_property("markup", markup);
    });
    ui.db_treeview.append_column(&text_column);

    {
        let ui_for_selection = ui.clone();
        ui.db_treeview
            .selection()
            .connect_changed(move |_selection| {
                update_mode_label(&ui_for_selection);
            });
    }

    {
        let treeview = ui.db_treeview.clone();
        let store = ui.db_store.clone();
        let state = state_rc.clone();
        let ui_for_click = ui.clone();
        let gesture = gtk::GestureClick::new();
        gesture.set_button(3);
        gesture.connect_pressed(move |_gesture, _n_press, x, y| {
            let path = treeview
                .path_at_pos(x as i32, y as i32)
                .and_then(|(path, _column, _cell_x, _cell_y)| path);
            let (is_group, name) = if let Some(path) = &path {
                treeview.selection().select_path(path);
                if let Some(iter) = store.iter(path) {
                    let kind = tree_store_string(&store, &iter, 2);
                    (kind == "GROUP", Some(tree_store_string(&store, &iter, 3)))
                } else {
                    (false, None)
                }
            } else {
                (false, None)
            };
            show_db_context_menu(&ui_for_click, &state, is_group, name, x, y);
        });
        ui.db_treeview.add_controller(gesture);
    }

    {
        let treeview = ui.db_treeview.clone();
        let store = ui.db_store.clone();
        let drag_source = gtk::DragSource::new();
        drag_source.set_actions(gtk::gdk::DragAction::MOVE);
        drag_source.connect_prepare(move |_source, x, y| {
            let path = treeview
                .path_at_pos(x as i32, y as i32)
                .and_then(|(path, _column, _cell_x, _cell_y)| path)?;
            let iter = store.iter(&path)?;
            if tree_store_string(&store, &iter, 2) == "GROUP" {
                return None;
            }
            let name = tree_store_string(&store, &iter, 3);
            Some(gtk::gdk::ContentProvider::for_value(&name.to_value()))
        });
        ui.db_treeview.add_controller(drag_source);
    }

    {
        let treeview = ui.db_treeview.clone();
        let store = ui.db_store.clone();
        let state = state_rc.clone();
        let ui_for_drop = ui.clone();
        let drop_target = gtk::DropTarget::new(glib::Type::STRING, gtk::gdk::DragAction::MOVE);
        drop_target.connect_drop(move |_target, value, x, y| {
            let db_name = value.get::<String>().unwrap_or_default();
            if db_name.is_empty() {
                return false;
            }
            let group_name = if let Some(path) = treeview
                .path_at_pos(x as i32, y as i32)
                .and_then(|(path, _column, _cell_x, _cell_y)| path)
            {
                let Some(iter) = store.iter(&path) else {
                    return false;
                };
                if tree_store_string(&store, &iter, 2) == "GROUP" {
                    tree_store_string(&store, &iter, 1)
                } else if let Some(parent) = store.iter_parent(&iter) {
                    tree_store_string(&store, &parent, 1)
                } else {
                    "Other Databases".to_string()
                }
            } else {
                "Other Databases".to_string()
            };
            let Ok(mut state) = state.try_borrow_mut() else {
                return false;
            };
            if group_name == "Other Databases" {
                group_remove(&mut state.db_groups, &db_name);
                append_log(
                    &ui_for_drop.log_view,
                    &format!("[Databases] Moved '{db_name}' out to Other Databases"),
                );
            } else {
                group_set(&mut state.db_groups, &db_name, &group_name);
                append_log(
                    &ui_for_drop.log_view,
                    &format!("[Databases] Moved '{db_name}' into group '{group_name}'"),
                );
            }
            save_groups_logged(&mut state, &ui_for_drop);
            refresh_databases(&mut state, &ui_for_drop);
            true
        });
        ui.db_treeview.add_controller(drop_target);
    }
}

fn on_remove_selected_database(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi) {
    let selected = ui.db_treeview.selection().selected();
    let Some((_model, iter)) = selected else {
        return;
    };
    let kind = tree_store_string(&ui.db_store, &iter, 2);
    let name = tree_store_string(&ui.db_store, &iter, 3);
    if kind.is_empty() || name.is_empty() {
        return;
    }
    confirm_delete(state_rc, ui, kind == "GROUP", name);
}

struct BlastdbGuard {
    previous: Option<std::ffi::OsString>,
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

fn tool_path(directory_env: &str, name: &str) -> PathBuf {
    if let Some(directory) = std::env::var_os(directory_env) {
        return PathBuf::from(directory).join(name);
    }
    PathBuf::from(name)
}

fn extract_fasta_by_ids(input: &Path, output: &Path, ids: &[String]) -> Result<usize, String> {
    let wanted: HashSet<Vec<u8>> = ids.iter().map(|id| id.as_bytes().to_vec()).collect();
    let mut reader = mmft::open(input).map_err(|error| error.to_string())?;
    let mut writer = mmft::Out::open(output, 1).map_err(|error| error.to_string())?;
    let mut written = 0usize;
    while let Some(record) = reader.next().map_err(|error| error.to_string())? {
        if !wanted.contains(record.id()) {
            continue;
        }
        writer
            .fasta(record.head, &record.bases(), 60)
            .map_err(|error| error.to_string())?;
        written += 1;
    }
    writer.finish().map_err(|error| error.to_string())?;
    Ok(written)
}

fn align_with_mafft(input: &Path, output: &Path, is_protein: bool) -> Result<(), String> {
    let builder = Mafft::new()
        .auto()
        .format("fasta")
        .input(input)
        .output(output)
        .progress(SilentProgress);
    let builder = if is_protein {
        builder.amino()
    } else {
        builder.nuc()
    };
    let mut sink = std::io::sink();
    builder.run(&mut sink).map_err(|error| error.to_string())
}

fn run_captured(
    command: &mut Command,
    pid_slot: &Arc<Mutex<Option<u32>>>,
) -> Result<std::process::Output, String> {
    command.stdout(Stdio::piped()).stderr(Stdio::piped());
    let child = command.spawn().map_err(|error| error.to_string())?;
    *pid_slot
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(child.id());
    let output = child.wait_with_output().map_err(|error| error.to_string());
    *pid_slot
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner()) = None;
    output
}

fn strip_ansi(text: &str) -> String {
    let mut output = String::with_capacity(text.len());
    let mut characters = text.chars().peekable();
    while let Some(character) = characters.next() {
        if character == '\u{1b}' || ('\u{80}'..='\u{9f}').contains(&character) {
            for next in characters.by_ref() {
                if ('@'..='~').contains(&next) {
                    break;
                }
            }
        } else {
            output.push(character);
        }
    }
    output
}

fn bootstrap_counts(line: &str) -> Option<(u64, u64)> {
    let index = line.find("Bootstrap")?;
    let mut rest = line[index + "Bootstrap".len()..].trim_start();
    if !rest.starts_with('[') {
        return None;
    }
    rest = &rest[1..];
    let end = rest.find(']')?;
    let mut parts = rest[..end].split('/');
    let current = parts.next()?.trim().parse::<u64>().ok()?;
    let total = parts.next()?.trim().parse::<u64>().ok()?;
    Some((current, total))
}

fn final_path(base: &str, database: Option<&str>, suffix: &str) -> String {
    match database {
        Some(name) => format!("{base}_{name}{suffix}"),
        None => format!("{base}{suffix}"),
    }
}

fn write_blast_table(
    xml_path: &Path,
    out_path: &str,
    sender: &mpsc::Sender<ZoneEvent>,
) -> Result<(), String> {
    let bytes = fs::read(xml_path).map_err(|error| error.to_string())?;
    let parsed = blast_xml::parse(&bytes)?;
    let (table, rows) = parsed.blast_table()?;
    fs::write(out_path, table.as_bytes()).map_err(|error| error.to_string())?;
    let _ = sender.send(ZoneEvent::Log(format!(
        "[BlastXML] blast table written to {out_path} ({rows} row{})",
        if rows == 1 { "" } else { "s" }
    )));
    Ok(())
}

fn write_blast_json(
    xml_path: &Path,
    out_path: &str,
    sender: &mpsc::Sender<ZoneEvent>,
) -> Result<(), String> {
    let bytes = fs::read(xml_path).map_err(|error| error.to_string())?;
    let parsed = blast_xml::parse(&bytes)?;
    let json = parsed.json()?;
    fs::write(out_path, json.as_bytes()).map_err(|error| error.to_string())?;
    let _ = sender.send(ZoneEvent::Log(format!(
        "[BlastXML] JSON result written to {out_path}"
    )));
    Ok(())
}

struct BlastJob {
    db_dir: PathBuf,
    selected: Vec<(String, String)>,
    query_file: PathBuf,
    query_temp: Option<PathBuf>,
    hits: String,
    evalue: String,
    formats: Vec<String>,
    xml_selected: bool,
    merge: bool,
    suffix_map: HashMap<String, String>,
    base_path: String,
    run_dir: PathBuf,
    cache_dir: Option<PathBuf>,
}

fn run_blast_job(
    job: &BlastJob,
    sender: &mpsc::Sender<ZoneEvent>,
) -> (bool, String, Option<BlastInfo>) {
    let log = |message: String| {
        let _ = sender.send(ZoneEvent::Log(message));
    };
    let query_seq_type = detect_sequence_type_file(&job.query_file);
    let query_bytes = fs::read(&job.query_file).map_err(|error| error.to_string());
    let mut xml_by_db: Vec<(String, String)> = Vec::new();
    let total = job.selected.len();
    for (index, (db_name, db_type)) in job.selected.iter().enumerate() {
        log(format!(
            "[BLAST] ({}/{}) Running against database: {} ({})",
            index + 1,
            total,
            db_name,
            db_type
        ));
        let blast_type = if db_type == "Protein" {
            if query_seq_type == "nucl" {
                "blastx"
            } else {
                "blastp"
            }
        } else if query_seq_type == "nucl" {
            "blastn"
        } else {
            "tblastn"
        };
        let program = match blast_type {
            "blastx" => Program::Blastx,
            "blastp" => Program::Blastp,
            "blastn" => Program::Blastn,
            _ => Program::Tblastn,
        };
        let query = match &query_bytes {
            Ok(bytes) => match read_fasta(program, Role::Query, bytes) {
                Ok(records) => records,
                Err(error) => {
                    log(format!("[BLAST] Exception on {db_name}: {error}"));
                    continue;
                }
            },
            Err(error) => {
                log(format!("[BLAST] Exception on {db_name}: {error}"));
                continue;
            }
        };
        let threads_text = max_threads().to_string();
        let search_args = [
            "-num_threads",
            threads_text.as_str(),
            "-evalue",
            job.evalue.as_str(),
            "-max_target_seqs",
            job.hits.as_str(),
        ];
        let search = match validate(program, &search_args) {
            Ok(search) => search,
            Err(error) => {
                log(format!("[BLAST] Exception on {db_name}: {error}"));
                continue;
            }
        };
        let outcome = {
            let _lock = BLASTDB_LOCK
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            let _blastdb = BlastdbGuard::new(&job.db_dir);
            run_collect(&search, Inputs::database(&query, db_name), &["5"])
        };
        match outcome {
            Ok(outcome) => {
                let Some(report) = outcome.reports.first() else {
                    log(format!("[BLAST] No result generated for {db_name}."));
                    continue;
                };
                if report.bytes.is_empty() {
                    log(format!("[BLAST] No result generated for {db_name}."));
                    continue;
                }
                let tmp_xml = job.run_dir.join(format!("database_{index}.xml"));
                match fs::write(&tmp_xml, &report.bytes) {
                    Ok(()) => {
                        xml_by_db.push((db_name.clone(), tmp_xml.to_string_lossy().into_owned()))
                    }
                    Err(error) => log(format!("[BLAST] Exception on {db_name}: {error}")),
                }
            }
            Err(error) => log(format!("[BLAST] Failed on {db_name}:\n{error}")),
        }
    }

    if xml_by_db.is_empty() {
        let _ = fs::remove_dir_all(&job.run_dir);
        if let Some(temp) = &job.query_temp {
            let _ = fs::remove_file(temp);
        }
        return (
            false,
            "BLAST finished but no results were generated.".to_string(),
            None,
        );
    }

    let output_result = (|| -> Result<(String, BlastInfo), String> {
        let mut query_count = 0usize;
        let mut hit_count = 0usize;
        for (index, (_name, path)) in xml_by_db.iter().enumerate() {
            let bytes = fs::read(path).map_err(|error| error.to_string())?;
            let parsed = blast_xml::parse(&bytes)?;
            let (queries, hits) = parsed.counts();
            if index == 0 {
                query_count = queries;
            }
            hit_count += hits;
        }
        let db_type_by_name: HashMap<String, String> = job.selected.iter().cloned().collect();
        let mut tree_xmls: Vec<String> = Vec::new();
        let mut outputs: Vec<(String, String)> = Vec::new();
        let primary;
        let message;

        if job.merge {
            let sources: Vec<PathBuf> = xml_by_db
                .iter()
                .map(|(_, path)| PathBuf::from(path))
                .collect();
            let merged_source = if sources.len() == 1 {
                sources[0].clone()
            } else {
                let merged_path = job.run_dir.join("merged.xml");
                merge_blast_xml(&sources, &merged_path)?;
                merged_path
            };
            let final_xml = if job.xml_selected {
                let suffix = job.suffix_map.get("xml").cloned().unwrap_or_default();
                PathBuf::from(final_path(&job.base_path, None, &suffix))
            } else {
                job.cache_dir
                    .as_ref()
                    .ok_or_else(|| "output cache directory is missing".to_string())?
                    .join("merged.xml")
            };
            if let Some(parent) = final_xml.parent() {
                fs::create_dir_all(parent).map_err(|error| error.to_string())?;
            }
            fs::copy(&merged_source, &final_xml).map_err(|error| error.to_string())?;
            tree_xmls.push(final_xml.to_string_lossy().into_owned());
            if job.formats.iter().any(|kind| kind == "tabular") {
                let suffix = job.suffix_map.get("tabular").cloned().unwrap_or_default();
                write_blast_table(
                    &final_xml,
                    &final_path(&job.base_path, None, &suffix),
                    sender,
                )?;
            }
            if job.formats.iter().any(|kind| kind == "json") {
                let suffix = job.suffix_map.get("json").cloned().unwrap_or_default();
                write_blast_json(
                    &final_xml,
                    &final_path(&job.base_path, None, &suffix),
                    sender,
                )?;
            }
            let mut fasta_written = false;
            if job.formats.iter().any(|kind| kind == "fasta") {
                let suffix = job.suffix_map.get("fasta").cloned().unwrap_or_default();
                let out_path = final_path(&job.base_path, None, &suffix);
                let sources: Vec<PathBuf> = job
                    .selected
                    .iter()
                    .filter_map(|(name, _kind)| database_fasta_path(name, &job.db_dir))
                    .collect();
                if sources.is_empty() {
                    log(
                        "[BLAST] Warning: no subject FASTA backup found for the selected database(s)."
                            .to_string(),
                    );
                } else {
                    let mut combined = Vec::new();
                    for source in sources {
                        combined.extend(fs::read(&source).map_err(|error| error.to_string())?);
                        combined.push(b'\n');
                    }
                    if let Some(parent) = Path::new(&out_path).parent() {
                        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
                    }
                    fs::write(&out_path, combined).map_err(|error| error.to_string())?;
                    fasta_written = true;
                    log(format!("[BLAST] Subject FASTA written: {out_path}"));
                }
            }
            for kind in &job.formats {
                if kind == "fasta" && !fasta_written {
                    continue;
                }
                let Some(suffix) = job.suffix_map.get(kind) else {
                    continue;
                };
                outputs.push((kind.clone(), final_path(&job.base_path, None, suffix)));
            }
            primary = outputs
                .iter()
                .find(|(kind, _)| kind == "tabular")
                .or_else(|| outputs.iter().find(|(kind, _)| kind == "xml"))
                .or_else(|| outputs.iter().find(|(kind, _)| kind == "json"))
                .or_else(|| outputs.iter().find(|(kind, _)| kind == "fasta"))
                .map(|(_, path)| path.clone())
                .unwrap_or_default();
            message = format!(
                "Successfully merged BLAST results from {} databases.",
                xml_by_db.len()
            );
        } else {
            for (db_name, source_xml) in &xml_by_db {
                let final_xml = if job.xml_selected {
                    let suffix = job.suffix_map.get("xml").cloned().unwrap_or_default();
                    PathBuf::from(final_path(&job.base_path, Some(db_name), &suffix))
                } else {
                    let safe_name: String = db_name
                        .chars()
                        .map(|character| {
                            if character.is_ascii_alphanumeric()
                                || character == '.'
                                || character == '_'
                                || character == '-'
                            {
                                character
                            } else {
                                '_'
                            }
                        })
                        .collect();
                    job.cache_dir
                        .as_ref()
                        .ok_or_else(|| "output cache directory is missing".to_string())?
                        .join(format!("{safe_name}.xml"))
                };
                if let Some(parent) = final_xml.parent() {
                    fs::create_dir_all(parent).map_err(|error| error.to_string())?;
                }
                fs::copy(source_xml, &final_xml).map_err(|error| error.to_string())?;
                tree_xmls.push(final_xml.to_string_lossy().into_owned());
                if job.formats.iter().any(|kind| kind == "tabular") {
                    let suffix = job.suffix_map.get("tabular").cloned().unwrap_or_default();
                    write_blast_table(
                        &final_xml,
                        &final_path(&job.base_path, Some(db_name), &suffix),
                        sender,
                    )?;
                }
                if job.formats.iter().any(|kind| kind == "json") {
                    let suffix = job.suffix_map.get("json").cloned().unwrap_or_default();
                    write_blast_json(
                        &final_xml,
                        &final_path(&job.base_path, Some(db_name), &suffix),
                        sender,
                    )?;
                }
                let mut fasta_written = false;
                if job.formats.iter().any(|kind| kind == "fasta") {
                    let suffix = job.suffix_map.get("fasta").cloned().unwrap_or_default();
                    let out_path = final_path(&job.base_path, Some(db_name), &suffix);
                    match database_fasta_path(db_name, &job.db_dir) {
                        Some(source) => {
                            if let Some(parent) = Path::new(&out_path).parent() {
                                fs::create_dir_all(parent).map_err(|error| error.to_string())?;
                            }
                            fs::copy(&source, &out_path).map_err(|error| error.to_string())?;
                            fasta_written = true;
                            log(format!(
                                "[BLAST] Subject FASTA written for {db_name}: {out_path}"
                            ));
                        }
                        None => log(format!(
                            "[BLAST] Warning: no subject FASTA backup found for database {db_name}."
                        )),
                    }
                }
                for kind in &job.formats {
                    if kind == "fasta" && !fasta_written {
                        continue;
                    }
                    let Some(suffix) = job.suffix_map.get(kind) else {
                        continue;
                    };
                    outputs.push((
                        format!("{kind}:{db_name}"),
                        final_path(&job.base_path, Some(db_name), suffix),
                    ));
                }
            }
            let first_db = &xml_by_db[0].0;
            primary = ["tabular", "xml", "json", "fasta"]
                .iter()
                .find_map(|kind| {
                    outputs
                        .iter()
                        .find(|(label, _)| label == &format!("{kind}:{first_db}"))
                        .map(|(_, path)| path.clone())
                })
                .unwrap_or_default();
            message = format!(
                "Successfully wrote BLAST results for {} databases.",
                xml_by_db.len()
            );
        }
        let info = BlastInfo {
            xmls: tree_xmls,
            db_names: xml_by_db.iter().map(|(name, _)| name.clone()).collect(),
            db_types: xml_by_db
                .iter()
                .map(|(name, _)| {
                    (
                        name.clone(),
                        db_type_by_name.get(name).cloned().unwrap_or_default(),
                    )
                })
                .collect(),
            primary,
            outputs,
            queries: query_count,
            hits: hit_count,
        };
        Ok((message, info))
    })();

    let _ = fs::remove_dir_all(&job.run_dir);
    if let Some(temp) = &job.query_temp {
        let _ = fs::remove_file(temp);
    }
    match output_result {
        Ok((message, info)) => (true, message, Some(info)),
        Err(error) => {
            log(format!("[BLAST] Output error: {error}"));
            (false, format!("BLAST output failed: {error}"), None)
        }
    }
}

fn start_blast_run(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi) {
    let selected = selected_databases(ui);
    if selected.is_empty() {
        append_log(
            &ui.log_view,
            "Error: Please check at least one database to run BLAST.",
        );
        return;
    }
    let formats = selected_formats(ui);
    if formats.is_empty() {
        append_log(
            &ui.log_view,
            "Error: Select at least one output format (Tabular, XML, JSON or Fasta extract).",
        );
        return;
    }
    let (db_dir, tx, auto_base, old_cache) = {
        let Ok(mut state) = state_rc.try_borrow_mut() else {
            return;
        };
        (
            state.db_dir.clone(),
            state.tx.clone(),
            state.auto_output_base.clone(),
            state.zone_xml_cache.take(),
        )
    };
    if let Some(old_cache) = old_cache {
        if old_cache.is_dir() {
            let _ = fs::remove_dir_all(&old_cache);
        }
    }
    let default_base = default_output_base(ui);
    let split = split_output_text(&ui.output_entry.text(), &auto_base);
    let base_path = if split.base.is_empty() {
        default_base.clone()
    } else if split.state == SuffixState::Directory {
        let name = if default_base.is_empty() {
            "query_blast"
        } else {
            basename_python(&default_base)
        };
        join_path(&split.base, name)
    } else {
        split.base.clone()
    };
    if base_path.is_empty() {
        append_log(&ui.log_view, "Error: Please specify an output file.");
        return;
    }
    let expanded = expanduser_text(&base_path);
    let base_path = python_abspath(Path::new(&expanded))
        .to_string_lossy()
        .into_owned();
    if let Some(parent) = Path::new(&base_path).parent() {
        if let Err(error) = fs::create_dir_all(parent) {
            append_log(
                &ui.log_view,
                &format!("Error: could not create output directory: {error}"),
            );
            return;
        }
    }
    let typed_kind = split.state.kind();
    let suffix_map = output_suffix_map(&formats, &split.suffix, typed_kind);
    let xml_selected = formats.iter().any(|kind| kind == "xml");

    let query_entry = ui.query_file_entry.text().trim().to_string();
    let (query_file, query_temp) = if !query_entry.is_empty() {
        (PathBuf::from(query_entry), None)
    } else {
        let query_text = current_paste_text(ui);
        if query_text.trim().is_empty() {
            append_log(&ui.log_view, "Error: No query input found.");
            return;
        }
        let Ok(temp) = create_temp_file("fa") else {
            append_log(
                &ui.log_view,
                "Error: could not create a temporary query file.",
            );
            return;
        };
        if let Err(error) = fs::write(&temp, query_text.as_bytes()) {
            append_log(
                &ui.log_view,
                &format!("Error: could not write temporary query file: {error}"),
            );
            let _ = fs::remove_file(&temp);
            return;
        }
        (temp.clone(), Some(temp))
    };
    let cache_dir = if xml_selected {
        None
    } else {
        match create_temp_dir("gntools_zone_xml") {
            Ok(directory) => Some(directory),
            Err(error) => {
                append_log(
                    &ui.log_view,
                    &format!("Error: could not create output cache directory: {error}"),
                );
                if let Some(temp) = &query_temp {
                    let _ = fs::remove_file(temp);
                }
                return;
            }
        }
    };
    let run_dir = match create_temp_dir("gntools_zone_run") {
        Ok(directory) => directory,
        Err(error) => {
            append_log(
                &ui.log_view,
                &format!("Error: could not create run directory: {error}"),
            );
            if let Some(cache) = &cache_dir {
                let _ = fs::remove_dir_all(cache);
            }
            if let Some(temp) = &query_temp {
                let _ = fs::remove_file(temp);
            }
            return;
        }
    };
    if let Ok(mut state) = state_rc.try_borrow_mut() {
        state.zone_xml_cache = cache_dir.clone();
    }
    let merge = ui.merge_check.is_active();
    let hits = {
        let text = ui.hits_entry.text().to_string();
        if text.is_empty() {
            "20".to_string()
        } else {
            text
        }
    };
    let evalue = evalue_text(&ui.evalue_entry);
    ui.run_button.set_sensitive(false);
    ui.build_tree_button.set_sensitive(false);
    ui.blast_progress.pulse();
    let job = BlastJob {
        db_dir,
        selected,
        query_file,
        query_temp,
        hits,
        evalue,
        formats,
        xml_selected,
        merge,
        suffix_map,
        base_path,
        run_dir,
        cache_dir,
    };
    thread::spawn(move || {
        let (success, message, info) = run_blast_job(&job, &tx);
        let _ = tx.send(ZoneEvent::BlastDone {
            success,
            message,
            info,
        });
    });
}

struct TreeJob {
    xml_paths: Vec<PathBuf>,
    db_names: Vec<String>,
    db_types: HashMap<String, String>,
    output_file: PathBuf,
    top_n: String,
    db_dir: PathBuf,
    pid: Arc<Mutex<Option<u32>>>,
}

fn tree_work_dir(output_file: &Path) -> PathBuf {
    let directory = output_file.parent().unwrap_or_else(|| Path::new(""));
    let basename = output_file
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default();
    let stem = split_extension(&basename).0;
    directory.join(format!("{stem}_Tree_Workspace"))
}

fn tree_log(sender: &mpsc::Sender<ZoneEvent>, message: String) {
    let _ = sender.send(ZoneEvent::Log(message));
}

fn tree_progress(sender: &mpsc::Sender<ZoneEvent>, fraction: f64, text: &str) {
    let _ = sender.send(ZoneEvent::TreeProgress {
        fraction,
        text: text.to_string(),
    });
}

fn run_tree_job(job: &TreeJob, sender: &mpsc::Sender<ZoneEvent>) -> String {
    let work_dir = tree_work_dir(&job.output_file);
    if let Err(error) = fs::create_dir_all(&work_dir) {
        return format!("[Tree] Pipeline Error: {error}");
    }
    tree_log(
        sender,
        format!("[Tree] Workspace created at: {}", work_dir.display()),
    );

    tree_progress(sender, 0.1, "Extracting IDs from XML...");
    let limit = job
        .top_n
        .trim()
        .parse::<i64>()
        .map(|value| value.max(0) as usize)
        .unwrap_or(5);
    let ids = xml_hit_ids(&job.xml_paths, limit);
    if ids.is_empty() {
        return "[Tree] Error: No subject IDs found in XML output.".to_string();
    }

    tree_progress(sender, 0.15, "Gathering reference sequences...");
    let mut all_fastas: Vec<PathBuf> = Vec::new();
    let mut fasta_type_by_path: HashMap<String, String> = HashMap::new();
    for db_name in &job.db_names {
        let mut db_type = job.db_types.get(db_name).cloned().unwrap_or_default();
        for suffix in [".fasta", ".fa"] {
            let candidate = job.db_dir.join(format!("{db_name}{suffix}"));
            if candidate.is_file() {
                if !all_fastas.contains(&candidate) {
                    all_fastas.push(candidate.clone());
                }
                if db_type.is_empty() {
                    let detected = detect_sequence_type_file(&candidate);
                    db_type = if detected == "prot" {
                        "Protein".to_string()
                    } else {
                        "DNA".to_string()
                    };
                }
                fasta_type_by_path.insert(
                    candidate.to_string_lossy().into_owned(),
                    if db_type.is_empty() {
                        "DNA".to_string()
                    } else {
                        db_type.clone()
                    },
                );
            }
        }
    }
    if all_fastas.is_empty() {
        let mut entries: Vec<PathBuf> = fs::read_dir(&job.db_dir)
            .map(|entries| {
                entries
                    .flatten()
                    .map(|entry| entry.path())
                    .filter(|path| {
                        path.is_file()
                            && path
                                .extension()
                                .map(|extension| extension == "fasta" || extension == "fa")
                                .unwrap_or(false)
                    })
                    .collect()
            })
            .unwrap_or_default();
        entries.sort_by(|left, right| {
            let left_ext = left
                .extension()
                .map(|value| value.to_string_lossy().into_owned())
                .unwrap_or_default();
            let right_ext = right
                .extension()
                .map(|value| value.to_string_lossy().into_owned())
                .unwrap_or_default();
            left_ext.cmp(&right_ext).then_with(|| left.cmp(right))
        });
        for path in entries {
            let detected = detect_sequence_type_file(&path);
            fasta_type_by_path.insert(
                path.to_string_lossy().into_owned(),
                if detected == "prot" {
                    "Protein".to_string()
                } else {
                    "DNA".to_string()
                },
            );
            all_fastas.push(path);
        }
    }
    if all_fastas.is_empty() {
        return "[Tree] Error: No reference FASTA files found in BLAST DB directory.".to_string();
    }

    let combined_fasta = work_dir.join("all_reference.fa");
    let (_written, skipped_duplicates, id_types) =
        match write_unique_reference_fasta(&all_fastas, &combined_fasta, &fasta_type_by_path) {
            Ok(value) => value,
            Err(error) => return format!("[Tree] Pipeline Error: {error}"),
        };
    if skipped_duplicates > 0 {
        tree_log(
            sender,
            format!(
                "[Tree] Skipped {skipped_duplicates} duplicate reference sequence(s) with the same ID."
            ),
        );
    }
    let original_fasta = combined_fasta;

    tree_progress(sender, 0.2, "Extracting Sequences from original FASTA...");
    let fasta_out = work_dir.join("top_sequences.fa");
    let tmp_id_file = work_dir.join("ids.txt");
    if let Err(error) = fs::write(&tmp_id_file, ids.join("\n")) {
        return format!("[Tree] Pipeline Error: {error}");
    }
    let extracted = match extract_fasta_by_ids(&original_fasta, &fasta_out, &ids) {
        Ok(count) => count,
        Err(error) => return format!("[Tree] Sequence extraction failed: {error}"),
    };
    if extracted == 0 {
        let sample_ids = ids.iter().take(5).cloned().collect::<Vec<_>>().join(", ");
        return format!(
            "[Tree] Error: None of the XML subject IDs matched the selected database FASTA. Extracted IDs: {sample_ids}"
        );
    }

    let mut alignment_input = fasta_out;
    let last_types: HashSet<String> = job.db_types.values().cloned().collect();
    let mixed_types = last_types.contains("DNA") && last_types.contains("Protein");
    let is_protein;
    if mixed_types {
        let translated_out = work_dir.join("top_sequences_protein.fa");
        match translate_fasta_to_protein(&alignment_input, &translated_out, &id_types) {
            Ok((translated, unchanged, skipped)) => {
                tree_log(
                    sender,
                    format!(
                        "[Tree] Mixed DNA/Protein databases: translated {translated} DNA subject sequence(s) to protein (six-frame translation, longest ORF); kept {unchanged} protein sequence(s)."
                    ),
                );
                if skipped > 0 {
                    tree_log(
                        sender,
                        format!("[Tree] Skipped {skipped} DNA sequence(s) without a valid ORF."),
                    );
                }
            }
            Err(error) => return format!("[Tree] Pipeline Error: {error}"),
        }
        if fasta_record_count(&translated_out) == 0 {
            return "[Tree] Error: No subject sequences could be translated to protein for tree building."
                .to_string();
        }
        alignment_input = translated_out;
        is_protein = true;
    } else {
        is_protein = detect_sequence_type_file(&original_fasta) == "prot";
    }

    tree_progress(sender, 0.4, "Running MAFFT alignment...");
    let msa_out = work_dir.join("aligned.fa");
    if let Err(error) = align_with_mafft(&alignment_input, &msa_out, is_protein) {
        return format!("[Tree] MAFFT failed:\n{error}");
    }
    if !msa_out.is_file() {
        return "[Tree] MAFFT failed: no alignment output was written.".to_string();
    }

    tree_progress(sender, 0.6, "Running modeltest-ng...");
    let modeltest_base = work_dir.join("modeltest");
    if let Ok(entries) = fs::read_dir(&work_dir) {
        for entry in entries.flatten() {
            let path = entry.path();
            if path
                .file_name()
                .map(|name| name.to_string_lossy().starts_with("modeltest"))
                .unwrap_or(false)
            {
                let _ = fs::remove_file(path);
            }
        }
    }
    let datatype_flag = if is_protein { "aa" } else { "nt" };
    let mut modeltest = Command::new(tool_path("GNTOOLS_ZONE_TREE_TOOL_DIR", "modeltest-ng"));
    modeltest
        .arg("-i")
        .arg(&msa_out)
        .arg("-o")
        .arg(&modeltest_base)
        .arg("-d")
        .arg(datatype_flag)
        .arg("-T")
        .arg("raxml")
        .arg("--force");
    let modeltest_output = match run_captured(&mut modeltest, &job.pid) {
        Ok(output) => {
            let stdout = String::from_utf8_lossy(&output.stdout).into_owned();
            let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
            let combined = if stderr.is_empty() {
                stdout
            } else {
                format!("{stdout}{stderr}")
            };
            if !output.status.success() {
                if combined.contains("MSA has not enough sites") {
                    return "[Tree] ERROR: The MSA has very LOW HOMOLOGY or lacks sufficient informative sites."
                        .to_string();
                }
                return format!("[Tree] modeltest-ng failed:\n{combined}");
            }
            combined
        }
        Err(error) => return format!("[Tree] Pipeline Error: {error}"),
    };
    let _ = modeltest_output;

    let mut modeltest_files: Vec<PathBuf> = fs::read_dir(&work_dir)
        .map(|entries| {
            entries
                .flatten()
                .map(|entry| entry.path())
                .filter(|path| {
                    path.is_file()
                        && path
                            .file_name()
                            .map(|name| name.to_string_lossy().starts_with("modeltest"))
                            .unwrap_or(false)
                })
                .collect()
        })
        .unwrap_or_default();
    modeltest_files.sort();
    let actual_out_file = modeltest_files.into_iter().find(|path| {
        let name = path
            .file_name()
            .map(|value| value.to_string_lossy().into_owned())
            .unwrap_or_default();
        path.extension()
            .map(|value| value == "out")
            .unwrap_or(false)
            || name.ends_with(".out.out")
    });
    let Some(actual_out_file) = actual_out_file else {
        return format!(
            "[Tree] Error: Could not find any modeltest output file in {}.",
            work_dir.display()
        );
    };
    let mut best_model: Option<String> = None;
    let mut top_models_text = String::new();
    match fs::read_to_string(&actual_out_file) {
        Ok(content) => {
            let lines: Vec<&str> = content.lines().collect();
            let find_after = |header: &str| -> Option<String> {
                let index = lines.iter().position(|line| line.contains(header))?;
                for offset in 1..6 {
                    if let Some(line) = lines.get(index + offset) {
                        if line.contains("Model:") {
                            return Some(line.split(':').nth(1).unwrap_or("").trim().to_string());
                        }
                    }
                }
                None
            };
            best_model = find_after("Best model according to BIC");
            if best_model.is_none() {
                best_model = find_after("Best model according to AIC");
            }
            let mut top_models: Vec<String> = Vec::new();
            if let Some(index) = lines.iter().position(|line| {
                line.contains("AIC       model") || line.contains("BIC       model")
            }) {
                for offset in 2..5 {
                    if let Some(line) = lines.get(index + offset) {
                        top_models.push(line.trim().to_string());
                    }
                }
            }
            if !top_models.is_empty() {
                top_models_text =
                    format!("Top 3 Models from modeltest-ng:\n{}", top_models.join("\n"));
            }
        }
        Err(error) => tree_log(sender, format!("[Tree] Parse error: {error}")),
    }
    let Some(best_model) = best_model else {
        return format!(
            "[Tree] Error: Failed to find the best model. Please check {}.",
            actual_out_file
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
        );
    };
    tree_log(
        sender,
        format!("[Tree] Selected Model for RAxML: {best_model}"),
    );
    if !top_models_text.is_empty() {
        if let Err(error) = fs::write(work_dir.join("top_models.txt"), top_models_text.as_bytes()) {
            return format!("[Tree] Pipeline Error: {error}");
        }
        tree_log(sender, top_models_text.clone());
        let _ = sender.send(ZoneEvent::ResultSet(top_models_text));
    }

    tree_progress(
        sender,
        0.85,
        &format!("Running raxml-ng (Model: {best_model})..."),
    );
    let tree_prefix = work_dir.join("output_tree");
    let data_type_flag = if is_protein { "AA" } else { "DNA" };
    if let Ok(entries) = fs::read_dir(&work_dir) {
        for entry in entries.flatten() {
            let path = entry.path();
            if path
                .file_name()
                .map(|name| name.to_string_lossy().starts_with("output_tree.raxml."))
                .unwrap_or(false)
            {
                let _ = fs::remove_file(path);
            }
        }
    }
    let mut raxml = Command::new(tool_path("GNTOOLS_ZONE_TREE_TOOL_DIR", "raxml-ng"));
    raxml
        .arg("--all")
        .arg("--msa")
        .arg(&msa_out)
        .arg("--model")
        .arg(&best_model)
        .arg("--data-type")
        .arg(data_type_flag)
        .arg("--prefix")
        .arg(&tree_prefix)
        .arg("--threads")
        .arg("2")
        .arg("--force")
        .arg("perf")
        .arg("--redo")
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = match raxml.spawn() {
        Ok(child) => child,
        Err(error) => return format!("[Tree] Pipeline Error: {error}"),
    };
    *job.pid
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(child.id());
    let (line_sender, line_receiver) = mpsc::channel::<String>();
    let mut readers = Vec::new();
    if let Some(stdout) = child.stdout.take() {
        let line_sender = line_sender.clone();
        readers.push(thread::spawn(move || {
            for line in BufReader::new(stdout).lines() {
                let Ok(line) = line else {
                    break;
                };
                if line_sender.send(line).is_err() {
                    break;
                }
            }
        }));
    }
    if let Some(stderr) = child.stderr.take() {
        let line_sender = line_sender.clone();
        readers.push(thread::spawn(move || {
            for line in BufReader::new(stderr).lines() {
                let Ok(line) = line else {
                    break;
                };
                if line_sender.send(line).is_err() {
                    break;
                }
            }
        }));
    }
    drop(line_sender);
    while let Ok(line) = line_receiver.recv() {
        let clean = strip_ansi(&line);
        let clean = clean.trim();
        if clean.is_empty() {
            continue;
        }
        tree_log(sender, format!("[RAxML] {clean}"));
        if let Some((current, total)) = bootstrap_counts(clean) {
            let progress = if total > 0 {
                current as f64 / total as f64
            } else {
                0.0
            };
            tree_progress(
                sender,
                0.85 + progress * 0.10,
                &format!("Bootstrap: {current}/{total}"),
            );
        } else if clean.contains("ML search") || clean.contains("Starting ML tree") {
            tree_progress(sender, 0.95, "Searching for the best ML tree...");
        }
    }
    let status = child.wait();
    for reader in readers {
        let _ = reader.join();
    }
    *job.pid
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner()) = None;
    match status {
        Ok(status) if status.success() => {}
        Ok(_) => {
            let _ = sender.send(ZoneEvent::ResultAppend(
                "[RAxML] Error occurred. Please check the 'Log' tab for details.".to_string(),
            ));
            return "[Tree] raxml-ng failed. Please check the 'Log' tab for the full error log."
                .to_string();
        }
        Err(error) => return format!("[Tree] Pipeline Error: {error}"),
    }

    tree_progress(sender, 1.0, "Done");
    let final_msg = format!(
        "\n[Tree] ==================================================\n[Tree] SUCCESS! Phylogenetic tree built successfully.\n[Tree] Best Model Used: {best_model}\n[Tree] Result Prefix: {}\n[Tree] All result files are saved in: {}\n[Tree] ==================================================\n",
        tree_prefix.display(),
        work_dir.display()
    );
    if let Err(error) = fs::write(
        work_dir.join("final_model.txt"),
        format!("Best Model Selected: {best_model}\n"),
    ) {
        return format!("[Tree] Pipeline Error: {error}");
    }
    tree_log(sender, final_msg.clone());
    let _ = sender.send(ZoneEvent::ResultSet(final_msg.trim().to_string()));
    "[Tree] Done.".to_string()
}

fn start_tree_run(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi) {
    let (mut xml_paths, db_names, db_types, tx, pid) = {
        let Ok(state) = state_rc.try_borrow() else {
            return;
        };
        (
            state
                .last_blast_xmls
                .iter()
                .filter(|path| !path.is_empty() && Path::new(path).exists())
                .map(PathBuf::from)
                .collect::<Vec<_>>(),
            state.last_blast_db_names.clone(),
            state.last_blast_db_types.clone(),
            state.tx.clone(),
            ui.tree_pid.clone(),
        )
    };
    if xml_paths.is_empty() {
        let candidate = ui.output_entry.text().trim().to_string();
        if candidate.to_ascii_lowercase().ends_with(".xml") && Path::new(&candidate).exists() {
            xml_paths = vec![PathBuf::from(candidate)];
        }
    }
    if xml_paths.is_empty() {
        append_log(
            &ui.log_view,
            "[Tree] Error: No BLAST XML result found. Run BLAST first.",
        );
        return;
    }
    let output_file = {
        let state = state_rc.borrow();
        if state.last_blast_primary.is_empty() {
            xml_paths[0].clone()
        } else {
            PathBuf::from(&state.last_blast_primary)
        }
    };
    let top_n = {
        let text = ui.tree_top_entry.text().to_string();
        if text.is_empty() {
            "5".to_string()
        } else {
            text
        }
    };
    ui.build_tree_button.set_sensitive(false);
    ui.run_button.set_sensitive(false);
    ui.stop_tree_button.set_sensitive(true);
    ui.tree_progress.set_fraction(0.0);
    ui.tree_step_label.set_text("Initializing...");
    if let Ok(mut state) = state_rc.try_borrow_mut() {
        state.current_tree_path = None;
    }
    ui.visualize_button.set_sensitive(false);
    let job = TreeJob {
        xml_paths,
        db_names,
        db_types,
        output_file,
        top_n,
        db_dir: {
            let state = state_rc.borrow();
            state.db_dir.clone()
        },
        pid,
    };
    thread::spawn(move || {
        let message = run_tree_job(&job, &tx);
        let support = tree_work_dir(&job.output_file).join("output_tree.raxml.support");
        let support_path = if support.is_file() {
            Some(support.to_string_lossy().into_owned())
        } else {
            None
        };
        let _ = tx.send(ZoneEvent::TreeDone {
            message,
            support_path,
        });
    });
}

fn stop_pid(pid_slot: &Arc<Mutex<Option<u32>>>, log: &gtk::TextView, message: &str) {
    let pid = *pid_slot
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    if let Some(pid) = pid {
        append_log(log, message);
        let _ = Command::new("kill")
            .arg("-TERM")
            .arg(pid.to_string())
            .status();
    } else {
        append_log(
            log,
            "[Stop] No external process is running; sequence extraction and MAFFT alignment run in-process and cannot be stopped.",
        );
    }
}

fn open_file_with_default_app(path: &str) {
    let result = if cfg!(target_os = "windows") {
        Command::new("cmd")
            .args(["/C", "start", ""])
            .arg(path)
            .spawn()
    } else if cfg!(target_os = "macos") {
        Command::new("open").arg(path).spawn()
    } else {
        Command::new("xdg-open").arg(path).spawn()
    };
    if let Err(error) = result {
        eprintln!("Failed to open file: {error}");
    }
}

fn bind_entry_chooser(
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

fn handle_zone_event(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi, event: ZoneEvent) {
    match event {
        ZoneEvent::Log(message) => append_log(&ui.log_view, &message),
        ZoneEvent::ResultSet(text) => set_result(&ui.result_view, &text),
        ZoneEvent::ResultAppend(text) => append_result(&ui.result_view, &text),
        ZoneEvent::TreeProgress { fraction, text } => {
            ui.tree_progress.set_fraction(fraction);
            ui.tree_step_label.set_text(&text);
        }
        ZoneEvent::BlastDone {
            success,
            message,
            info,
        } => {
            ui.run_button.set_sensitive(true);
            ui.build_tree_button.set_sensitive(true);
            ui.stop_blast_button.set_sensitive(false);
            ui.blast_progress.set_fraction(0.0);
            append_log(&ui.log_view, &message);
            if success {
                if let Some(info) = info {
                    let Ok(mut state) = state_rc.try_borrow_mut() else {
                        return;
                    };
                    state.last_blast_xmls = info.xmls.clone();
                    state.last_blast_db_names = info.db_names.clone();
                    state.last_blast_db_types = info.db_types.clone();
                    state.last_blast_primary = info.primary.clone();
                    update_tree_tooltip(&state, ui);
                    append_log(
                        &ui.log_view,
                        &format!(
                            "[BLAST] Query sequences: {}, Hits: {}",
                            info.queries, info.hits
                        ),
                    );
                    for (label, path) in &info.outputs {
                        append_log(&ui.log_view, &format!("[BLAST] {label}: {path}"));
                    }
                    if !info.primary.is_empty() {
                        set_result(
                            &ui.result_view,
                            &head_lines(Path::new(&info.primary), RESULT_PREVIEW_LINES),
                        );
                    }
                }
            }
        }
        ZoneEvent::TreeDone {
            message,
            support_path,
        } => {
            ui.build_tree_button.set_sensitive(true);
            ui.run_button.set_sensitive(true);
            ui.stop_tree_button.set_sensitive(false);
            append_log(&ui.log_view, &message);
            match support_path {
                Some(path) => {
                    if let Ok(mut state) = state_rc.try_borrow_mut() {
                        state.current_tree_path = Some(path.clone());
                    }
                    ui.visualize_button.set_sensitive(true);
                    append_log(
                        &ui.log_view,
                        &format!("[Tree] Unlocked Visualize button. Tree ready: {path}"),
                    );
                }
                None => append_log(
                    &ui.log_view,
                    "[Tree] Warning: Tree file (.raxml.support) not found. Could not unlock visualize button.",
                ),
            }
        }
        ZoneEvent::DbBuildDone {
            success,
            output,
            db_name,
        } => {
            append_log(&ui.log_view, &output);
            if success {
                append_log(
                    &ui.log_view,
                    &format!("Database '{db_name}' created successfully."),
                );
                if let Ok(mut state) = state_rc.try_borrow_mut() {
                    refresh_databases(&mut state, ui);
                }
            }
        }
        ZoneEvent::VisualizeDone(result) => match result {
            Ok(path) => {
                append_log(
                    &ui.log_view,
                    &format!("[Visualize] SUCCESS! Image saved to: {path}"),
                );
                append_result(
                    &ui.result_view,
                    &format!("Tree visualization generated successfully!\nSaved to: {path}"),
                );
                append_log(
                    &ui.log_view,
                    "[Visualize] Opening image in the default viewer...",
                );
                ui.visualize_button.set_sensitive(true);
                open_file_with_default_app(&path);
            }
            Err(error) => {
                append_log(&ui.log_view, &format!("[Visualize] Error: {error}"));
                ui.visualize_button.set_sensitive(true);
            }
        },
    }
}

fn drain_zone_events(state_rc: &Rc<RefCell<ZoneState>>, ui: &ZoneUi) {
    loop {
        let event = {
            let Ok(state) = state_rc.try_borrow() else {
                break;
            };
            state.rx.try_recv().ok()
        };
        let Some(event) = event else {
            break;
        };
        handle_zone_event(state_rc, ui, event);
    }
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let page_root = widget::<gtk::Widget>(builder, "page_root")?;
    let db_treeview = widget::<gtk::TreeView>(builder, "db_treeview")?;
    let db_add_button = widget::<gtk::Button>(builder, "db_add_btn")?;
    let db_remove_button = widget::<gtk::Button>(builder, "db_remove_btn")?;
    let db_new_group_button = widget::<gtk::Button>(builder, "db_new_group_btn")?;
    let query_file_entry = widget::<gtk::Entry>(builder, "query_file_entry")?;
    let query_file_button = widget::<gtk::Button>(builder, "query_file_btn")?;
    let query_paste_view = widget::<gtk::TextView>(builder, "query_paste_textview")?;
    let blast_type_label = widget::<gtk::Label>(builder, "blast_type_label")?;
    let hits_entry = widget::<gtk::Entry>(builder, "hits_entry")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let outfmt_tabular_check = widget::<gtk::CheckButton>(builder, "outfmt_tabular_check")?;
    let outfmt_xml_check = widget::<gtk::CheckButton>(builder, "outfmt_xml_check")?;
    let outfmt_json_check = widget::<gtk::CheckButton>(builder, "outfmt_json_check")?;
    let fasta_extract_check = widget::<gtk::CheckButton>(builder, "fasta_extract_check")?;
    let merge_check = widget::<gtk::CheckButton>(builder, "merge_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_button = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let output_temp_button = widget::<gtk::Button>(builder, "output_temp_btn")?;
    let output_suffix_label = widget::<gtk::Label>(builder, "output_suffix_label")?;
    let output_db_suffix_label = widget::<gtk::Label>(builder, "output_db_suffix_label")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let stop_blast_button = widget::<gtk::Button>(builder, "stop_blast_button")?;
    let blast_progress = widget::<gtk::ProgressBar>(builder, "blast_progress_bar")?;
    let build_tree_button = widget::<gtk::Button>(builder, "build_tree_btn")?;
    let stop_tree_button = widget::<gtk::Button>(builder, "stop_tree_button")?;
    let tree_progress = widget::<gtk::ProgressBar>(builder, "tree_progress_bar")?;
    let tree_top_entry = widget::<gtk::Entry>(builder, "tree_top_entry")?;
    let tree_step_label = widget::<gtk::Label>(builder, "tree_step_label")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;
    let visualize_button = widget::<gtk::Button>(builder, "visualize_tree_button")?;

    apply_blast_defaults(Some(&evalue_entry), Some(&hits_entry), None);
    let db_store = gtk::TreeStore::new(&[
        glib::Type::BOOL,
        glib::Type::STRING,
        glib::Type::STRING,
        glib::Type::STRING,
        glib::Type::STRING,
        glib::Type::STRING,
    ]);
    let ui = ZoneUi {
        window: window.clone(),
        page_root,
        db_treeview,
        db_store,
        db_add_button,
        db_remove_button,
        db_new_group_button,
        query_file_entry,
        query_file_button,
        query_paste_view,
        blast_type_label,
        hits_entry,
        evalue_entry,
        outfmt_tabular_check,
        outfmt_xml_check,
        outfmt_json_check,
        fasta_extract_check,
        merge_check,
        output_entry,
        output_browse_button,
        output_temp_button,
        output_suffix_label,
        output_db_suffix_label,
        run_button,
        stop_blast_button,
        blast_progress,
        build_tree_button,
        stop_tree_button,
        tree_progress,
        tree_top_entry,
        tree_step_label,
        result_view,
        log_view,
        visualize_button,
        context_popover: Rc::new(RefCell::new(None)),
        tree_pid: Arc::new(Mutex::new(None)),
    };
    let db_dir = blast_db_dir();
    let _ = fs::create_dir_all(&db_dir);
    let (tx, rx) = mpsc::channel();
    let state_rc = Rc::new(RefCell::new(ZoneState {
        db_groups: load_db_groups(&db_dir),
        db_dir,
        auto_output_base: String::new(),
        updating_output: false,
        last_blast_xmls: Vec::new(),
        last_blast_db_names: Vec::new(),
        last_blast_db_types: HashMap::new(),
        last_blast_primary: String::new(),
        zone_xml_cache: None,
        current_tree_path: None,
        tx,
        rx,
    }));
    ui.visualize_button.set_sensitive(false);
    ui.stop_blast_button.set_sensitive(false);
    ui.stop_blast_button.set_tooltip_text(Some(
        "BLAST searches run in-process with LOSAT and cannot be stopped.",
    ));
    ui.stop_tree_button.set_tooltip_text(Some(
        "Stops the external Modeltest-NG or RAxML-NG stage; sequence extraction and MAFFT alignment run in-process and cannot be stopped.",
    ));
    bind_entry_chooser(
        &ui.query_file_button,
        &ui.query_file_entry,
        window,
        false,
        "Select Query FASTA",
    );
    bind_entry_chooser(
        &ui.output_browse_button,
        &ui.output_entry,
        window,
        true,
        "Save Blast Result",
    );
    setup_db_treeview(&ui, &state_rc);
    {
        let state = state_rc.clone();
        let ui_for_add = ui.clone();
        ui.db_add_button
            .connect_clicked(move |_| open_new_database_chooser(&state, &ui_for_add));
    }
    {
        let state = state_rc.clone();
        let ui_for_remove = ui.clone();
        ui.db_remove_button
            .connect_clicked(move |_| on_remove_selected_database(&state, &ui_for_remove));
    }
    {
        let state = state_rc.clone();
        let ui_for_group = ui.clone();
        ui.db_new_group_button
            .connect_clicked(move |_| prompt_new_group(&state, &ui_for_group));
    }
    {
        let state = state_rc.clone();
        let ui_for_changed = ui.clone();
        ui.query_file_entry.connect_changed(move |_| {
            update_mode_label(&ui_for_changed);
            if let Ok(mut state) = state.try_borrow_mut() {
                update_output_ui(&mut state, &ui_for_changed);
            }
        });
    }
    {
        let state = state_rc.clone();
        let ui_for_changed = ui.clone();
        ui.query_paste_view.buffer().connect_changed(move |_| {
            update_mode_label(&ui_for_changed);
            if let Ok(mut state) = state.try_borrow_mut() {
                update_output_ui(&mut state, &ui_for_changed);
            }
        });
    }
    {
        let state = state_rc.clone();
        let ui_for_changed = ui.clone();
        ui.output_entry.connect_changed(move |_| {
            let Ok(mut state) = state.try_borrow_mut() else {
                return;
            };
            if state.updating_output {
                return;
            }
            state.auto_output_base.clear();
            update_suffix_preview(&state, &ui_for_changed);
        });
    }
    for check in [
        &ui.merge_check,
        &ui.outfmt_tabular_check,
        &ui.outfmt_xml_check,
        &ui.outfmt_json_check,
        &ui.fasta_extract_check,
    ] {
        let state = state_rc.clone();
        let ui_for_toggle = ui.clone();
        check.connect_toggled(move |_| {
            if let Ok(mut state) = state.try_borrow_mut() {
                update_output_ui(&mut state, &ui_for_toggle);
            }
        });
    }
    {
        let state = state_rc.clone();
        let ui_for_run = ui.clone();
        ui.run_button
            .connect_clicked(move |_| start_blast_run(&state, &ui_for_run));
    }
    {
        let state = state_rc.clone();
        let ui_for_tree = ui.clone();
        ui.build_tree_button
            .connect_clicked(move |_| start_tree_run(&state, &ui_for_tree));
    }
    {
        let pid = ui.tree_pid.clone();
        let log = ui.log_view.clone();
        ui.stop_tree_button.connect_clicked(move |_| {
            stop_pid(&pid, &log, "[Stop] Terminating Tree pipeline...");
        });
    }
    {
        let ui_for_temp = ui.clone();
        ui.output_temp_button
            .connect_clicked(move |_| match create_temp_file("tsv") {
                Ok(path) => ui_for_temp.output_entry.set_text(&path.to_string_lossy()),
                Err(error) => append_log(
                    &ui_for_temp.log_view,
                    &format!("Error: could not create temporary output: {error}"),
                ),
            });
    }
    {
        let state = state_rc.clone();
        let ui_for_visualize = ui.clone();
        ui.visualize_button.connect_clicked(move |_| {
            let tree_path = {
                let Ok(state) = state.try_borrow() else {
                    return;
                };
                state.current_tree_path.clone()
            };
            let Some(tree_path) = tree_path else {
                append_log(
                    &ui_for_visualize.log_view,
                    "[Visualize] Error: Tree file not found. Please build the tree first.",
                );
                return;
            };
            if !Path::new(&tree_path).exists() {
                append_log(
                    &ui_for_visualize.log_view,
                    "[Visualize] Error: Tree file not found. Please build the tree first.",
                );
                return;
            }
            ui_for_visualize.visualize_button.set_sensitive(false);
            append_log(
                &ui_for_visualize.log_view,
                &format!("[Visualize] Generating tree visualization from: {tree_path}..."),
            );
            let sender = {
                let Ok(state) = state.try_borrow() else {
                    return;
                };
                state.tx.clone()
            };
            thread::spawn(move || {
                let result = draw_blast_tree(Path::new(&tree_path), None)
                    .map(|path| path.to_string_lossy().into_owned());
                let _ = sender.send(ZoneEvent::VisualizeDone(result));
            });
        });
    }
    {
        let mut state = state_rc
            .try_borrow_mut()
            .map_err(|_| "Blast Zone state is busy".to_string())?;
        refresh_databases(&mut state, &ui);
    }
    let state_for_poll = state_rc.clone();
    let ui_for_poll = ui.clone();
    glib::timeout_add_local(Duration::from_millis(50), move || {
        drain_zone_events(&state_for_poll, &ui_for_poll);
        glib::ControlFlow::Continue
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mmft_extracts_requested_sequences_in_input_order() {
        let work = create_temp_dir("zone_mmft").unwrap();
        let input = work.join("all.fa");
        let output = work.join("selected.fa");
        fs::write(
            &input,
            ">a first\nACGT\nAC\n>b second\nTTTT\n>c third\nGGGG\n",
        )
        .unwrap();
        let ids = vec!["a".to_string(), "c".to_string(), "missing".to_string()];
        let count = extract_fasta_by_ids(&input, &output, &ids).unwrap();
        assert_eq!(count, 2);
        assert_eq!(fasta_record_count(&output), 2);
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            ">a first\nACGTAC\n>c third\nGGGG\n"
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn mafft_rs_aligns_dna_and_protein_to_fasta() {
        let work = create_temp_dir("zone_mafft").unwrap();
        let input = work.join("input.fa");
        let output = work.join("aligned.fa");
        fs::write(&input, ">a\nACGTACGT\n>b\nACGTTACGT\n").unwrap();
        align_with_mafft(&input, &output, false).unwrap();
        assert!(output.is_file());
        let text = fs::read_to_string(&output).unwrap();
        assert!(text.contains(">a"), "{text}");
        assert!(text.contains(">b"), "{text}");
        assert!(text.contains('-'), "{text}");
        let mut reader = mmft::open(&output).unwrap();
        let mut lengths = Vec::new();
        while let Some(record) = reader.next().unwrap() {
            lengths.push(record.seq_len());
        }
        assert_eq!(lengths.len(), 2);
        assert_eq!(lengths[0], lengths[1]);
        assert!(lengths[0] >= 9);

        let protein_input = work.join("protein.fa");
        let protein_output = work.join("protein_aligned.fa");
        fs::write(&protein_input, ">p1\nMKTAYIAK\n>p2\nMKTAYIAKQ\n").unwrap();
        align_with_mafft(&protein_input, &protein_output, true).unwrap();
        let mut reader = mmft::open(&protein_output).unwrap();
        let mut protein_lengths = Vec::new();
        while let Some(record) = reader.next().unwrap() {
            protein_lengths.push(record.seq_len());
        }
        assert_eq!(protein_lengths.len(), 2);
        assert_eq!(protein_lengths[0], protein_lengths[1]);
        assert!(protein_lengths[0] >= 9);
        let _ = fs::remove_dir_all(work);
    }

    fn tool_available(name: &str) -> bool {
        Command::new(name)
            .arg("--version")
            .output()
            .map(|output| output.status.success())
            .unwrap_or(false)
    }

    fn synthetic_tree_fastas(length: usize, records: usize) -> (String, String) {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut ancestor = Vec::with_capacity(length);
        for _ in 0..length {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ancestor.push(bases[((state >> 33) & 3) as usize]);
        }
        let mut database = String::new();
        for record in 0..records {
            let mut sequence = ancestor.clone();
            for (index, base) in sequence.iter_mut().enumerate() {
                if (index * 7 + record * 13 + 3) % 29 == 0 {
                    let current = bases.iter().position(|value| *value == *base).unwrap();
                    *base = bases[(current + 1 + record) % 4];
                }
            }
            database.push_str(&format!(">ref{}\n", record + 1));
            for chunk in sequence.chunks(60) {
                database.push_str(&String::from_utf8_lossy(chunk));
                database.push('\n');
            }
        }
        let query = format!(
            ">query1\n{}\n",
            ancestor
                .chunks(60)
                .map(|chunk| String::from_utf8_lossy(chunk).into_owned())
                .collect::<Vec<_>>()
                .join("\n")
        );
        (database, query)
    }

    fn channel_logs(receiver: &mpsc::Receiver<ZoneEvent>) -> String {
        let mut lines = Vec::new();
        while let Ok(event) = receiver.try_recv() {
            match event {
                ZoneEvent::Log(text)
                | ZoneEvent::ResultSet(text)
                | ZoneEvent::ResultAppend(text) => lines.push(text),
                ZoneEvent::TreeProgress { fraction, text } => {
                    lines.push(format!("[{fraction:.2}] {text}"))
                }
                _ => {}
            }
        }
        lines.join("\n")
    }

    #[test]
    #[ignore = "requires modeltest-ng and raxml-ng on PATH"]
    fn live_tree_pipeline_uses_mmft_mafft_modeltest_raxml() {
        for tool in ["modeltest-ng", "raxml-ng"] {
            if !tool_available(tool) {
                eprintln!("skipping live tree pipeline test: {tool} is not available");
                return;
            }
        }
        let work = create_temp_dir("zone_live_tree").unwrap();
        let db_dir = work.join("dbs");
        fs::create_dir_all(&db_dir).unwrap();
        let (database, query) = synthetic_tree_fastas(600, 6);
        let db_input = work.join("tree_db.fasta");
        fs::write(&db_input, database).unwrap();
        let query_file = work.join("query.fa");
        fs::write(&query_file, query).unwrap();
        let (success, output) = crate::pages::blast_zone_core::build_blast_database(
            &db_input,
            "tree_db",
            &db_dir,
            &mut |_| {},
        );
        assert!(success, "database build failed: {output}");

        let (blast_tx, blast_rx) = mpsc::channel();
        let base_path = work.join("query_blast").to_string_lossy().into_owned();
        let blast_job = BlastJob {
            db_dir: db_dir.clone(),
            selected: vec![("tree_db".to_string(), "DNA".to_string())],
            query_file,
            query_temp: None,
            hits: "500".to_string(),
            evalue: "1e-5".to_string(),
            formats: vec!["xml".to_string()],
            xml_selected: true,
            merge: true,
            suffix_map: HashMap::from([("xml".to_string(), ".xml".to_string())]),
            base_path,
            run_dir: create_temp_dir("zone_live_blast").unwrap(),
            cache_dir: None,
        };
        let (success, message, info) = run_blast_job(&blast_job, &blast_tx);
        drop(blast_tx);
        let blast_logs = channel_logs(&blast_rx);
        assert!(success, "BLAST failed: {message}\n{blast_logs}");
        let info = info.expect("BLAST returned no information");
        assert!(
            info.hits >= 6,
            "expected at least 6 hits, got {}\n{blast_logs}",
            info.hits
        );
        let output_file = PathBuf::from(&info.primary);
        assert!(output_file.is_file(), "BLAST XML output missing");

        let (tree_tx, tree_rx) = mpsc::channel();
        let tree_job = TreeJob {
            xml_paths: info.xmls.iter().map(PathBuf::from).collect(),
            db_names: info.db_names.clone(),
            db_types: info.db_types.clone(),
            output_file: output_file.clone(),
            top_n: "6".to_string(),
            db_dir: db_dir.clone(),
            pid: Arc::new(Mutex::new(None)),
        };
        let started = std::time::Instant::now();
        let message = run_tree_job(&tree_job, &tree_tx);
        drop(tree_tx);
        let tree_logs = channel_logs(&tree_rx);
        let elapsed = started.elapsed();
        assert_eq!(
            message, "[Tree] Done.",
            "tree pipeline failed after {elapsed:?}:\n{tree_logs}"
        );
        let workspace = tree_work_dir(&output_file);
        assert!(workspace.join("top_sequences.fa").is_file());
        assert!(workspace.join("aligned.fa").is_file());
        let support = workspace.join("output_tree.raxml.support");
        assert!(support.is_file(), "support tree missing");
        let tree = fs::read_to_string(&support).unwrap();
        for index in 1..=6 {
            assert!(
                tree.contains(&format!("ref{index}")),
                "missing ref{index} in support tree: {tree}"
            );
        }
        assert!(workspace.join("final_model.txt").is_file());
        eprintln!("live tree pipeline finished in {elapsed:?}:\n{tree_logs}");
        let _ = fs::remove_dir_all(work);
    }
}

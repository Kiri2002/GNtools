use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::simple_tree_view::{Tree, parse_newick};

const PREFIX: &str = "[SubTree]";

#[derive(Debug, Clone)]
pub(crate) struct SubTreeStats {
    pub out_path: String,
    pub leaves: usize,
    pub newick: String,
}

fn read_names(path: &Path) -> Result<Vec<String>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let mut names = Vec::new();
    for line in normalized.lines() {
        let name = line.trim();
        if !name.is_empty() {
            names.push(name.to_string());
        }
    }
    if names.is_empty() {
        return Err("The taxon list is empty.".to_string());
    }
    Ok(names)
}

fn matches(leaf_name: Option<&str>, names: &[String], contain: bool) -> bool {
    let Some(leaf_name) = leaf_name else {
        return false;
    };
    if leaf_name.is_empty() {
        return false;
    }
    if contain {
        names.iter().any(|name| leaf_name.contains(name))
    } else {
        names.iter().any(|name| name == leaf_name)
    }
}

fn prune(node: &mut Tree, names: &[String], contain: bool) -> bool {
    if node.children.is_empty() {
        return matches(node.name.as_deref(), names, contain);
    }
    node.children
        .retain_mut(|child| prune(child, names, contain));
    !node.children.is_empty()
}

fn collapse(node: &mut Tree) {
    loop {
        if node.children.is_empty() {
            return;
        }
        for child in &mut node.children {
            collapse(child);
        }
        if node.children.len() != 1 {
            return;
        }
        let child = node.children[0].clone();
        let merged_length = match (node.branch_length, child.branch_length) {
            (Some(parent), Some(child)) => Some(parent + child),
            (Some(parent), None) => Some(parent),
            (None, child) => child,
        };
        node.children = child.children;
        node.name = child.name;
        node.confidence = child.confidence;
        node.branch_length = merged_length;
        if node.children.is_empty() {
            return;
        }
    }
}

fn strip_trailing_zeros(text: &str) -> String {
    if !text.contains('.') {
        return text.to_string();
    }
    text.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// Format one branch length like Python's ``f"{value:g}"``.
fn format_general(value: f64) -> String {
    if value.is_nan() {
        return "nan".to_string();
    }
    if value.is_infinite() {
        return if value.is_sign_negative() {
            "-inf".to_string()
        } else {
            "inf".to_string()
        };
    }
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0".to_string()
        } else {
            "0".to_string()
        };
    }
    let negative = value.is_sign_negative();
    let magnitude = value.abs();
    let raw = format!("{magnitude:.5e}");
    let (mantissa, exponent_text) = raw.split_once('e').unwrap_or((raw.as_str(), "0"));
    let exponent = exponent_text.parse::<i32>().unwrap_or(0);
    let use_scientific = exponent < -4 || exponent >= 6;
    let body = if use_scientific {
        let mantissa = strip_trailing_zeros(mantissa);
        format!("{mantissa}e{exponent:+03}")
    } else {
        let fixed_precision = (6 - 1 - exponent).max(0) as usize;
        strip_trailing_zeros(&format!("{magnitude:.fixed_precision$}"))
    };
    if negative { format!("-{body}") } else { body }
}

fn format_length(value: Option<f64>) -> String {
    value.map(format_general).unwrap_or_default()
}

fn to_newick(node: &Tree, is_root: bool) -> String {
    let mut text = if node.children.is_empty() {
        node.name.clone().unwrap_or_default()
    } else {
        let children: Vec<String> = node
            .children
            .iter()
            .map(|child| to_newick(child, false))
            .collect();
        let mut text = format!("({})", children.join(","));
        if let Some(name) = node.name.as_ref() {
            if !name.is_empty() {
                text.push_str(name);
            }
        }
        text
    };
    if !is_root {
        if let Some(length) = node.branch_length {
            text.push(':');
            text.push_str(&format_length(Some(length)));
        }
    }
    text
}

pub(crate) fn newick_subtree(
    tree_path: &Path,
    names_path: &Path,
    out_path: &Path,
    contain: bool,
    log: &mut dyn FnMut(&str),
) -> Result<SubTreeStats, String> {
    if !tree_path.is_file() {
        return Err(format!("Newick file not found: {}", tree_path.display()));
    }
    if !names_path.is_file() {
        return Err(format!("Taxon list not found: {}", names_path.display()));
    }
    let bytes =
        fs::read(tree_path).map_err(|error| format!("Could not parse the Newick tree: {error}"))?;
    let text = String::from_utf8_lossy(&bytes);
    let mut tree =
        parse_newick(&text).map_err(|error| format!("Could not parse the Newick tree: {error}"))?;
    let names = read_names(names_path)?;
    if !prune(&mut tree, &names, contain) {
        return Err("None of the requested taxa occur in the input tree.".to_string());
    }
    collapse(&mut tree);
    let newick = format!("{};", to_newick(&tree, true));
    fs::write(out_path, format!("{newick}\n")).map_err(|error| error.to_string())?;
    let leaves = tree.leaf_count();
    let stats = SubTreeStats {
        out_path: out_path.to_string_lossy().into_owned(),
        leaves,
        newick,
    };
    log(&format!("{PREFIX} Kept {leaves} taxon/taxa"));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(tree: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            tree.parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("SubTree.nwk")
    } else {
        PathBuf::from(output)
    };
    let lower = path.to_string_lossy().to_ascii_lowercase();
    if !(lower.ends_with(".nwk")
        || lower.ends_with(".newick")
        || lower.ends_with(".tree")
        || lower.ends_with(".txt"))
    {
        let mut value = path.into_os_string();
        value.push(".nwk");
        path = PathBuf::from(value);
    }
    path
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Newick SubTree page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let tree_entry = widget::<gtk::Entry>(builder, "tree_entry")?;
    let tree_button = widget::<gtk::Button>(builder, "tree_btn")?;
    let names_entry = widget::<gtk::Entry>(builder, "names_entry")?;
    let names_button = widget::<gtk::Button>(builder, "names_btn")?;
    let contain_check = widget::<gtk::CheckButton>(builder, "contain_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &tree_button,
        &tree_entry,
        window,
        false,
        "Select Newick Tree",
    );
    bind_file_chooser(
        &names_button,
        &names_entry,
        window,
        false,
        "Select Taxon List",
    );
    bind_file_chooser(&output_button, &output_entry, window, true, "Save Sub-Tree");
    add_drop_target(&tree_entry);
    add_drop_target(&names_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let tree_text = tree_entry.text().trim().to_string();
        if tree_text.is_empty() || !Path::new(&tree_text).is_file() {
            append_log(&log_view, &format!("{PREFIX} Error: select a Newick tree."));
            return;
        }
        let names_text = names_entry.text().trim().to_string();
        if names_text.is_empty() || !Path::new(&names_text).is_file() {
            append_log(&log_view, &format!("{PREFIX} Error: select a taxon list."));
            return;
        }
        let tree_path = PathBuf::from(&tree_text);
        let names_path = PathBuf::from(&names_text);
        let output_path = resolve_output_path(&tree_path, &output_entry.text());
        let contain = contain_check.is_active();
        append_log(
            &log_view,
            &format!("{PREFIX} Extracting from {tree_text} ..."),
        );

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                newick_subtree(&tree_path, &names_path, &output_path, contain, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Newick SubTree\nTaxa kept: {}\nOutput: {}\n\n{}\n",
                            stats.leaves, stats.out_path, stats.newick
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Newick SubTree\n\nError:\n{error}\n"),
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-subtree-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn strings(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| (*value).to_string()).collect()
    }

    #[test]
    fn format_general_matches_python() {
        let cases = [
            (0.0, "0"),
            (-0.0, "-0"),
            (1.0, "1"),
            (1.5, "1.5"),
            (1.23456789, "1.23457"),
            (0.0001, "0.0001"),
            (0.00001, "1e-05"),
            (100000.0, "100000"),
            (1000000.0, "1e+06"),
            (-2.5, "-2.5"),
            (1.2e-5, "1.2e-05"),
            (1234567.0, "1.23457e+06"),
        ];
        for (value, expected) in cases {
            assert_eq!(format_general(value), expected, "value {value}");
        }
        assert_eq!(format_general(f64::NAN), "nan");
        assert_eq!(format_general(f64::INFINITY), "inf");
        assert_eq!(format_general(f64::NEG_INFINITY), "-inf");
    }

    #[test]
    fn taxon_matching_and_pruning_match_python() {
        let names = strings(&["A", "C", "E"]);
        assert!(matches(Some("A"), &names, false));
        assert!(!matches(Some("AB"), &names, false));
        assert!(matches(Some("AB"), &names, true));
        assert!(!matches(None, &names, true));
        assert!(!matches(Some(""), &names, true));

        let mut tree = parse_newick("((A:1,B:2)90:3,(C:2,D:1)Root:1,E:4);").unwrap();
        assert_eq!(tree.children[0].name, None);
        assert_eq!(tree.children[0].confidence, Some(90.0));
        assert!(prune(&mut tree, &names, false));
        assert_eq!(tree.leaf_count(), 3);
        assert!(prune(&mut tree, &strings(&["A", "C"]), true));
        assert_eq!(tree.leaf_count(), 2);
    }

    #[test]
    fn collapse_and_newick_output_match_python() {
        let mut tree = parse_newick("((A:1,B:2)90:3,(C:2,D:1)Root:1,E:4);").unwrap();
        assert!(prune(&mut tree, &strings(&["A", "C", "E"]), false));
        collapse(&mut tree);
        assert_eq!(to_newick(&tree, true), "(A:4,C:3,E:4)");

        let mut tree = parse_newick("((A:1,B:2)90:3,C:4);").unwrap();
        assert!(prune(&mut tree, &strings(&["A"]), false));
        collapse(&mut tree);
        assert_eq!(to_newick(&tree, true), "A");

        let tree = parse_newick("((A:1,B:2)90:3,C:4);").unwrap();
        assert_eq!(tree.children[0].confidence, Some(90.0));
        assert_eq!(to_newick(&tree, true), "((A:1,B:2):3,C:4)");
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let tree = work.join("tree.nwk");
        let names = work.join("names.txt");
        fs::write(&tree, "((A:1,B:2),C:3);").unwrap();
        fs::write(&names, "A\n").unwrap();
        let output = work.join("out.nwk");
        assert!(
            newick_subtree(
                &work.join("missing.nwk"),
                &names,
                &output,
                false,
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("Newick file not found: ")
        );
        assert!(
            newick_subtree(
                &tree,
                &work.join("missing.txt"),
                &output,
                false,
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("Taxon list not found: ")
        );
        let empty_names = work.join("empty.txt");
        fs::write(&empty_names, "\n \n").unwrap();
        assert_eq!(
            newick_subtree(&tree, &empty_names, &output, false, &mut |_| {}).unwrap_err(),
            "The taxon list is empty."
        );
        let invalid = work.join("invalid.nwk");
        fs::write(&invalid, "((A,B);").unwrap();
        assert_eq!(
            newick_subtree(&invalid, &names, &output, false, &mut |_| {}).unwrap_err(),
            "Could not parse the Newick tree: Mismatch, 2 open vs 1 close parentheses."
        );
        let no_match = work.join("no-match.txt");
        fs::write(&no_match, "NOPE\n").unwrap();
        assert_eq!(
            newick_subtree(&tree, &no_match, &output, false, &mut |_| {}).unwrap_err(),
            "None of the requested taxa occur in the input tree."
        );
        assert_eq!(resolve_output_path(&tree, ""), work.join("SubTree.nwk"));
        assert_eq!(
            resolve_output_path(&tree, &work.to_string_lossy()),
            work.join("SubTree.nwk")
        );
        assert_eq!(
            resolve_output_path(&tree, &work.join("custom").to_string_lossy()),
            work.join("custom.nwk")
        );
        assert_eq!(
            resolve_output_path(&tree, &work.join("custom.NEWICK").to_string_lossy()),
            work.join("custom.NEWICK")
        );
        assert_eq!(
            resolve_output_path(&tree, &work.join("custom.txt").to_string_lossy()),
            work.join("custom.txt")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn subtree_reports_and_writes_newick() {
        let work = temp_dir("run");
        let tree = work.join("tree.nwk");
        let names = work.join("names.txt");
        fs::write(&tree, "((A:1,B:2)90:3,(C:2,D:1)Root:1,E:4);").unwrap();
        fs::write(&names, "A\nC\nE\n").unwrap();
        let output = work.join("out.nwk");
        let mut logs = Vec::new();
        let stats = newick_subtree(&tree, &names, &output, false, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.leaves, 3);
        assert_eq!(stats.newick, "(A:4,C:3,E:4);");
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} Kept 3 taxon/taxa"),
                format!("{PREFIX} Wrote {}", output.display()),
            ]
        );
        assert_eq!(fs::read_to_string(&output).unwrap(), "(A:4,C:3,E:4);\n");

        let stats = newick_subtree(&tree, &names, &output, true, &mut |_| {}).unwrap();
        assert_eq!(stats.leaves, 3);
        assert_eq!(stats.newick, "(A:4,C:3,E:4);");
        let _ = fs::remove_dir_all(work);
    }
}

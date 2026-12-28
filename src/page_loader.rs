use gtk::prelude::*;

const PAGES_RESOURCE_PREFIX: &str = "/io/github/Kiri2002/GNtools/pages";

pub struct LoadedPage {
    pub builder: gtk::Builder,
    pub root: gtk::Widget,
    pub result_notebook: Option<gtk::Notebook>,
}

/// Mirrors `src/page_loader.py`'s `to_snake` for menu paths and tool titles.
pub fn to_snake(name: &str) -> String {
    let mut result = String::new();
    for character in name.trim().chars() {
        let is_word = character == '_'
            || character.is_alphanumeric()
            || ('\u{4e00}'..='\u{9fff}').contains(&character);
        if is_word {
            for lower in character.to_lowercase() {
                if lower == '_' {
                    if !result.is_empty() && !result.ends_with('_') {
                        result.push('_');
                    }
                } else {
                    result.push(lower);
                }
            }
        } else if !result.is_empty() && !result.ends_with('_') {
            result.push('_');
        }
    }
    let result = result.trim_matches('_').to_string();
    if result.is_empty() {
        "untitled".to_string()
    } else {
        result
    }
}

/// Relative `.ui` path below `src/ui/pages`.
pub fn ui_path(menu_path: &[String], title: &str) -> String {
    let mut components: Vec<String> = menu_path.iter().map(|part| to_snake(part)).collect();
    components.push(to_snake(title));
    components.join("/") + ".ui"
}

pub fn load(menu_path: &[String], title: &str) -> Result<LoadedPage, String> {
    let relative = ui_path(menu_path, title);
    let resource = format!("{PAGES_RESOURCE_PREFIX}/{relative}");
    crate::logging::stdout(format_args!("[PageLoader] Loading '{title}' <- {resource}"));

    let builder = gtk::Builder::new();
    builder
        .add_from_resource(&resource)
        .map_err(|error| format!("Failed to load page UI '{relative}': {error}"))?;

    let root = builder
        .object::<gtk::Widget>("page_root")
        .ok_or_else(|| format!("Page ui missing #page_root: {resource}"))?;

    if let Some(label) = builder.object::<gtk::Label>("page_title") {
        label.set_label(title);
    }
    if let Some(label) = builder.object::<gtk::Label>("page_description") {
        let description = if menu_path.is_empty() {
            title.to_string()
        } else {
            format!("{} / {}", menu_path.join(" / "), title)
        };
        label.set_label(&description);
    }

    let result_notebook = builder
        .object::<gtk::Widget>("result_textview")
        .and_then(|view| ancestor_notebook(&view));

    make_text_selectable(&root);
    Ok(LoadedPage {
        builder,
        root,
        result_notebook,
    })
}

/// Finds the Result/Log notebook that contains the page's `result_textview`.
fn ancestor_notebook(widget: &gtk::Widget) -> Option<gtk::Notebook> {
    let mut parent = widget.parent();
    while let Some(current) = parent {
        if let Some(notebook) = current.downcast_ref::<gtk::Notebook>() {
            return Some(notebook.clone());
        }
        parent = current.parent();
    }
    None
}

/// Makes labels selectable and read-only text views focusable, like the
/// Python page loader does for every page.
fn make_text_selectable(widget: &gtk::Widget) {
    if let Some(label) = widget.downcast_ref::<gtk::Label>() {
        label.set_selectable(true);
    } else if let Some(text_view) = widget.downcast_ref::<gtk::TextView>() {
        if !text_view.is_editable() {
            text_view.set_can_focus(true);
            text_view.set_cursor_visible(false);
        }
    }

    let mut child = widget.first_child();
    while let Some(current) = child {
        make_text_selectable(&current);
        child = current.next_sibling();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn snake_case_matches_python_page_paths() {
        assert_eq!(to_snake("File Line Count"), "file_line_count");
        assert_eq!(
            to_snake("Table/Text File Manipulator"),
            "table_text_file_manipulator"
        );
        assert_eq!(
            to_snake("Fasta Extract (Recommended)"),
            "fasta_extract_recommended"
        );
        assert_eq!(to_snake("A_-_B"), "a_b");
        assert_eq!(to_snake("  "), "untitled");
    }

    #[test]
    fn menu_path_maps_to_resource_relative_path() {
        let path = vec![
            "Others".to_string(),
            "Table/Text File Manipulator".to_string(),
        ];
        assert_eq!(
            ui_path(&path, "File Line Count"),
            "others/table_text_file_manipulator/file_line_count.ui"
        );
    }
}

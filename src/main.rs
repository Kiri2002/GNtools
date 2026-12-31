#![cfg_attr(target_os = "windows", windows_subsystem = "windows")]

use std::path::{Path, PathBuf};

use adw::prelude::*;
use gtk::{gio, glib};

use crate::window::GntoolsWindow;

mod file_drop;
mod logging;
mod menu;
mod page_loader;
mod pages;
mod window;

const APP_ID: &str = "io.github.Kiri2002.GNtools";
const APP_NAME: &str = "GNtools";
const APP_VERSION: &str = "0.1.0";
const APP_RESOURCE_BASE: &str = "/io/github/Kiri2002/GNtools";
const DEVELOPMENT_DATE: &str = "2026.12.14";
const PROJECT_WEBSITE: &str = "https://github.com/Kiri2002/GNtools";
const DEVELOPERS: [(&str, &str); 2] = [
    ("Kiri", "kiri@vern.cc"),
    ("William Goodspeed", "goodspeed@posteo.net"),
];

/// Point GLib/GTK at the runtime data shipped next to a portable Windows
/// executable. The DLLs already live beside the executable, so this only
/// supplies the data paths that are otherwise compiled to the MSYS2 prefix.
fn bundled_runtime_entries(root: &std::path::Path) -> Vec<(&'static str, std::path::PathBuf)> {
    let mut entries = Vec::new();
    let share = root.join("share");
    if share.is_dir() {
        entries.push(("GTK_DATA_PREFIX", root.to_path_buf()));
        entries.push(("XDG_DATA_DIRS", share.clone()));
    }
    let schemas = share.join("glib-2.0").join("schemas");
    if schemas.is_dir() {
        entries.push(("GSETTINGS_SCHEMA_DIR", schemas));
    }
    let pixbuf = root
        .join("lib")
        .join("gdk-pixbuf-2.0")
        .join("2.10.0")
        .join("loaders.cache");
    if pixbuf.is_file() {
        entries.push(("GDK_PIXBUF_MODULE_FILE", pixbuf));
    }
    let fonts = root.join("etc").join("fonts").join("fonts.conf");
    if fonts.is_file() {
        entries.push(("FONTCONFIG_FILE", fonts));
    }
    entries
}

fn configure_bundled_runtime() {
    if !cfg!(target_os = "windows") {
        return;
    }
    let Ok(executable) = std::env::current_exe() else {
        return;
    };
    let Some(root) = executable.parent() else {
        return;
    };
    let share = root.join("share");
    if share.is_dir() {
        let mut directories = vec![share];
        if let Some(existing) = std::env::var_os("XDG_DATA_DIRS") {
            directories.extend(std::env::split_paths(&existing));
        }
        if let Ok(joined) = std::env::join_paths(directories) {
            // Configure the environment before GTK initialises, while the
            // process is still single-threaded.
            unsafe {
                std::env::set_var("XDG_DATA_DIRS", joined);
            }
        }
    }
    for (key, value) in bundled_runtime_entries(root) {
        if key == "XDG_DATA_DIRS" || std::env::var_os(key).is_some() {
            continue;
        }
        // See above: this runs at the very start of main, before any thread
        // that may read the environment is started.
        unsafe {
            std::env::set_var(key, value);
        }
    }
}

fn resource_candidates(
    explicit: Option<&Path>,
    executable: Option<&Path>,
    installed: &Path,
) -> Vec<PathBuf> {
    let mut candidates = Vec::new();
    if let Some(explicit) = explicit {
        candidates.push(explicit.to_path_buf());
    }
    if let Some(directory) = executable.and_then(Path::parent) {
        candidates.push(directory.join("gntools.gresource"));
    }
    candidates.push(installed.to_path_buf());
    candidates
}

fn load_resource() -> gio::Resource {
    // Prefer an explicit override, then a bundle beside the executable (the
    // Meson build tree places one next to built binaries), then the installed
    // data directory. Direct Cargo builds and tests use the embedded copy when
    // none of the on-disk bundles are present.
    let installed = PathBuf::from(format!("{}/gntools.gresource", env!("GNTOOLS_PKGDATADIR")));
    let explicit = std::env::var_os("GNTOOLS_RESOURCE")
        .filter(|value| !value.is_empty())
        .map(PathBuf::from);
    let executable = std::env::current_exe().ok();
    for candidate in resource_candidates(explicit.as_deref(), executable.as_deref(), &installed) {
        if let Ok(resource) = gio::Resource::load(candidate) {
            return resource;
        }
    }
    gio::Resource::from_data(&glib::Bytes::from_static(include_bytes!(concat!(
        env!("OUT_DIR"),
        "/gntools.gresource"
    ))))
    .expect("failed to load gntools.gresource")
}

fn main() -> glib::ExitCode {
    configure_bundled_runtime();
    let resource = load_resource();
    gio::resources_register(&resource);

    let app = adw::Application::builder()
        .application_id(APP_ID)
        .resource_base_path(APP_RESOURCE_BASE)
        .build();

    app.connect_startup(|app| {
        file_drop::install_cf_hdrop_deserializer();
        glib::set_application_name(APP_NAME);
        gtk::Window::set_default_icon_name(APP_ID);

        let display = gtk::gdk::Display::default();
        if let Some(display) = display {
            let provider = gtk::CssProvider::new();
            provider.load_from_resource(&format!("{APP_RESOURCE_BASE}/style.css"));
            gtk::style_context_add_provider_for_display(
                &display,
                &provider,
                gtk::STYLE_PROVIDER_PRIORITY_APPLICATION,
            );
        }

        let quit = gio::SimpleAction::new("quit", None);
        let app_for_quit = app.clone();
        quit.connect_activate(move |_, _| app_for_quit.quit());
        app.add_action(&quit);
        app.set_accels_for_action("app.quit", &["<Control>q"]);

        let preferences = gio::SimpleAction::new("preferences", None);
        preferences.connect_activate(|_, _| {
            logging::stdout(format_args!("app.preferences action activated"));
        });
        app.add_action(&preferences);

        let shortcuts = gio::SimpleAction::new("shortcuts", None);
        let app_for_shortcuts = app.clone();
        shortcuts.connect_activate(move |_, _| {
            let builder =
                gtk::Builder::from_resource("/io/github/Kiri2002/GNtools/shortcuts-dialog.ui");
            if let Some(dialog) = builder.object::<adw::ShortcutsDialog>("shortcuts_dialog") {
                dialog.present(app_for_shortcuts.active_window().as_ref());
            }
        });
        app.add_action(&shortcuts);

        let about = gio::SimpleAction::new("about", None);
        let app_for_about = app.clone();
        about.connect_activate(move |_, _| {
            let developer_names = DEVELOPERS
                .iter()
                .map(|(name, email)| format!("{name} ({email})"))
                .collect::<Vec<_>>()
                .join(", ");
            let dialog = adw::AboutDialog::builder()
                .application_name(APP_NAME)
                .application_icon(APP_ID)
                .developer_name("Kiri")
                .version(APP_VERSION)
                .comments(format!(
                    "A comprehensive toolkit for biological data analysis.\n\n\
                         Development time: {DEVELOPMENT_DATE}\n\
                         Developers: {developer_names}"
                ))
                .developers(
                    DEVELOPERS
                        .iter()
                        .map(|(name, email)| format!("{name} <{email}>"))
                        .collect::<Vec<_>>(),
                )
                .copyright("© 2026 Kiri, William Goodspeed")
                .website(PROJECT_WEBSITE)
                .license_type(gtk::License::Gpl30)
                .build();
            dialog.present(app_for_about.active_window().as_ref());
        });
        app.add_action(&about);
    });

    app.connect_activate(|app| {
        if let Some(window) = app.active_window() {
            gtk::prelude::GtkWindowExt::present(&window);
            return;
        }
        let window = GntoolsWindow::new(app);
        window.build_shell();
        gtk::prelude::GtkWindowExt::set_icon_name(&window, Some(APP_ID));
        gtk::prelude::GtkWindowExt::present(&window);
        logging::stdout(format_args!(
            "[GNtools-rs] Window ready (pid {}).",
            std::process::id()
        ));
    });

    app.run()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-runtime-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            name
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn bundled_runtime_entries_find_only_present_files() {
        let root = temp_dir("layout");
        assert!(bundled_runtime_entries(&root).is_empty());

        std::fs::create_dir_all(root.join("share").join("glib-2.0").join("schemas")).unwrap();
        std::fs::create_dir_all(root.join("lib").join("gdk-pixbuf-2.0").join("2.10.0")).unwrap();
        std::fs::write(
            root.join("lib")
                .join("gdk-pixbuf-2.0")
                .join("2.10.0")
                .join("loaders.cache"),
            "",
        )
        .unwrap();
        std::fs::create_dir_all(root.join("etc").join("fonts")).unwrap();
        std::fs::write(root.join("etc").join("fonts").join("fonts.conf"), "").unwrap();

        let entries = bundled_runtime_entries(&root);
        let keys: Vec<&str> = entries.iter().map(|(key, _)| *key).collect();
        assert_eq!(
            keys,
            [
                "GTK_DATA_PREFIX",
                "XDG_DATA_DIRS",
                "GSETTINGS_SCHEMA_DIR",
                "GDK_PIXBUF_MODULE_FILE",
                "FONTCONFIG_FILE",
            ]
        );
        assert_eq!(entries[1].1, root.join("share"));
        assert_eq!(
            entries[2].1,
            root.join("share").join("glib-2.0").join("schemas")
        );
        assert_eq!(
            entries[4].1,
            root.join("etc").join("fonts").join("fonts.conf")
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn resource_candidates_prefer_explicit_and_adjacent_bundles() {
        let explicit = PathBuf::from("/tmp/explicit.gresource");
        let executable = PathBuf::from("/project/build/src/gntools");
        let installed = PathBuf::from("/usr/local/share/gntools/gntools.gresource");
        assert_eq!(
            resource_candidates(Some(&explicit), Some(&executable), &installed),
            vec![
                explicit,
                PathBuf::from("/project/build/src/gntools.gresource"),
                installed.clone()
            ]
        );
        assert_eq!(resource_candidates(None, None, &installed), vec![installed]);
    }
}

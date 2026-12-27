use adw::prelude::*;
use gtk::{gio, glib};

use crate::window::GntoolsWindow;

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

fn load_resource() -> gio::Resource {
    // Meson installs the GResource bundle beside the application data. Direct
    // Cargo builds and tests use the copy embedded at compile time.
    let installed = format!("{}/gntools.gresource", env!("GNTOOLS_PKGDATADIR"));
    if let Ok(resource) = gio::Resource::load(installed) {
        return resource;
    }
    gio::Resource::from_data(&glib::Bytes::from_static(include_bytes!(concat!(
        env!("OUT_DIR"),
        "/gntools.gresource"
    ))))
    .expect("failed to load gntools.gresource")
}

fn main() -> glib::ExitCode {
    let resource = load_resource();
    gio::resources_register(&resource);

    let app = adw::Application::builder()
        .application_id(APP_ID)
        .resource_base_path(APP_RESOURCE_BASE)
        .build();

    app.connect_startup(|app| {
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
            println!("app.preferences action activated");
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
        println!("[GNtools-rs] Window ready (pid {}).", std::process::id());
    });

    app.run()
}

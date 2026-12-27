use adw::subclass::prelude::*;
use gtk::prelude::*;
use gtk::{CompositeTemplate, TemplateChild, gio, glib};

use crate::menu::{MENU, MenuNode};
use crate::{page_loader, pages};

mod imp {
    use super::*;

    #[derive(Debug, Default, CompositeTemplate)]
    #[template(resource = "/io/github/Kiri2002/GNtools/window.ui")]
    pub struct GntoolsWindow {
        #[template_child]
        pub notebook: TemplateChild<gtk::Notebook>,
        #[template_child]
        pub nav_container: TemplateChild<gtk::Box>,
        #[template_child]
        pub sidebar_box: TemplateChild<gtk::Box>,
        #[template_child]
        pub sidebar_toggle_button: TemplateChild<gtk::ToggleButton>,
        #[template_child]
        pub sidebar_search: TemplateChild<gtk::SearchEntry>,
        #[template_child]
        pub sidebar_stack: TemplateChild<gtk::Stack>,
        #[template_child]
        pub search_results: TemplateChild<gtk::Box>,
    }

    #[glib::object_subclass]
    impl ObjectSubclass for GntoolsWindow {
        const NAME: &'static str = "GntoolsWindow";
        type Type = super::GntoolsWindow;
        type ParentType = adw::ApplicationWindow;

        fn class_init(klass: &mut Self::Class) {
            Self::bind_template(klass);
        }

        fn instance_init(obj: &glib::subclass::InitializingObject<Self>) {
            obj.init_template();
        }
    }

    impl ObjectImpl for GntoolsWindow {}
    impl WidgetImpl for GntoolsWindow {}
    impl WindowImpl for GntoolsWindow {}
    impl ApplicationWindowImpl for GntoolsWindow {}
    impl AdwApplicationWindowImpl for GntoolsWindow {}
}

glib::wrapper! {
    pub struct GntoolsWindow(ObjectSubclass<imp::GntoolsWindow>)
        @extends adw::ApplicationWindow, gtk::ApplicationWindow, gtk::Window, gtk::Widget,
        @implements gio::ActionGroup, gio::ActionMap, gtk::Accessible, gtk::Buildable,
                    gtk::ConstraintTarget, gtk::Native, gtk::Root, gtk::ShortcutManager;
}

impl GntoolsWindow {
    pub fn new(app: &adw::Application) -> Self {
        glib::Object::builder().property("application", app).build()
    }

    pub fn build_shell(&self) {
        self.imp()
            .sidebar_toggle_button
            .connect_toggled(glib::clone!(
                #[weak(rename_to = window)]
                self,
                move |button| {
                    window.imp().sidebar_box.set_visible(button.is_active());
                }
            ));

        let nav = self.imp().nav_container.clone();
        while let Some(child) = nav.first_child() {
            nav.remove(&child);
        }

        for node in MENU {
            if let Some(widget) = self.build_node(node, &[]) {
                nav.append(&widget);
            }
        }

        self.imp()
            .sidebar_search
            .connect_search_changed(glib::clone!(
                #[weak(rename_to = window)]
                self,
                move |entry| {
                    window.filter_sidebar(entry.text().trim().to_lowercase());
                }
            ));
    }

    fn build_node(&self, node: &MenuNode, path: &[String]) -> Option<gtk::Widget> {
        match node {
            MenuNode::Leaf(title) => {
                let button = self.make_leaf_button(title, path);
                Some(button.upcast())
            }
            MenuNode::Group(name, children) => {
                let expander = gtk::Expander::new(Some(name));
                expander.set_tooltip_text(Some(name));
                expander.set_expanded(false);

                let content = gtk::Box::new(gtk::Orientation::Vertical, 1);
                content.set_margin_start(12);
                let mut child_path = path.to_vec();
                child_path.push((*name).to_string());

                for child in *children {
                    if let Some(widget) = self.build_node(child, &child_path) {
                        content.append(&widget);
                    }
                }
                expander.set_child(Some(&content));
                Some(expander.upcast())
            }
        }
    }

    fn make_leaf_button(&self, title: &str, path: &[String]) -> gtk::Button {
        let label = gtk::Label::new(Some(title));
        label.set_xalign(0.0);
        label.set_ellipsize(gtk::pango::EllipsizeMode::End);

        let button = gtk::Button::new();
        button.set_child(Some(&label));
        button.set_has_frame(false);
        button.set_halign(gtk::Align::Fill);
        button.add_css_class("navigation-sidebar-button");
        button.set_tooltip_text(Some(title));

        let title_owned = title.to_string();
        let path_owned = path.to_vec();
        button.connect_clicked(glib::clone!(
            #[weak(rename_to = window)]
            self,
            move |_| {
                window.open_tool(&title_owned, &path_owned);
            }
        ));
        button
    }

    fn filter_sidebar(&self, query: String) {
        let results = self.imp().search_results.clone();
        while let Some(child) = results.first_child() {
            results.remove(&child);
        }
        if query.is_empty() {
            self.imp().sidebar_stack.set_visible_child_name("tree");
            return;
        }
        self.imp().sidebar_stack.set_visible_child_name("results");
        let mut matches = Vec::new();
        collect_matches(MENU, &[], &query, &mut matches);
        if matches.is_empty() {
            let label = gtk::Label::new(Some("No tools found."));
            label.set_margin_top(16);
            label.add_css_class("dim-label");
            results.append(&label);
            return;
        }
        for (path, title) in matches {
            let path_text = path.join(" → ");
            let label = gtk::Label::new(None);
            label.set_markup(&format!(
                "<b>{}</b>\n<small><span foreground='gray'>{}</span></small>",
                glib::markup_escape_text(&title),
                glib::markup_escape_text(&path_text)
            ));
            label.set_xalign(0.0);
            let button = gtk::Button::new();
            button.set_child(Some(&label));
            button.set_has_frame(false);
            button.set_halign(gtk::Align::Fill);
            button.add_css_class("search-result-btn");
            button.connect_clicked(glib::clone!(
                #[weak(rename_to = window)]
                self,
                move |_| {
                    window.open_tool(&title, &path);
                    window.imp().sidebar_search.set_text("");
                    window.imp().sidebar_stack.set_visible_child_name("tree");
                }
            ));
            results.append(&button);
        }
    }

    fn open_tool(&self, title: &str, path: &[String]) {
        if title == "Exit GNtools" {
            if let Some(app) = self.application() {
                app.quit();
            }
            return;
        }

        let page = if pages::is_implemented(title) {
            match page_loader::load(path, title) {
                Ok(loaded) => {
                    let window: gtk::Window = self.clone().upcast();
                    match pages::setup(&loaded.builder, &window, title) {
                        Ok(()) => wrap_page(&loaded.root),
                        Err(error) => {
                            eprintln!("[GNtools-rs] Failed to set up '{title}': {error}");
                            self.placeholder_page(title, path, Some(&error))
                        }
                    }
                }
                Err(error) => {
                    eprintln!("[GNtools-rs] Failed to load '{title}': {error}");
                    self.placeholder_page(title, path, Some(&error))
                }
            }
        } else {
            self.placeholder_page(title, path, None)
        };

        let tab_box = gtk::Box::new(gtk::Orientation::Horizontal, 4);
        let tab_label = gtk::Label::new(Some(title));
        tab_label.set_margin_start(4);
        tab_box.append(&tab_label);
        let close = gtk::Button::from_icon_name("window-close-symbolic");
        close.set_has_frame(false);
        close.set_valign(gtk::Align::Center);
        close.set_tooltip_text(Some("Close Tab"));
        close.add_css_class("circular");
        close.connect_clicked(glib::clone!(
            #[weak(rename_to = window)]
            self,
            #[weak]
            page,
            move |_| {
                if let Some(index) = window.imp().notebook.page_num(&page) {
                    window.imp().notebook.remove_page(Some(index));
                }
            }
        ));
        tab_box.append(&close);

        self.imp().notebook.append_page(&page, Some(&tab_box));
        let last = self.imp().notebook.n_pages() - 1;
        self.imp().notebook.set_current_page(Some(last));
    }

    fn placeholder_page(&self, title: &str, path: &[String], error: Option<&str>) -> gtk::Widget {
        let page = gtk::Box::new(gtk::Orientation::Vertical, 8);
        page.set_margin_top(24);
        page.set_margin_bottom(24);
        page.set_margin_start(24);
        page.set_margin_end(24);
        page.set_hexpand(true);
        page.set_vexpand(true);

        let title_label = gtk::Label::new(Some(title));
        title_label.set_xalign(0.0);
        title_label.add_css_class("title-2");
        page.append(&title_label);

        let description = if path.is_empty() {
            title.to_string()
        } else {
            format!("{} / {}", path.join(" / "), title)
        };
        let desc_label = gtk::Label::new(Some(&description));
        desc_label.set_xalign(0.0);
        desc_label.set_wrap(true);
        desc_label.add_css_class("dim-label");
        page.append(&desc_label);

        let pending_text = match error {
            Some(error) => format!("Could not load this page:\n{error}"),
            None => "The Rust GTK4 shell is running. This tool is not ported yet.".to_string(),
        };
        let pending = gtk::Label::new(Some(&pending_text));
        pending.set_xalign(0.0);
        pending.set_wrap(true);
        pending.set_selectable(true);
        pending.set_margin_top(18);
        page.append(&pending);

        page.upcast()
    }
}

fn wrap_page(root: &gtk::Widget) -> gtk::Widget {
    root.set_hexpand(true);
    root.set_vexpand(true);
    let scrolled = gtk::ScrolledWindow::new();
    scrolled.set_policy(gtk::PolicyType::Never, gtk::PolicyType::Automatic);
    scrolled.set_hexpand(true);
    scrolled.set_vexpand(true);
    scrolled.set_child(Some(root));
    scrolled.upcast()
}

fn collect_matches(
    nodes: &[MenuNode],
    path: &[String],
    query: &str,
    out: &mut Vec<(Vec<String>, String)>,
) {
    for node in nodes {
        match node {
            MenuNode::Leaf(title) => {
                if title.to_lowercase().contains(query) {
                    out.push((path.to_vec(), (*title).to_string()));
                }
            }
            MenuNode::Group(name, children) => {
                let mut child_path = path.to_vec();
                child_path.push((*name).to_string());
                collect_matches(children, &child_path, query, out);
            }
        }
    }
}

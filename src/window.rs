use std::cell::{Cell, RefCell};
use std::collections::{HashMap, VecDeque};
use std::rc::Rc;

use adw::subclass::prelude::*;
use gtk::prelude::*;
use gtk::{CompositeTemplate, TemplateChild, gio, glib};

use crate::menu::{MENU, MenuNode};
use crate::{page_loader, pages};

const CLOSED_TAB_HISTORY: usize = 20;

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
struct ToolKey {
    path: Vec<String>,
    title: String,
}

impl ToolKey {
    fn new(path: &[String], title: &str) -> Self {
        Self {
            path: path.to_vec(),
            title: title.to_string(),
        }
    }
}

#[derive(Clone, Debug)]
struct CachedPage {
    page: gtk::Widget,
    result_notebook: Option<gtk::Notebook>,
}

#[derive(Clone, Debug)]
struct OpenTab {
    key: ToolKey,
    page: gtk::Widget,
}

#[derive(Debug)]
struct WindowState {
    cached_pages: HashMap<ToolKey, CachedPage>,
    open_tabs: Vec<OpenTab>,
    closed_tabs: VecDeque<ToolKey>,
    expanders: HashMap<Vec<String>, gtk::Expander>,
    leaf_buttons: HashMap<ToolKey, gtk::Button>,
    active_tool: Option<ToolKey>,
    sidebar_position: i32,
    output_visible: bool,
    syncing_toggles: bool,
}

impl Default for WindowState {
    fn default() -> Self {
        Self {
            cached_pages: HashMap::new(),
            open_tabs: Vec::new(),
            closed_tabs: VecDeque::new(),
            expanders: HashMap::new(),
            leaf_buttons: HashMap::new(),
            active_tool: None,
            sidebar_position: 250,
            output_visible: true,
            syncing_toggles: false,
        }
    }
}

mod imp {
    use super::*;

    #[derive(Debug, Default, CompositeTemplate)]
    #[template(resource = "/io/github/Kiri2002/GNtools/window.ui")]
    pub struct GntoolsWindow {
        #[template_child]
        pub notebook: TemplateChild<gtk::Notebook>,
        #[template_child]
        pub main_paned: TemplateChild<gtk::Paned>,
        #[template_child]
        pub nav_container: TemplateChild<gtk::Box>,
        #[template_child]
        pub sidebar_box: TemplateChild<gtk::Box>,
        #[template_child]
        pub sidebar_toggle_button: TemplateChild<gtk::ToggleButton>,
        #[template_child]
        pub output_toggle_button: TemplateChild<gtk::ToggleButton>,
        #[template_child]
        pub sidebar_search: TemplateChild<gtk::SearchEntry>,
        #[template_child]
        pub sidebar_stack: TemplateChild<gtk::Stack>,
        #[template_child]
        pub search_results: TemplateChild<gtk::Box>,
        pub(super) state: RefCell<WindowState>,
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
        self.setup_sidebar_toggle();
        self.setup_output_toggle();
        self.setup_notebook();
        self.setup_search();
        self.build_sidebar();
        self.setup_shortcuts();

        self.set_sidebar_visible(true);
        self.sync_output_controls();
    }

    fn setup_sidebar_toggle(&self) {
        self.imp()
            .sidebar_toggle_button
            .connect_toggled(glib::clone!(
                #[weak(rename_to = window)]
                self,
                move |button| {
                    if window.imp().state.borrow().syncing_toggles {
                        return;
                    }
                    window.set_sidebar_visible(button.is_active());
                }
            ));
    }

    fn setup_output_toggle(&self) {
        self.imp()
            .output_toggle_button
            .connect_toggled(glib::clone!(
                #[weak(rename_to = window)]
                self,
                move |button| {
                    if window.imp().state.borrow().syncing_toggles {
                        return;
                    }
                    if window.current_result_notebook().is_none() {
                        window.set_toggle_active(button, false);
                        return;
                    }
                    window.set_output_visible(button.is_active());
                }
            ));
    }

    fn setup_notebook(&self) {
        self.imp().notebook.connect_switch_page(glib::clone!(
            #[weak(rename_to = window)]
            self,
            move |_notebook, page, _page_num| {
                window.mark_active_tool_for_page(page);
                window.sync_output_controls();
            }
        ));
    }

    fn setup_search(&self) {
        let entry = self.imp().sidebar_search.clone();
        entry.connect_search_changed(glib::clone!(
            #[weak(rename_to = window)]
            self,
            move |entry| {
                window.filter_sidebar(entry.text().trim().to_lowercase());
            }
        ));
        entry.connect_stop_search(glib::clone!(
            #[weak(rename_to = window)]
            self,
            move |entry| {
                entry.set_text("");
                window.imp().sidebar_stack.set_visible_child_name("tree");
            }
        ));
    }

    fn build_sidebar(&self) {
        let nav = self.imp().nav_container.clone();
        while let Some(child) = nav.first_child() {
            nav.remove(&child);
        }

        for node in MENU {
            if let Some(widget) = self.build_node(node, &[]) {
                nav.append(&widget);
            }
        }
    }

    fn setup_shortcuts(&self) {
        let controller = gtk::ShortcutController::new();
        controller.set_scope(gtk::ShortcutScope::Global);

        self.add_shortcut(&controller, "<Control>w", |window| {
            window.close_current_tab();
        });
        self.add_shortcut(&controller, "<Control><Shift>t", |window| {
            window.restore_last_closed_tab();
        });
        self.add_shortcut(&controller, "<Control>b", |window| {
            window.toggle_sidebar();
        });
        self.add_shortcut(&controller, "<Control>j", |window| {
            window.toggle_output();
        });

        self.add_controller(controller);
    }

    fn add_shortcut<F>(&self, controller: &gtk::ShortcutController, accelerator: &str, callback: F)
    where
        F: Fn(&GntoolsWindow) + 'static,
    {
        let Some(trigger) = gtk::ShortcutTrigger::parse_string(accelerator) else {
            crate::logging::stderr(format_args!(
                "[GNtools-rs] Invalid shortcut accelerator: {accelerator}"
            ));
            return;
        };
        let weak: glib::WeakRef<GntoolsWindow> = self.downgrade();
        let action = gtk::CallbackAction::new(move |_, _| {
            if let Some(window) = weak.upgrade() {
                callback(&window);
            }
            glib::Propagation::Stop
        });
        controller.add_shortcut(gtk::Shortcut::new(Some(trigger), Some(action)));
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
                self.imp()
                    .state
                    .borrow_mut()
                    .expanders
                    .insert(child_path.clone(), expander.clone());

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

        let key = ToolKey::new(path, title);
        self.imp()
            .state
            .borrow_mut()
            .leaf_buttons
            .insert(key, button.clone());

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
                    window.navigate_from_search(&title, &path);
                }
            ));
            results.append(&button);
        }
    }

    fn navigate_from_search(&self, title: &str, path: &[String]) {
        self.open_tool(title, path);
        self.imp().sidebar_search.set_text("");
        self.imp().sidebar_stack.set_visible_child_name("tree");

        for length in 1..=path.len() {
            let prefix = path[..length].to_vec();
            let expander = self.imp().state.borrow().expanders.get(&prefix).cloned();
            if let Some(expander) = expander {
                expander.set_expanded(true);
            }
        }

        let key = ToolKey::new(path, title);
        let button = self.imp().state.borrow().leaf_buttons.get(&key).cloned();
        if let Some(button) = button {
            let _ = glib::idle_add_local_once(move || {
                button.grab_focus();
            });
        }
    }

    fn open_tool(&self, title: &str, path: &[String]) {
        if title == "Exit GNtools" {
            if let Some(app) = self.application() {
                app.quit();
            }
            return;
        }

        let key = ToolKey::new(path, title);
        if let Some(tab) = self.open_tab(&key) {
            if let Some(index) = self.imp().notebook.page_num(&tab.page) {
                self.imp().notebook.set_current_page(Some(index));
            }
            self.mark_active_tool(Some(&key));
            self.sync_output_controls();
            return;
        }

        let cached = self.imp().state.borrow().cached_pages.get(&key).cloned();
        if let Some(cached) = cached {
            self.append_tab(key, cached.page);
            return;
        }

        let cached = self.load_tool(title, path);
        self.imp()
            .state
            .borrow_mut()
            .cached_pages
            .insert(key.clone(), cached.clone());
        self.append_tab(key, cached.page);
    }

    fn open_tab(&self, key: &ToolKey) -> Option<OpenTab> {
        self.imp()
            .state
            .borrow()
            .open_tabs
            .iter()
            .find(|tab| &tab.key == key)
            .cloned()
    }

    fn load_tool(&self, title: &str, path: &[String]) -> CachedPage {
        if pages::is_implemented(title) {
            match page_loader::load(path, title) {
                Ok(loaded) => {
                    let result_notebook = loaded.result_notebook.clone();
                    let window: gtk::Window = self.clone().upcast();
                    match pages::setup(&loaded.builder, &window, title) {
                        Ok(()) => {
                            let page = wrap_page(&loaded.root, result_notebook.as_ref());
                            return CachedPage {
                                page,
                                result_notebook,
                            };
                        }
                        Err(error) => {
                            crate::logging::stderr(format_args!(
                                "[GNtools-rs] Failed to set up '{title}': {error}"
                            ));
                            return CachedPage {
                                page: self.placeholder_page(title, path, Some(&error)),
                                result_notebook: None,
                            };
                        }
                    }
                }
                Err(error) => {
                    crate::logging::stderr(format_args!(
                        "[GNtools-rs] Failed to load '{title}': {error}"
                    ));
                    return CachedPage {
                        page: self.placeholder_page(title, path, Some(&error)),
                        result_notebook: None,
                    };
                }
            }
        }
        CachedPage {
            page: self.placeholder_page(title, path, None),
            result_notebook: None,
        }
    }

    fn append_tab(&self, key: ToolKey, page: gtk::Widget) {
        let tab_box = gtk::Box::new(gtk::Orientation::Horizontal, 4);
        let tab_label = gtk::Label::new(Some(&key.title));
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
                window.close_page(&page);
            }
        ));
        tab_box.append(&close);

        self.imp().state.borrow_mut().open_tabs.push(OpenTab {
            key: key.clone(),
            page: page.clone(),
        });
        self.imp().notebook.append_page(&page, Some(&tab_box));
        let last = self.imp().notebook.n_pages() - 1;
        self.imp().notebook.set_current_page(Some(last));
        self.mark_active_tool(Some(&key));
        self.sync_output_controls();
    }

    fn close_current_tab(&self) {
        let Some(index) = self.imp().notebook.current_page() else {
            return;
        };
        let Some(page) = self.imp().notebook.nth_page(Some(index)) else {
            return;
        };
        self.close_page(&page);
    }

    fn close_page(&self, page: &gtk::Widget) {
        let Some(page_num) = self.imp().notebook.page_num(page) else {
            return;
        };

        {
            let mut state = self.imp().state.borrow_mut();
            let Some(position) = state.open_tabs.iter().position(|tab| &tab.page == page) else {
                return;
            };
            let tab = state.open_tabs.remove(position);
            state.closed_tabs.push_back(tab.key);
            while state.closed_tabs.len() > CLOSED_TAB_HISTORY {
                state.closed_tabs.pop_front();
            }
        }

        self.imp().notebook.remove_page(Some(page_num));
        self.sync_active_tool_for_current_page();
        self.sync_output_controls();
    }

    fn restore_last_closed_tab(&self) {
        let key = self.imp().state.borrow_mut().closed_tabs.pop_back();
        if let Some(key) = key {
            self.open_tool(&key.title, &key.path);
        }
    }

    fn toggle_sidebar(&self) {
        let visible = !self.imp().sidebar_box.get_visible();
        self.set_sidebar_visible(visible);
    }

    fn set_sidebar_visible(&self, visible: bool) {
        if visible {
            self.imp().sidebar_box.set_visible(true);
            let position = self.imp().state.borrow().sidebar_position;
            if position > 0 {
                self.imp().main_paned.set_position(position);
            }
        } else {
            let position = self.imp().main_paned.position();
            if position > 0 {
                self.imp().state.borrow_mut().sidebar_position = position;
            }
            self.imp().sidebar_box.set_visible(false);
        }
        let button = self.imp().sidebar_toggle_button.clone();
        self.set_toggle_active(&button, visible);
    }

    fn toggle_output(&self) {
        if self.current_result_notebook().is_none() {
            return;
        }
        let visible = !self.imp().state.borrow().output_visible;
        self.set_output_visible(visible);
    }

    fn set_output_visible(&self, visible: bool) {
        self.imp().state.borrow_mut().output_visible = visible;
        if let Some(notebook) = self.current_result_notebook() {
            notebook.set_visible(visible);
        }
        self.sync_output_controls();
    }

    fn sync_output_controls(&self) {
        let button = self.imp().output_toggle_button.clone();
        if let Some(notebook) = self.current_result_notebook() {
            button.set_sensitive(true);
            let visible = self.imp().state.borrow().output_visible;
            notebook.set_visible(visible);
            self.set_toggle_active(&button, visible);
        } else {
            button.set_sensitive(false);
            self.set_toggle_active(&button, false);
        }
    }

    fn current_result_notebook(&self) -> Option<gtk::Notebook> {
        let index = self.imp().notebook.current_page()?;
        let page = self.imp().notebook.nth_page(Some(index))?;
        let state = self.imp().state.borrow();
        let tab = state.open_tabs.iter().find(|tab| tab.page == page)?;
        state
            .cached_pages
            .get(&tab.key)
            .and_then(|cached| cached.result_notebook.clone())
    }

    fn set_toggle_active(&self, button: &gtk::ToggleButton, active: bool) {
        if button.is_active() == active {
            return;
        }
        self.imp().state.borrow_mut().syncing_toggles = true;
        button.set_active(active);
        self.imp().state.borrow_mut().syncing_toggles = false;
    }

    fn sync_active_tool_for_current_page(&self) {
        let page = self
            .imp()
            .notebook
            .current_page()
            .and_then(|index| self.imp().notebook.nth_page(Some(index)));
        if let Some(page) = page {
            self.mark_active_tool_for_page(&page);
        } else {
            self.mark_active_tool(None);
        }
    }

    fn mark_active_tool_for_page(&self, page: &gtk::Widget) {
        let key = {
            let state = self.imp().state.borrow();
            state
                .open_tabs
                .iter()
                .find(|tab| &tab.page == page)
                .map(|tab| tab.key.clone())
        };
        self.mark_active_tool(key.as_ref());
    }

    fn mark_active_tool(&self, key: Option<&ToolKey>) {
        let mut state = self.imp().state.borrow_mut();
        if let Some(previous) = state.active_tool.take() {
            if let Some(button) = state.leaf_buttons.get(&previous) {
                button.remove_css_class("active-tool");
            }
        }
        if let Some(key) = key {
            if let Some(button) = state.leaf_buttons.get(key) {
                button.add_css_class("active-tool");
                state.active_tool = Some(key.clone());
            }
        }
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

fn wrap_page(root: &gtk::Widget, result_notebook: Option<&gtk::Notebook>) -> gtk::Widget {
    root.set_hexpand(true);
    root.set_vexpand(true);
    let Some(notebook) = result_notebook else {
        return wrap_scrolled(root);
    };

    notebook.set_size_request(-1, -1);
    notebook.set_hexpand(true);
    notebook.set_vexpand(true);
    // The Result/Log notebook is the last child of `page_root`. Move it into
    // its own pane so the user can drag the divider instead of being limited
    // to the space left over by the input form.
    if notebook.parent().is_some() {
        notebook.unparent();
    }

    let input_scroller = gtk::ScrolledWindow::new();
    input_scroller.set_policy(gtk::PolicyType::Never, gtk::PolicyType::Automatic);
    input_scroller.set_hexpand(true);
    input_scroller.set_vexpand(true);
    input_scroller.set_child(Some(root));

    let paned = gtk::Paned::new(gtk::Orientation::Vertical);
    paned.set_hexpand(true);
    paned.set_vexpand(true);
    paned.set_resize_start_child(false);
    paned.set_resize_end_child(true);
    paned.set_shrink_start_child(true);
    paned.set_shrink_end_child(false);
    paned.set_start_child(Some(&input_scroller));
    paned.set_end_child(Some(notebook));
    paned.set_position(600);

    let positioned = Rc::new(Cell::new(false));
    paned.connect_map(move |paned| {
        if positioned.replace(true) {
            return;
        }
        apply_initial_result_panel_height(paned, 50);
    });
    paned.upcast()
}

fn apply_initial_result_panel_height(paned: &gtk::Paned, remaining_attempts: u32) {
    let height = paned.height();
    if height <= 0 {
        if remaining_attempts > 0 {
            let paned = paned.clone();
            glib::timeout_add_local_once(std::time::Duration::from_millis(10), move || {
                apply_initial_result_panel_height(&paned, remaining_attempts - 1);
            });
        }
        return;
    }
    let result_height = initial_result_panel_height(height);
    paned.set_position((height - result_height).max(0));
}

fn initial_result_panel_height(height: i32) -> i32 {
    (height / 5).clamp(120, 240)
}

fn wrap_scrolled(root: &gtk::Widget) -> gtk::Widget {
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

#[cfg(test)]
mod tests {
    use super::initial_result_panel_height;

    #[test]
    fn initial_result_panel_height_is_compact() {
        assert_eq!(initial_result_panel_height(761), 152);
        assert_eq!(initial_result_panel_height(400), 120);
        assert_eq!(initial_result_panel_height(2000), 240);
    }
}

#[cfg(test)]
pub(crate) fn test_main_window_shell() {
    use super::*;
    use gtk::prelude::*;

    adw::init().expect("failed to initialize libadwaita");

    let app = adw::Application::builder()
        .application_id("io.github.Kiri2002.GNtools.Tests")
        .flags(gio::ApplicationFlags::NON_UNIQUE)
        .build();
    app.register(None::<&gio::Cancellable>)
        .expect("test application should register");
    let window = GntoolsWindow::new(&app);
    window.build_shell();

    assert!(window.imp().sidebar_box.get_visible());
    window.imp().sidebar_toggle_button.set_active(false);
    assert!(!window.imp().sidebar_box.get_visible());
    window.toggle_sidebar();
    assert!(window.imp().sidebar_box.get_visible());
    assert!(window.imp().sidebar_toggle_button.is_active());

    assert_eq!(window.imp().notebook.n_pages(), 0);
    assert!(!window.imp().output_toggle_button.is_sensitive());

    let path = vec![
        "Others".to_string(),
        "Table/Text File Manipulator".to_string(),
    ];
    window.open_tool("File Line Count", &path);
    assert_eq!(window.imp().notebook.n_pages(), 1);
    assert!(window.imp().output_toggle_button.is_sensitive());
    let result_notebook = window
        .current_result_notebook()
        .expect("File Line Count has a Result/Log notebook");
    assert!(result_notebook.get_visible());
    let page = window
        .imp()
        .notebook
        .nth_page(Some(0))
        .expect("File Line Count page should be open");
    let paned = page
        .downcast::<gtk::Paned>()
        .expect("Result/Log pages should use a resizable paned");
    assert_eq!(paned.orientation(), gtk::Orientation::Vertical);
    assert!(paned.start_child().is_some());
    let pane_notebook = paned
        .end_child()
        .expect("paned should have the Result/Log notebook as its end child")
        .downcast::<gtk::Notebook>()
        .expect("end child should be the Result/Log notebook");
    assert_eq!(pane_notebook.as_ptr(), result_notebook.as_ptr());
    assert!(!paned.resizes_start_child());
    assert!(paned.resizes_end_child());
    assert!(paned.shrinks_start_child());

    window.imp().output_toggle_button.set_active(false);
    assert!(!result_notebook.get_visible());
    window.toggle_output();
    assert!(result_notebook.get_visible());

    window.open_tool("File Line Count", &path);
    assert_eq!(window.imp().notebook.n_pages(), 1);

    window.close_current_tab();
    assert_eq!(window.imp().notebook.n_pages(), 0);
    assert!(!window.imp().output_toggle_button.is_sensitive());
    window.restore_last_closed_tab();
    assert_eq!(window.imp().notebook.n_pages(), 1);
    assert!(window.imp().output_toggle_button.is_sensitive());

    let controllers = window.observe_controllers();
    let shortcut_controller = (0..controllers.n_items())
        .filter_map(|index| controllers.item(index))
        .find_map(|object| object.downcast::<gtk::ShortcutController>().ok())
        .expect("window should install its shortcut controller");
    let accelerators: Vec<String> = (0..shortcut_controller.n_items())
        .filter_map(|index| shortcut_controller.item(index))
        .filter_map(|object| object.downcast::<gtk::Shortcut>().ok())
        .filter_map(|shortcut| shortcut.trigger())
        .map(|trigger| trigger.to_string().to_lowercase())
        .collect();
    for accelerator in [
        "<control>w",
        "<shift><control>t",
        "<control>b",
        "<control>j",
    ] {
        assert!(
            accelerators.iter().any(|value| value == accelerator),
            "missing shortcut {accelerator}; installed: {accelerators:?}"
        );
    }
}

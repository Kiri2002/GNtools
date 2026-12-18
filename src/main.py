# main.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# SPDX-License-Identifier: GPL-3.0-or-later

from pathlib import Path
import os
import sys
import gettext
import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Adw", "1")
from gi.repository import Gtk, Gdk, GLib, Gio, Adw  # noqa: E402

from .app_info import (
    APP_ID,
    APP_RESOURCE_BASE,
    APP_NAME,
    APP_VERSION,
    DEVELOPMENT_DATE,
    DEVELOPER_NAME,
    DEVELOPERS,
    PROJECT_WEBSITE,
)
from .menu_structure import menu_structure
from .page_loader import PageLoader
from .window import GntoolsWindow

_ = gettext.gettext


class GntoolsApplication(Adw.Application):
    def __init__(self):
        super().__init__(
            application_id=APP_ID,
            flags=Gio.ApplicationFlags.DEFAULT_FLAGS,
            resource_base_path=APP_RESOURCE_BASE,
        )
        self.package_dir = Path(__file__).resolve().parent
        self.page_loader = PageLoader(self.package_dir / "ui" / "pages", None)
        self.window = None
        self.notebook = None
        self.sidebar_box = None
        self.main_paned = None
        self.sidebar_toggle_button = None
        self.output_toggle_button = None
        self._syncing_toggles = False
        self._output_visible = True
        self._sidebar_position = 250
        self._shortcuts_dialog = None
        self._shortcuts_builder = None
        
        # Dictionaries to keep track of widgets for navigation
        self.expanders: dict[tuple[str, ...], Gtk.Expander] = {}
        self.leaf_rows: dict[tuple[str, ...], Gtk.ListBoxRow] = {}
        self.top_level_buttons: dict[tuple[str, ...], Gtk.Button] = {}

    def do_startup(self):
        Adw.Application.do_startup(self)
        GLib.set_application_name(APP_NAME)
        self._setup_actions()
        Gtk.Window.set_default_icon_name(APP_ID)

        display = Gdk.Display.get_default()
        if display is None:
            return
        css_provider = Gtk.CssProvider()
        css_provider.load_from_resource(f"{APP_RESOURCE_BASE}/style.css")
        Gtk.StyleContext.add_provider_for_display(
            display,
            css_provider,
            Gtk.STYLE_PROVIDER_PRIORITY_APPLICATION,
        )

    def create_action(self, name, callback, shortcuts=None):
        action = Gio.SimpleAction.new(name, None)
        action.connect("activate", callback)
        self.add_action(action)
        if shortcuts:
            self.set_accels_for_action(f"app.{name}", shortcuts)

    def _setup_actions(self):
        self.create_action("quit", lambda *_: self.quit(), ["<Control>q"])
        self.create_action("about", self._on_about_action)
        self.create_action("preferences", self._on_preferences_action)
        self.create_action("shortcuts", self._on_shortcuts_action)

    def _on_preferences_action(self, *args):
        print("app.preferences action activated")

    def _on_about_action(self, *args):
        about = Adw.AboutDialog(
            application_name=APP_NAME,
            application_icon=APP_ID,
            developer_name=DEVELOPER_NAME,
            version=APP_VERSION,
            comments=(
                "A comprehensive toolkit for biological data analysis.\n\n"
                f"Development time: {DEVELOPMENT_DATE}\n"
                "Developers: "
                + ", ".join(f"{name} ({email})" for name, email in DEVELOPERS)
            ),
            website=PROJECT_WEBSITE,
            developers=[
                f"{name} <{email}>" for name, email in DEVELOPERS
            ],
            copyright="© 2026 " + ", ".join(
                name for name, _email in DEVELOPERS
            ),
            license_type=Gtk.License.GPL_3_0,
            translator_credits=_("translator-credits"),
        )
        about.present(self.props.active_window)

    def _on_shortcuts_action(self, *args):
        if (
            self._shortcuts_dialog is not None
            and self._shortcuts_dialog.get_visible()
        ):
            self._shortcuts_dialog.present(self.props.active_window)
            return
        builder = Gtk.Builder.new_from_resource(
            f"{APP_RESOURCE_BASE}/shortcuts-dialog.ui"
        )
        dialog = builder.get_object("shortcuts_dialog")
        self._shortcuts_builder = builder
        self._shortcuts_dialog = dialog
        dialog.present(self.props.active_window)

    def do_activate(self):
        win = self.props.active_window
        if win is None:
            win = GntoolsWindow(application=self)
            self._setup_window(win)
        self.window = win
        win.present()

    def _setup_window(self, window):
        self.window = window
        self.window.set_icon_name(APP_ID)
        self.page_loader.app_window = self.window

        self.notebook = self.window.notebook
        self.sidebar_box = self.window.sidebar_box
        self.main_paned = self.window.main_paned
        self.sidebar_toggle_button = self.window.sidebar_toggle_button
        self.output_toggle_button = self.window.output_toggle_button
        self.sidebar_search = self.window.sidebar_search
        self.sidebar_stack = self.window.sidebar_stack
        self.search_results_box = self.window.search_results
        self.sidebar_scroller = self.window.sidebar_scroller

        self._setup_view_controls()
        self._setup_shortcuts()

        nav_container = self.window.nav_container
        child = nav_container.get_first_child()
        while child:
            nav_container.remove(child)
            child = nav_container.get_first_child()

        self.nav_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=2)
        self.nav_box.set_margin_top(4)
        self.nav_box.set_margin_bottom(4)
        
        nav_container.append(self.nav_box)

        self._build_top_level(menu_structure, ())

        self.sidebar_search.connect("search-changed", self._on_search_changed)
        self.sidebar_search.connect("stop-search", self._on_search_stopped)

        self.window.present()

        print(
            f"[GNtools] Window ready (pid {os.getpid()}). "
            "Console output stays attached; close the window or press Ctrl+C to exit.",
            flush=True,
        )

    def _setup_shortcuts(self):
        shortcut_controller = Gtk.ShortcutController()
        shortcut_controller.set_scope(Gtk.ShortcutScope.GLOBAL)
        
        shortcut_close = Gtk.Shortcut.new(
            Gtk.ShortcutTrigger.parse_string("<Control>w"),
            Gtk.CallbackAction.new(self._on_close_shortcut)
        )
        shortcut_controller.add_shortcut(shortcut_close)
        
        shortcut_restore = Gtk.Shortcut.new(
            Gtk.ShortcutTrigger.parse_string("<Control><Shift>t"),
            Gtk.CallbackAction.new(self._on_restore_shortcut)
        )
        shortcut_controller.add_shortcut(shortcut_restore)

        shortcut_sidebar = Gtk.Shortcut.new(
            Gtk.ShortcutTrigger.parse_string("<Control>b"),
            Gtk.CallbackAction.new(self._on_toggle_sidebar_shortcut),
        )
        shortcut_controller.add_shortcut(shortcut_sidebar)

        shortcut_output = Gtk.Shortcut.new(
            Gtk.ShortcutTrigger.parse_string("<Control>j"),
            Gtk.CallbackAction.new(self._on_toggle_output_shortcut),
        )
        shortcut_controller.add_shortcut(shortcut_output)
        
        self.window.add_controller(shortcut_controller)

    def _on_close_shortcut(self, widget, args, user_data=None):
        self.page_loader.close_current(self.notebook)
        return True

    def _on_restore_shortcut(self, widget, args, user_data=None):
        self.page_loader.restore_last(self.notebook)
        return True

    def _on_toggle_sidebar_shortcut(self, widget, args, user_data=None):
        self._set_sidebar_visible(not self.sidebar_box.get_visible())
        return True

    def _on_toggle_output_shortcut(self, widget, args, user_data=None):
        if self._current_result_notebook() is None:
            return True
        self._set_output_visible(not self._output_visible)
        return True

    # ==================== View Controls ====================

    def _setup_view_controls(self):
        self.sidebar_toggle_button.connect(
            "toggled", self._on_sidebar_toggle_toggled
        )
        self.output_toggle_button.connect(
            "toggled", self._on_output_toggle_toggled
        )
        self.notebook.connect("switch-page", self._on_notebook_switch_page)
        self.notebook.connect("page-removed", self._on_notebook_page_removed)
        self._set_toggle_active(
            self.sidebar_toggle_button, self.sidebar_box.get_visible()
        )
        self._sync_output_controls()

    def _set_toggle_active(self, button, active):
        if button.get_active() == active:
            return
        previous = self._syncing_toggles
        self._syncing_toggles = True
        try:
            button.set_active(active)
        finally:
            self._syncing_toggles = previous

    def _on_sidebar_toggle_toggled(self, button):
        if self._syncing_toggles:
            return
        self._set_sidebar_visible(button.get_active())

    def _set_sidebar_visible(self, visible):
        if visible:
            self.sidebar_box.set_visible(True)
            if self._sidebar_position > 0:
                self.main_paned.set_position(self._sidebar_position)
        else:
            position = self.main_paned.get_position()
            if position > 0:
                self._sidebar_position = position
            self.sidebar_box.set_visible(False)
        self._set_toggle_active(self.sidebar_toggle_button, visible)

    def _current_result_notebook(self, notebook_page=None):
        if notebook_page is None:
            index = self.notebook.get_current_page()
            if index < 0:
                return None
            notebook_page = self.notebook.get_nth_page(index)
        if notebook_page is None:
            return None
        return getattr(notebook_page, "_result_notebook", None)

    def _on_output_toggle_toggled(self, button):
        if self._syncing_toggles:
            return
        result_notebook = self._current_result_notebook()
        if result_notebook is None:
            self._set_toggle_active(self.output_toggle_button, False)
            return
        self._output_visible = button.get_active()
        result_notebook.set_visible(self._output_visible)

    def _set_output_visible(self, visible):
        self._output_visible = visible
        result_notebook = self._current_result_notebook()
        if result_notebook is not None:
            result_notebook.set_visible(visible)
        self._sync_output_controls()

    def _sync_output_controls(self, notebook_page=None):
        result_notebook = self._current_result_notebook(notebook_page)
        if result_notebook is None:
            self.output_toggle_button.set_sensitive(False)
            self._set_toggle_active(self.output_toggle_button, False)
            return
        self.output_toggle_button.set_sensitive(True)
        result_notebook.set_visible(self._output_visible)
        self._set_toggle_active(self.output_toggle_button, self._output_visible)

    def _on_notebook_switch_page(self, notebook, page, page_num):
        self._sync_output_controls(page)

    def _on_notebook_page_removed(self, notebook, page, page_num):
        GLib.idle_add(self._sync_output_controls)

    # ==================== Sidebar Building Logic ====================

    def _build_top_level(self, node, menu_path):
        if isinstance(node, dict):
            for key, value in node.items():
                if isinstance(value, (dict, list)) and len(value) > 0:
                    expander = Gtk.Expander(label=key)
                    expander.set_tooltip_text(key)
                    expander.set_expanded(False)
                    self.expanders[menu_path + (key,)] = expander
                    
                    inner_listbox = Gtk.ListBox()
                    inner_listbox.set_selection_mode(Gtk.SelectionMode.SINGLE)
                    inner_listbox.set_activate_on_single_click(True)
                    inner_listbox.add_css_class("navigation-sidebar")
                    inner_listbox.set_margin_start(4) 
                    inner_listbox.connect("row-activated", self._on_row_activated)
                    
                    self._build_inner_nodes(inner_listbox, value, menu_path + (key,))
                    
                    expander.set_child(inner_listbox)
                    self.nav_box.append(expander)
                else:
                    self._add_top_leaf_button(self.nav_box, key, menu_path)

    def _build_inner_nodes(self, parent_listbox, node, menu_path):
        if isinstance(node, dict):
            for key, value in node.items():
                if isinstance(value, (dict, list)) and len(value) > 0:
                    expander = Gtk.Expander(label=key)
                    expander.set_expanded(False)
                    self.expanders[menu_path + (key,)] = expander
                    
                    inner_listbox = Gtk.ListBox()
                    inner_listbox.set_selection_mode(Gtk.SelectionMode.SINGLE)
                    inner_listbox.set_activate_on_single_click(True)
                    inner_listbox.set_margin_start(12)
                    inner_listbox.connect("row-activated", self._on_row_activated)
                    
                    self._build_inner_nodes(inner_listbox, value, menu_path + (key,))
                    expander.set_child(inner_listbox)
                    
                    row = Gtk.ListBoxRow()
                    row.set_child(expander)
                    row.set_activatable(False)
                    parent_listbox.append(row)
                else:
                    self._add_leaf_row(parent_listbox, key, menu_path)
        elif isinstance(node, list):
            for title in node:
                self._add_leaf_row(parent_listbox, title, menu_path)

    def _add_leaf_row(self, parent_listbox, title, menu_path):
        row = Gtk.ListBoxRow()
        row.menu_path = menu_path
        row.title = title
        
        label = Gtk.Label(label=title, xalign=0)
        label.set_ellipsize(3) # Pango.EllipsizeMode.END
        
        # 悬浮时显示完整名称
        row.set_tooltip_text(title)
        
        row.set_child(label)
        parent_listbox.append(row)
        self.leaf_rows[menu_path + (title,)] = row

    def _add_top_leaf_button(self, parent_box, title, menu_path):
        btn = Gtk.Button(label=title)
        btn.set_has_frame(False)
        btn.set_halign(Gtk.Align.FILL)
        btn.add_css_class("navigation-sidebar-button")
        
        # 悬浮时显示完整名称
        btn.set_tooltip_text(title)
        
        label = btn.get_child()
        if isinstance(label, Gtk.Label):
            label.set_xalign(0)
            label.set_ellipsize(3) # 防止文字把侧边栏撑开
            
        btn.connect("clicked", lambda b: self.page_loader.open_in_notebook(
            self.notebook, menu_path, title
        ))
        parent_box.append(btn)
        self.top_level_buttons[menu_path + (title,)] = btn

    def _on_row_activated(self, listbox, row):
        if hasattr(row, "title") and hasattr(row, "menu_path"):
            self.page_loader.open_in_notebook(
                self.notebook, row.menu_path, row.title
            )

    # ==================== Search and Navigation Logic ====================

    def _on_search_changed(self, entry):
        query = entry.get_text().strip().lower()
        
        if not query:
            self.sidebar_stack.set_visible_child_name("tree")
            return
            
        self.sidebar_stack.set_visible_child_name("results")
        
        child = self.search_results_box.get_first_child()
        while child:
            self.search_results_box.remove(child)
            child = self.search_results_box.get_first_child()

        results = self._search_menu(menu_structure, (), query)
        
        if not results:
            no_result_label = Gtk.Label(label="No tools found.")
            no_result_label.set_margin_top(16)
            no_result_label.add_css_class("dim-label")
            self.search_results_box.append(no_result_label)
            return

        for path, title in results:
            path_str = " -> ".join(path)
            display_text = f"<b>{title}</b>\n<small><span foreground='gray'>{path_str}</span></small>"
            
            btn = Gtk.Button()
            btn.set_has_frame(False)
            btn.set_halign(Gtk.Align.FILL)
            btn.add_css_class("search-result-btn")
            
            label = Gtk.Label()
            label.set_markup(display_text)
            label.set_xalign(0)
            btn.set_child(label)
            
            btn.connect("clicked", lambda b, p=path, t=title: self._navigate_and_open(p, t))
            
            self.search_results_box.append(btn)

    def _navigate_and_open(self, menu_path, title):
        self.page_loader.open_in_notebook(self.notebook, menu_path, title)
        self.sidebar_search.set_text("")
        self.sidebar_stack.set_visible_child_name("tree")

        for i in range(1, len(menu_path) + 1):
            prefix = menu_path[:i]
            if prefix in self.expanders:
                self.expanders[prefix].set_expanded(True)

        target_row = self.leaf_rows.get(menu_path + (title,))
        if target_row:
            parent = target_row.get_parent()
            if isinstance(parent, Gtk.ListBox):
                parent.select_row(target_row)
            GLib.idle_add(self._scroll_to_row, target_row)

    def _scroll_to_row(self, row):
        row.grab_focus()
        return False

    def _on_search_stopped(self, entry):
        entry.set_text("")
        self.sidebar_stack.set_visible_child_name("tree")

    def _search_menu(self, node, current_path, query):
        results = []
        if isinstance(node, dict):
            for key, value in node.items():
                if isinstance(value, (dict, list)) and len(value) > 0:
                    results.extend(self._search_menu(value, current_path + (key,), query))
                else:
                    if query in key.lower():
                        results.append((current_path, key))
        elif isinstance(node, list):
            for title in node:
                    if query in title.lower():
                        results.append((current_path, title))
        return results


def main(version):
    """Application entry point used by the installed launcher."""
    app = GntoolsApplication()
    return app.run(sys.argv)

import copy
import os
import re
import subprocess
import tempfile
import threading
import xml.etree.ElementTree as ET
import shutil
import gi
import json
gi.require_version("Gtk", "4.0")
from gi.repository import Gtk, GLib, Gdk, Gio, GObject
from pathlib import Path

from gntools.tools.blast_defaults import (
    apply_blast_defaults, detect_sequence_file_type, evalue_text,
    fastq_to_fasta, head_lines, max_threads, run_process,
    sequence_file_format,
)
from gntools.tools.blast_xml_tables import xml_to_json, xml_to_table
from gntools.tools.orf_utils import (
    longest_orf_from_frames, six_frame_translations,
)
from gntools.tools.widgets import bind_file_chooser
from gntools.config import config

_ZONE_OUTPUT_SUFFIXES = {
    "tabular": ".tsv",
    "xml": ".xml",
    "json": ".json",
    "fasta": ".fasta",
}
_ZONE_FASTA_SUFFIXES = (".fasta", ".fa", ".faa", ".fna", ".ffn", ".frn")


def _merge_blast_xml(xml_paths, out_path):
    """Merge per-database BLAST XML files into one valid BLAST XML file."""
    root = ET.parse(xml_paths[0]).getroot()
    iterations = root.find("BlastOutput_iterations")
    if iterations is None:
        iterations = ET.SubElement(root, "BlastOutput_iterations")
    for path in xml_paths[1:]:
        other = ET.parse(path).getroot()
        other_iterations = other.find("BlastOutput_iterations")
        if other_iterations is None:
            continue
        for item in list(other_iterations):
            iterations.append(copy.deepcopy(item))
    ET.ElementTree(root).write(out_path, encoding="utf-8",
                               xml_declaration=True)


def _xml_hit_ids(xml_paths, limit):
    ids = []
    seen = set()
    for path in xml_paths:
        try:
            root = ET.parse(path).getroot()
        except (ET.ParseError, OSError):
            continue
        for hit in root.iter("Hit"):
            if len(ids) >= limit:
                return ids
            hit_id = (hit.findtext("Hit_id") or "").strip()
            accession = (hit.findtext("Hit_accession") or "").strip()
            definition = (hit.findtext("Hit_def") or "").strip()
            def_first = definition.split()[0] if definition else ""
            candidates = []
            if def_first and not def_first.startswith("gnl|"):
                candidates.append(def_first)
            if accession and accession not in ("0",):
                candidates.append(accession)
            if hit_id and not hit_id.startswith("gnl|BL_ORD_ID|"):
                candidates.append(hit_id)
            if not candidates and hit_id:
                candidates.append(hit_id)
            chosen = candidates[0] if candidates else ""
            if chosen and chosen not in seen:
                seen.add(chosen)
                ids.append(chosen)
    return ids


def _write_unique_reference_fasta(fasta_paths, out_path, type_by_path=None):
    """Concatenate database FASTA files, keeping one record per sequence ID.

    Returns ``(written, skipped, id_types)`` where ``id_types`` maps each kept
    sequence ID to the type of its source database (``DNA``/``Protein``).
    """
    seen = set()
    id_types = {}
    written = 0
    skipped = 0
    type_by_path = type_by_path or {}
    with open(out_path, "w", encoding="utf-8") as out_handle:
        for path in fasta_paths:
            source_type = type_by_path.get(str(path), "")
            with open(path, "r", encoding="utf-8", errors="replace") as in_handle:
                record_id = None
                buffer = []
                for line in in_handle:
                    if line.startswith(">"):
                        if record_id is not None:
                            if record_id in seen:
                                skipped += 1
                            else:
                                seen.add(record_id)
                                id_types[record_id] = source_type
                                out_handle.writelines(buffer)
                                written += 1
                        header = line[1:].strip()
                        record_id = header.split()[0] if header else ">"
                        buffer = [line]
                    elif record_id is not None:
                        buffer.append(line)
                if record_id is not None:
                    if record_id in seen:
                        skipped += 1
                    else:
                        seen.add(record_id)
                        id_types[record_id] = source_type
                        out_handle.writelines(buffer)
                        written += 1
    return written, skipped, id_types


_NUCL_LETTERS = set("ATCGUNRYKMSWBDHV")
_PROTEIN_LETTERS = set("EFILPQZXJO*")


def _sequence_kind(sequence):
    chars = set((sequence or "").upper()) - {"-", ".", " "}
    if not chars:
        return "Protein"
    if chars.intersection(_PROTEIN_LETTERS):
        return "Protein"
    if chars.issubset(_NUCL_LETTERS):
        return "DNA"
    return "Protein"


def _translate_fasta_to_protein(fasta_path, out_path, id_types=None):
    """Translate DNA records to their longest six-frame ORF; keep proteins.

    Returns ``(translated, unchanged, skipped)``.
    """
    id_types = id_types or {}
    translated = 0
    unchanged = 0
    skipped = 0
    out_handle = open(out_path, "w", encoding="utf-8")

    def emit(header, sequence):
        nonlocal translated, unchanged, skipped
        record_id = header[1:].strip().split()[0] if header else ""
        sequence = (sequence or "").strip()
        kind = id_types.get(record_id) or _sequence_kind(sequence)
        if kind == "DNA":
            _frame, peptide = longest_orf_from_frames(
                six_frame_translations(sequence)
            )
            if not peptide:
                skipped += 1
                return
            sequence = peptide
            translated += 1
        else:
            unchanged += 1
        out_handle.write(header + "\n")
        for offset in range(0, len(sequence), 60):
            out_handle.write(sequence[offset:offset + 60] + "\n")

    try:
        with open(fasta_path, "r", encoding="utf-8", errors="replace") as in_handle:
            header = None
            parts = []
            for raw in in_handle:
                line = raw.rstrip("\r\n")
                if line.startswith(">"):
                    if header is not None:
                        emit(header, "".join(parts))
                    header = line
                    parts = []
                elif header is not None:
                    parts.append(line.strip())
            if header is not None:
                emit(header, "".join(parts))
    finally:
        out_handle.close()
    return translated, unchanged, skipped


def _fasta_record_count(path):
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            return sum(1 for line in handle if line.startswith(">"))
    except OSError:
        return 0


def _database_fasta_path(db_name):
    for suffix in (".fasta", ".fa"):
        candidate = config.blast_db_dir / (db_name + suffix)
        if candidate.is_file():
            return candidate
    return None


def _compact_tree_name(name, limit):
    text = str(name)
    if len(text) <= limit:
        return text
    return text[:max(1, limit - 1)] + "…"


class BlastZoneController:
    def __init__(self, builder, page_root, window):
        self.builder = builder
        self.page_root = page_root
        self.window = window
        
        self.current_blast_process = None
        self.current_tree_process = None
        self.current_tree_path = None

        # 绑定 UI 控件
        self.db_treeview = builder.get_object("db_treeview")
        self.db_add_btn = builder.get_object("db_add_btn")
        self.db_remove_btn = builder.get_object("db_remove_btn")
        self.db_new_group_btn = builder.get_object("db_new_group_btn")
        
        self.query_file_entry = builder.get_object("query_file_entry")
        self.query_paste_textview = builder.get_object("query_paste_textview")
        self.query_file_btn = builder.get_object("query_file_btn")
        self.outfmt_tabular_check = builder.get_object("outfmt_tabular_check")
        self.outfmt_xml_check = builder.get_object("outfmt_xml_check")
        self.outfmt_json_check = builder.get_object("outfmt_json_check")
        self.fasta_extract_check = builder.get_object("fasta_extract_check")
        self.merge_check = builder.get_object("merge_check")
        self.output_suffix_label = builder.get_object("output_suffix_label")
        self.output_db_suffix_label = builder.get_object(
            "output_db_suffix_label"
        )
        self._auto_output_base = ""
        self._updating_output = False
        self._last_blast_xmls = []
        self._last_blast_db_names = []
        self._last_blast_db_types = {}
        self._last_blast_primary = ""
        self._zone_xml_cache = None

        self.blast_type_label = builder.get_object("blast_type_label")
        self.hits_entry = builder.get_object("hits_entry")
        self.evalue_entry = builder.get_object("evalue_entry")
        apply_blast_defaults(self.evalue_entry, self.hits_entry)
        
        self.output_entry = builder.get_object("output_entry")
        self.output_browse_btn = builder.get_object("output_browse_btn")
        self.output_temp_btn = builder.get_object("output_temp_btn")
        
        self.run_btn = builder.get_object("run_button")
        self.stop_blast_btn = builder.get_object("stop_blast_button")
        self.blast_progress = builder.get_object("blast_progress_bar")
        
        self.build_tree_btn = builder.get_object("build_tree_btn")
        self.stop_tree_btn = builder.get_object("stop_tree_button")
        self.tree_progress = builder.get_object("tree_progress_bar")
        self.tree_top_entry = builder.get_object("tree_top_entry")
        self.tree_step_label = builder.get_object("tree_step_label")
        
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")
        
        self.visualize_btn = builder.get_object("visualize_tree_button")
        if self.visualize_btn:
            self.visualize_btn.set_sensitive(False)
            self.visualize_btn.connect("clicked", self._on_visualize_clicked)

        # 绑定 + / - / New Group 按钮 (使用 lambda 避免参数不匹配)
        if self.db_add_btn:
            self.db_add_btn.connect("clicked", lambda btn: self._on_new_db_dialog())
        if self.db_remove_btn:
            self.db_remove_btn.connect("clicked", lambda btn: self._on_remove_db_clicked(None, None))
        if self.db_new_group_btn:
            self.db_new_group_btn.connect("clicked", lambda btn: self._on_new_group(None, None))

        try:
            self.run_btn.connect("clicked", self._on_run_clicked)
            self.stop_blast_btn.connect("clicked", lambda b: self._stop_process("blast"))
            self.build_tree_btn.connect("clicked", self._on_build_tree_clicked)
            self.stop_tree_btn.connect("clicked", lambda b: self._stop_process("tree"))
            
            self.output_temp_btn.connect("clicked", self._on_output_temp_clicked)
            
            bind_file_chooser(self.query_file_btn, self.query_file_entry, self.window, mode="open", title="Select Query FASTA")
            bind_file_chooser(self.output_browse_btn, self.output_entry, self.window, mode="save", title="Save Blast Result")
            self.query_file_entry.connect("changed", self._update_mode_label)
            self.query_paste_textview.get_buffer().connect(
                "changed", self._update_mode_label
            )
            self.db_treeview.get_selection().connect(
                "changed", self._update_mode_label
            )
            self.query_file_entry.connect("changed", self._on_query_output_changed)
            self.query_paste_textview.get_buffer().connect(
                "changed", self._on_query_output_changed
            )
            self.output_entry.connect("changed", self._on_output_changed)
            self.merge_check.connect("toggled", self._update_output_ui)
            for check in (
                self.outfmt_tabular_check, self.outfmt_xml_check,
                self.outfmt_json_check, self.fasta_extract_check,
            ):
                check.connect("toggled", self._update_output_ui)
        except Exception as e:
            print(f"[BlastZone] Signal connection error: {e}")
        
        self._setup_db_treeview()
        self._load_group_config()
        self._refresh_databases()
        self._update_mode_label()
        self._update_output_ui()

    # ================== Database TreeView 设置 ==================
    
    def _get_group_config_path(self):
        return config.blast_db_dir / "db_groups.json"

    def _load_group_config(self):
        self.db_groups = {}
        cfg_path = self._get_group_config_path()
        if cfg_path.exists():
            try:
                with open(cfg_path, "r") as f:
                    self.db_groups = json.load(f)
            except: pass

    def _save_group_config(self):
        cfg_path = self._get_group_config_path()
        try:
            with open(cfg_path, "w") as f:
                json.dump(self.db_groups, f, indent=4)
        except Exception as e:
            self._append_log(f"Failed to save db groups: {e}")

    def _setup_db_treeview(self):
        # 模型列: 0=勾选, 1=显示名称(纯文本), 2=类型, 3=真实名字,
        #         4=图标名, 5=Pango markup（负责彩色 [Protein]/[DNA] 标签）
        self.db_store = Gtk.TreeStore(bool, str, str, str, str, str)
        self.db_treeview.set_model(self.db_store)
        self.db_treeview.set_enable_tree_lines(True)
        self.db_treeview.set_headers_visible(True)

        # 勾选框列
        renderer_toggle = Gtk.CellRendererToggle()
        renderer_toggle.connect("toggled", self._on_db_toggled)
        col_toggle = Gtk.TreeViewColumn("Select", renderer_toggle, active=0)
        self.db_treeview.append_column(col_toggle)

        # 文本列：绑定 markup 列（第 5 列）而不是 text 列，
        # 这样组名加粗、数据库类型标签才会显示成彩色
        renderer_text = Gtk.CellRendererText()
        col_text = Gtk.TreeViewColumn("Database Group / Name", renderer_text)
        col_text.set_cell_data_func(
            renderer_text, self._db_cell_data_func, None
        )
        self.db_treeview.append_column(col_text)
        self.db_treeview.set_tooltip_column(3)

        # --- 右键菜单 (Popover) ---
        self.menu = Gio.Menu()
        self.menu.append("New Group", "win.new_group")
        self.menu.append("New Database", "win.new_db")
        self.menu.append("Rename", "win.rename_item")
        self.menu.append("Delete", "win.delete_item")
        
        self.popover = Gtk.PopoverMenu.new_from_model(self.menu)
        self.popover.set_has_arrow(False)
        # Do NOT set_parent() here: the TreeView is not rooted yet, and parenting
        # the popover to an unrooted widget corrupts the CSS node tree
        # (gtk_css_node_insert_after critical). Parent it on demand to the page
        # root in _on_right_click, and leave it parented afterwards:
        # unparenting it from the "closed" signal detaches the popover's action
        # muxer before the clicked menu item activates its action, so context
        # menu items (New Group / New Database / Rename / Delete) would do
        # nothing at all.
        
        # 绑定菜单动作
        self.action_group = action_group = Gio.SimpleActionGroup()
        self.window.insert_action_group("win", action_group)
        
        a_new_group = Gio.SimpleAction.new("new_group", None)
        a_new_group.connect("activate", self._on_new_group)
        action_group.add_action(a_new_group)
        
        a_new_db = Gio.SimpleAction.new("new_db", None)
        a_new_db.connect("activate", self._on_new_db_action)
        action_group.add_action(a_new_db)
        
        a_rename = Gio.SimpleAction.new("rename_item", None)
        a_rename.connect("activate", self._on_rename_item)
        action_group.add_action(a_rename)
        
        a_delete = Gio.SimpleAction.new("delete_item", None)
        a_delete.connect("activate", self._on_remove_db_clicked)
        action_group.add_action(a_delete)

        # 点击事件拦截（处理右键）
        gesture = Gtk.GestureClick()
        gesture.set_button(3)
        gesture.connect("pressed", self._on_right_click)
        self.db_treeview.add_controller(gesture)

        # --- 拖拽支持 ---
        drag_source = Gtk.DragSource()
        drag_source.set_actions(Gdk.DragAction.MOVE)
        drag_source.connect("prepare", self._on_drag_prepare)
        self.db_treeview.add_controller(drag_source)

        drop_target = Gtk.DropTarget.new(GObject.TYPE_STRING, Gdk.DragAction.MOVE)
        drop_target.connect("drop", self._on_drop)
        self.db_treeview.add_controller(drop_target)

    def _db_cell_data_func(self, _column, cell, model, tree_iter, _data):
        name = model[tree_iter][3]
        db_type = model[tree_iter][2]
        if db_type == "GROUP":
            display = _compact_tree_name(name, 20)
            cell.set_property(
                "markup", f"<b>{GLib.markup_escape_text(display)}</b>"
            )
            return
        if db_type == "Protein":
            color = "#e01b24"
        elif db_type == "DNA":
            color = "#3584e4"
        else:
            color = "gray"
        display = _compact_tree_name(name, 12)
        cell.set_property(
            "markup",
            f'{GLib.markup_escape_text(display)} '
            f'<span size="small" foreground="{color}">'
            f'[{GLib.markup_escape_text(db_type)}]</span>',
        )

    def _on_right_click(self, gesture, n_press, x, y):
        # Parent the popover to the page root, not the TreeView: parenting a
        # popover to a TreeView that has columns triggers a GTK critical on the
        # CSS node tree (gtk_css_node_insert_after) in GTK 4.24.
        if self.popover.get_parent() is None:
            self.popover.set_parent(self.page_root)
        try:
            px, py = self.db_treeview.translate_coordinates(
                self.page_root, int(x), int(y)
            )
        except Exception:
            px, py = int(x), int(y)
        rect = Gdk.Rectangle()
        rect.x, rect.y, rect.width, rect.height = int(px), int(py), 1, 1
        path_info = self.db_treeview.get_path_at_pos(int(x), int(y))
        if path_info:
            tree_path, col, cx, cy = path_info
            self.db_treeview.get_selection().select_path(tree_path)
            tree_iter = self.db_store.get_iter(tree_path)
            type_str = self.db_store[tree_iter][2]
            
            self.popover.get_menu_model().remove_all()
            if type_str == "GROUP":
                self.popover.get_menu_model().append("Rename Group", "win.rename_item")
                self.popover.get_menu_model().append("Delete Group", "win.delete_item")
            else:
                self.popover.get_menu_model().append("Rename Database", "win.rename_item")
                self.popover.get_menu_model().append("Delete Database", "win.delete_item")
            
            self.popover.set_pointing_to(rect)
        else:
            self.popover.get_menu_model().remove_all()
            self.popover.get_menu_model().append("New Group", "win.new_group")
            self.popover.get_menu_model().append("New Database", "win.new_db")
            self.popover.set_pointing_to(rect)
            
        self.popover.popup()

    def _on_drag_prepare(self, source, x, y):
        path_info = self.db_treeview.get_path_at_pos(int(x), int(y))
        if path_info:
            path = path_info[0]
            tree_iter = self.db_store.get_iter(path)
            if self.db_store[tree_iter][2] != "GROUP":
                # 返回数据库真实名字
                return Gdk.ContentProvider.new_for_value(self.db_store[tree_iter][3])
        return None

    def _on_drop(self, target, value, x, y):
        db_name = value.get_string() if hasattr(value, "get_string") else str(value)
        if not db_name:
            return False

        path_info = self.db_treeview.get_path_at_pos(int(x), int(y))
        if not path_info:
            # Dropped on empty space below the rows: drag the database out of
            # its group (back to "Other Databases").
            group_name = "Other Databases"
        else:
            tree_path = path_info[0]
            tree_iter = self.db_store.get_iter(tree_path)
            if self.db_store[tree_iter][2] == "GROUP":
                group_name = self.db_store[tree_iter][1]
            else:
                parent_iter = self.db_store.iter_parent(tree_iter)
                group_name = self.db_store[parent_iter][1] if parent_iter else "Other Databases"

        if group_name == "Other Databases":
            # No explicit mapping = default group; keeps db_groups.json clean.
            self.db_groups.pop(db_name, None)
            self._append_log(f"[Databases] Moved '{db_name}' out to Other Databases")
        else:
            self.db_groups[db_name] = group_name
            self._append_log(f"[Databases] Moved '{db_name}' into group '{group_name}'")

        self._save_group_config()
        self._refresh_databases()
        return True

    def _on_new_db_action(self, action, param):
        self._on_new_db_dialog()

    def _on_new_group(self, action, param):
        dialog = Gtk.Dialog(title="New Group", transient_for=self.window, modal=True)
        dialog.add_button("Cancel", Gtk.ResponseType.CANCEL)
        dialog.add_button("Create", Gtk.ResponseType.OK)
        
        entry = Gtk.Entry(placeholder_text="Group Name")
        dialog.get_content_area().append(entry)
        
        def on_resp(dlg, res):
            if res == Gtk.ResponseType.OK:
                name = entry.get_text().strip()
                if name:
                    self.db_groups[f"__empty_group_{name}"] = name
                    self._save_group_config()
                    self._refresh_databases()
            dlg.close()
        dialog.connect("response", on_resp)
        dialog.present()

    def _on_rename_item(self, action, param):
        selection = self.db_treeview.get_selection()
        model, tree_iter = selection.get_selected()
        if not tree_iter: return
        
        is_group = model[tree_iter][2] == "GROUP"
        old_name = model[tree_iter][1] if is_group else model[tree_iter][3]
            
        dialog = Gtk.Dialog(title="Rename", transient_for=self.window, modal=True)
        dialog.add_button("Cancel", Gtk.ResponseType.CANCEL)
        dialog.add_button("Save", Gtk.ResponseType.OK)
        
        entry = Gtk.Entry()
        entry.set_text(old_name)
        dialog.get_content_area().append(entry)
        
        def on_resp(dlg, res):
            if res == Gtk.ResponseType.OK:
                new_name = entry.get_text().strip()
                if new_name and new_name != old_name:
                    if is_group:
                        for db, grp in self.db_groups.items():
                            if grp == old_name:
                                self.db_groups[db] = new_name
                        self._save_group_config()
                        self._refresh_databases()
                    else:
                        self._rename_database(old_name, new_name)
            dlg.close()
        dialog.connect("response", on_resp)
        dialog.present()

    def _database_files(self, db_name: str):
        """All files belonging to a BLAST database (db.pin, db.nin, db.fasta, ...)."""
        db_dir = config.blast_db_dir
        if not db_dir.exists():
            return []
        return [
            f for f in db_dir.iterdir()
            if f.is_file() and f.name.startswith(db_name + ".")
        ]

    def _rename_database(self, old_name: str, new_name: str) -> bool:
        db_dir = config.blast_db_dir
        if not new_name or new_name != os.path.basename(new_name) or new_name in (".", ".."):
            self._append_log(f"[Databases] Invalid database name: '{new_name}'")
            return False
        sources = self._database_files(old_name)
        if not sources:
            self._append_log(f"[Databases] Error: no BLAST files found for '{old_name}'.")
            return False
        if self._database_files(new_name):
            self._append_log(f"[Databases] Error: database '{new_name}' already exists.")
            return False
        moves = []
        for src in sources:
            dst = db_dir / (new_name + src.name[len(old_name):])
            if dst.exists():
                self._append_log(f"[Databases] Error: '{dst.name}' already exists.")
                return False
            moves.append((src, dst))
        for src, dst in moves:
            src.rename(dst)
        if old_name in self.db_groups:
            self.db_groups[new_name] = self.db_groups.pop(old_name)
            self._save_group_config()
        self._refresh_databases()
        self._append_log(f"[Databases] Renamed database '{old_name}' -> '{new_name}'.")
        return True

    def _delete_database(self, name: str):
        for f in self._database_files(name):
            try:
                f.unlink()
            except OSError as e:
                self._append_log(f"[Databases] Error deleting '{f.name}': {e}")
        if self.db_groups.pop(name, None) is not None:
            self._save_group_config()
        self._refresh_databases()
        self._append_log(f"[Databases] Deleted database '{name}'.")

    def _refresh_databases(self):
        self.db_store.clear()
        db_dir = config.blast_db_dir
        if not db_dir.exists(): return

        real_dbs = {}
        for f in db_dir.glob("*"):
            if f.suffix in [".pin", ".nin"]:
                name = f.stem
                db_type = "Protein" if (db_dir / f"{name}.pin").exists() else "DNA"
                real_dbs[name] = db_type

        grouped_dbs = {}
        for key, grp_name in self.db_groups.items():
            if key.startswith("__empty_group_"):
                if grp_name not in grouped_dbs:
                    grouped_dbs[grp_name] = []
        
        for db_name, db_type in real_dbs.items():
            group = self.db_groups.get(db_name, "Other Databases")
            if group not in grouped_dbs:
                grouped_dbs[group] = []
            grouped_dbs[group].append((db_name, db_type))

        # 填充 TreeView
        for grp_name, dbs in grouped_dbs.items():
            # 父节点：组 (文件夹图标 + 加粗文字)
            markup_group = f"<b>{GLib.markup_escape_text(grp_name)}</b>"
            parent_iter = self.db_store.append(None, [
                False, grp_name, "GROUP", grp_name, 
                "folder-symbolic", markup_group
            ])
            
            for name, db_type in dbs:
                # 根据类型决定颜色和图标
                if db_type == "Protein":
                    color = "#e01b24" # 红色
                    icon = "text-x-generic-symbolic"
                elif db_type == "DNA":
                    color = "#3584e4" # 蓝色
                    icon = "text-x-generic-symbolic"
                else:
                    color = "gray"
                    icon = "text-x-generic-symbolic"

                # 子节点：数据库 (彩色文字 + 类型标注)
                markup_db = (
                    f'{GLib.markup_escape_text(name)} '
                    f'<span size="small" foreground="{color}">[{db_type}]</span>'
                )
                self.db_store.append(parent_iter, [
                    False, f"{name} [{db_type}]", db_type, name,
                    icon, markup_db
                ])
                
        self.db_treeview.expand_all()
        self._update_mode_label()
        self._update_output_ui()

    def _on_db_toggled(self, renderer, path):
        tree_iter = self.db_store.get_iter(path)
        if not tree_iter: return
        new_val = not self.db_store[tree_iter][0]
        self.db_store[tree_iter][0] = new_val

        if self.db_store[tree_iter][2] == "GROUP":
            child = self.db_store.iter_children(tree_iter)
            while child:
                self.db_store[child][0] = new_val
                child = self.db_store.iter_next(child)
        else:
            parent = self.db_store.iter_parent(tree_iter)
            if parent:
                all_checked = True
                child = self.db_store.iter_children(parent)
                while child:
                    if not self.db_store[child][0]:
                        all_checked = False
                        break
                    child = self.db_store.iter_next(child)
                self.db_store[parent][0] = all_checked
        self._update_mode_label()
        self._update_output_ui()

    def _get_selected_databases(self):
        selected = []
        def traverse(iter_obj):
            while iter_obj:
                if self.db_store[iter_obj][2] != "GROUP" and self.db_store[iter_obj][0]:
                    selected.append((self.db_store[iter_obj][3], self.db_store[iter_obj][2]))
                child = self.db_store.iter_children(iter_obj)
                if child: traverse(child)
                iter_obj = self.db_store.iter_next(iter_obj)
        root = self.db_store.get_iter_first()
        if root: traverse(root)
        return selected

    # ================== + / - 按钮逻辑 ==================
    
    def _on_new_db_dialog(self):
        dialog = Gtk.FileDialog(title="Select FASTA or FastQ File to Build Database")
        dialog.open(self.window, None, self._on_fasta_selected_for_db)

    def _on_fasta_selected_for_db(self, dialog, result):
        try:
            file = dialog.open_finish(result)
            if not file: return
            fasta_file = file.get_path()
        except GLib.Error: return

        name_dialog = Gtk.Dialog(title="Database Name", transient_for=self.window, modal=True)
        name_dialog.add_button("Cancel", Gtk.ResponseType.CANCEL)
        name_dialog.add_button("Create", Gtk.ResponseType.OK)
        content_area = name_dialog.get_content_area()
        content_area.set_spacing(8)
        
        entry = Gtk.Entry(placeholder_text="e.g., my_db")
        entry.set_text(os.path.splitext(os.path.basename(fasta_file))[0])
        content_area.append(Gtk.Label(label="Enter a name for the new BLAST database:"))
        content_area.append(entry)
        
        def on_response(dlg, response_id):
            if response_id == Gtk.ResponseType.OK:
                db_name = entry.get_text().strip()
                if db_name:
                    dlg.close()
                    self._build_blast_db(fasta_file, db_name)
            else: 
                dlg.close()
        name_dialog.connect("response", on_response)
        name_dialog.present()

    def _build_blast_db(self, input_file, db_name):
        self._append_log(f"Building BLAST database '{db_name}'...")
        db_out_path = str(config.blast_db_dir / db_name)
        backup_fasta_path = config.blast_db_dir / f"{db_name}.fasta"

        def run_task():
            try:
                if sequence_file_format(input_file) == "FastQ":
                    self._append_log(
                        "[BLAST] FastQ input detected; converting to FASTA "
                        f"for {backup_fasta_path.name}"
                    )
                    fastq_to_fasta(input_file, backup_fasta_path)
                else:
                    shutil.copy2(input_file, backup_fasta_path)
            except OSError as error:
                return False, f"Failed to prepare FASTA backup: {error}"

            seq_type = detect_sequence_file_type(backup_fasta_path)
            db_type = "prot" if seq_type == "Protein" else "nucl"
            cmd = ["makeblastdb", "-in", str(backup_fasta_path),
                   "-dbtype", db_type, "-out", db_out_path]
            try:
                result = run_process(cmd, capture_output=True, text=True,
                                     check=True)
                return True, (result.stdout or "") + (result.stderr or "")
            except subprocess.CalledProcessError as error:
                return False, error.stderr or str(error)
            except OSError as error:
                return False, str(error)

        def on_task_done(success, output):
            self._append_log(output)
            if success:
                self._append_log(f"Database '{db_name}' created successfully.")
                self._refresh_databases()

        threading.Thread(target=lambda: GLib.idle_add(on_task_done, *run_task()), daemon=True).start()

    def _on_remove_db_clicked(self, btn, param=None):
        selection = self.db_treeview.get_selection()
        model, tree_iter = selection.get_selected()
        if not tree_iter: return
        
        is_group = model[tree_iter][2] == "GROUP"
        name = model[tree_iter][1]
        if not is_group:
            name = model[tree_iter][3]

        confirm = Gtk.AlertDialog(message=f"Delete '{name}'?")
        confirm.set_buttons(["Cancel", "Delete"])
        confirm.set_cancel_button(0)
        
        def on_confirm(dialog, result):
            try:
                if dialog.choose_finish(result) == 1:
                    if is_group:
                        to_delete = [db for db, grp in self.db_groups.items() if grp == name]
                        for db in to_delete:
                            del self.db_groups[db]
                        self._save_group_config()
                        self._refresh_databases()
                    else:
                        self._delete_database(name)
            except GLib.Error:
                pass
        confirm.choose(self.window, None, on_confirm)

    # ================== BLAST 执行 ==================

    def _query_sequence_type(self):
        path = self.query_file_entry.get_text().strip()
        if path and os.path.isfile(path):
            return self._detect_sequence_type(path)
        buffer = self.query_paste_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        ).strip()
        if not text:
            return ""
        suffix = ".fq" if text.startswith("@") else ".fa"
        tmp = tempfile.NamedTemporaryFile(
            mode="w", delete=False, suffix=suffix
        )
        try:
            tmp.write(text if text.endswith("\n") else text + "\n")
            tmp.close()
            return self._detect_sequence_type(tmp.name)
        finally:
            try:
                os.unlink(tmp.name)
            except OSError:
                pass

    def _update_mode_label(self, *_args):
        if self.blast_type_label is None:
            return
        selected = self._get_selected_databases()
        if not selected:
            self.blast_type_label.set_text("Auto")
            return
        query_type = self._query_sequence_type()
        if not query_type:
            self.blast_type_label.set_text("Auto")
            return
        programs = set()
        for _name, db_type in selected:
            if db_type == "Protein":
                programs.add("blastx" if query_type == "nucl" else "blastp")
            else:
                programs.add("blastn" if query_type == "nucl" else "tblastn")
        self.blast_type_label.set_text(" / ".join(sorted(programs)))

    def _selected_output_formats(self):
        formats = []
        if self.outfmt_tabular_check.get_active():
            formats.append("tabular")
        if self.outfmt_xml_check.get_active():
            formats.append("xml")
        if self.outfmt_json_check.get_active():
            formats.append("json")
        if self.fasta_extract_check.get_active():
            formats.append("fasta")
        return formats

    def _query_output_info(self):
        query_file = self.query_file_entry.get_text().strip()
        if query_file:
            return (os.path.dirname(os.path.abspath(query_file))
                    or os.getcwd(),
                    os.path.splitext(os.path.basename(query_file))[0]
                    or "query")
        buf = self.query_paste_textview.get_buffer()
        if buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True).strip():
            return os.getcwd(), "query"
        return None, "query"

    def _default_output_base(self):
        directory, query_stem = self._query_output_info()
        if directory is None:
            return ""
        return os.path.join(directory, f"{query_stem}_blast")

    def _split_output_text(self, text):
        text = (text or "").strip()
        if not text:
            return "", "", "empty"
        if text == self._auto_output_base:
            return text, "", "none"
        expanded = os.path.expanduser(text)
        if os.path.isdir(expanded):
            return expanded, "", "directory"
        base, ext = os.path.splitext(text)
        if ext:
            low = ext.lower()
            if low == ".tsv":
                return base, ext, "tabular"
            if low == ".xml":
                return base, ext, "xml"
            if low == ".json":
                return base, ext, "json"
            if low in _ZONE_FASTA_SUFFIXES:
                return base, ext, "fasta"
            return text, ext, "unsupported"
        return text, "", "none"

    def _output_suffixes(self, typed_suffix="", typed_kind=None):
        suffixes = {}
        for kind in self._selected_output_formats():
            if (kind == "fasta" and typed_kind == "fasta"
                    and typed_suffix.lower() in _ZONE_FASTA_SUFFIXES):
                suffixes[kind] = typed_suffix
            else:
                suffixes[kind] = _ZONE_OUTPUT_SUFFIXES[kind]
        return suffixes

    def _update_output_default(self):
        if self._updating_output:
            return
        default_base = self._default_output_base()
        if not default_base:
            return
        current = self.output_entry.get_text().strip()
        if not current or current == self._auto_output_base:
            self._updating_output = True
            try:
                self.output_entry.set_text(default_base)
            finally:
                self._updating_output = False
            self._auto_output_base = default_base

    def _update_suffix_preview(self):
        if self.output_suffix_label is None:
            return
        _base, typed_suffix, typed_state = self._split_output_text(
            self.output_entry.get_text()
        )
        suffixes = self._output_suffixes(
            typed_suffix,
            typed_state if typed_state in
            ("tabular", "xml", "json", "fasta") else None,
        )
        text = " ".join(suffixes[k] for k in
                        ("tabular", "xml", "json", "fasta")
                        if k in suffixes) or "(no output selected)"
        if typed_suffix and typed_state in ("tabular", "xml", "json", "fasta"):
            color = "#26a269"
        elif typed_suffix and typed_state == "unsupported":
            color = "#c01c28"
        else:
            color = "#3584e4"
        self.output_suffix_label.set_markup(
            f'<span foreground="{color}">'
            f'{GLib.markup_escape_text(text)}</span>'
        )

    def _update_db_suffix_preview(self):
        if self.output_db_suffix_label is None:
            return
        if self.merge_check.get_active():
            self.output_db_suffix_label.set_visible(False)
            return
        names = [name for name, _db_type in self._get_selected_databases()]
        if names:
            if len(names) == 1:
                text = "_" + names[0]
                if len(text) > 20:
                    text = text[:19] + "…"
            else:
                extra = f" +{len(names) - 1}"
                first = names[0]
                available = max(1, 20 - len(extra))
                if len(first) > available:
                    first = first[:max(1, available - 1)] + "…"
                text = "_" + first + extra
            tooltip = "One file per selected database: " + ", ".join(names)
        else:
            text = "_<subjectdb>"
            tooltip = "Select database(s) to show the per-file database suffix."
        self.output_db_suffix_label.set_visible(True)
        self.output_db_suffix_label.set_tooltip_text(tooltip)
        self.output_db_suffix_label.set_markup(
            f'<span foreground="#e66100">'
            f'Per-database suffix: {GLib.markup_escape_text(text)}</span>'
        )

    def _mixed_db_types(self):
        selected_types = {
            db_type for _name, db_type in self._get_selected_databases()
        }
        last_types = set(self._last_blast_db_types.values())
        return (
            {"DNA", "Protein"}.issubset(selected_types)
            or {"DNA", "Protein"}.issubset(last_types)
        )

    def _update_tree_tooltip(self):
        if self.build_tree_btn is None:
            return
        if self._mixed_db_types():
            self.build_tree_btn.set_tooltip_text(
                "Mixed DNA/Protein databases detected. For tree building, DNA "
                "subject sequences will be translated to protein (six-frame "
                "translation, longest ORF). Fasta extract keeps the original "
                "sequences. For reliable trees, use databases of the same type."
            )
        else:
            self.build_tree_btn.set_tooltip_text(None)

    def _update_output_ui(self, *_args):
        self._update_output_default()
        self._update_suffix_preview()
        self._update_db_suffix_preview()
        self._update_tree_tooltip()

    def _on_query_output_changed(self, *_args):
        self._update_output_ui()

    def _on_output_changed(self, _entry):
        if self._updating_output:
            return
        self._auto_output_base = ""
        self._update_suffix_preview()

    def _on_run_clicked(self, btn):
        selected_dbs = self._get_selected_databases()
        if not selected_dbs:
            self._append_log("Error: Please check at least one database to run BLAST.")
            return
        formats = self._selected_output_formats()
        if not formats:
            self._append_log(
                "Error: Select at least one output format "
                "(Tabular, XML, JSON or Fasta extract)."
            )
            return

        default_base = self._default_output_base()
        typed_base, typed_suffix, typed_state = self._split_output_text(
            self.output_entry.get_text()
        )
        if not typed_base:
            base_path = default_base
        elif typed_state == "directory":
            base_path = os.path.join(
                typed_base, os.path.basename(default_base or "query_blast")
            )
        else:
            base_path = typed_base
        if not base_path:
            self._append_log("Error: Please specify an output file.")
            return
        base_path = os.path.abspath(os.path.expanduser(base_path))
        os.makedirs(os.path.dirname(base_path) or ".", exist_ok=True)

        merge = self.merge_check.get_active()
        db_names = [name for name, _db_type in selected_dbs]
        db_type_by_name = {name: db_type for name, db_type in selected_dbs}
        suffix_map = self._output_suffixes(
            typed_suffix,
            typed_state if typed_state in ("tabular", "xml", "json", "fasta")
            else None,
        )
        if merge:
            final_paths = {
                kind: base_path + suffix_map[kind]
                for kind in formats if kind in suffix_map
            }
        else:
            final_paths = {}
            for db_name in db_names:
                for kind in formats:
                    if kind in suffix_map:
                        final_paths[(db_name, kind)] = (
                            base_path + "_" + db_name + suffix_map[kind]
                        )

        query_file = self.query_file_entry.get_text().strip()
        if not query_file:
            buf = self.query_paste_textview.get_buffer()
            query_text = buf.get_text(
                buf.get_start_iter(), buf.get_end_iter(), True
            )
            if not query_text.strip():
                self._append_log("Error: No query input found.")
                return
            tmp = tempfile.NamedTemporaryFile(
                mode="w", delete=False, suffix=".fa"
            )
            tmp.write(query_text)
            tmp.close()
            query_file = tmp.name

        self.run_btn.set_sensitive(False)
        self.build_tree_btn.set_sensitive(False)
        self.stop_blast_btn.set_sensitive(True)
        self.blast_progress.pulse()

        if self._zone_xml_cache and os.path.isdir(self._zone_xml_cache):
            shutil.rmtree(self._zone_xml_cache, ignore_errors=True)
        self._zone_xml_cache = None
        xml_selected = "xml" in formats
        cache_dir = None
        if not xml_selected:
            cache_dir = tempfile.mkdtemp(prefix="gntools_zone_xml_")
            self._zone_xml_cache = cache_dir
        run_dir = tempfile.mkdtemp(prefix="gntools_zone_run_")

        def run_task():
            xml_by_db = {}
            query_seq_type = self._detect_sequence_type(query_file)
            try:
                for i, (db_name, db_type) in enumerate(selected_dbs):
                    db_path = str(config.blast_db_dir / db_name)
                    self._append_log(
                        f"[BLAST] ({i+1}/{len(selected_dbs)}) Running against "
                        f"database: {db_name} ({db_type})"
                    )
                    if db_type == "Protein":
                        blast_type = "blastx" if query_seq_type == "nucl" else "blastp"
                    else:
                        blast_type = "blastn" if query_seq_type == "nucl" else "tblastn"
                    tmp_xml = os.path.join(run_dir, f"database_{i}.xml")
                    cmd = [
                        blast_type, "-query", query_file, "-db", db_path,
                        "-out", tmp_xml, "-outfmt", "5",
                        "-max_target_seqs", self.hits_entry.get_text() or "20",
                        "-evalue", evalue_text(self.evalue_entry),
                        "-num_threads", str(max_threads()),
                    ]
                    try:
                        self.current_blast_process = subprocess.Popen(
                            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True,
                        )
                        _stdout, stderr = self.current_blast_process.communicate()
                        if self.current_blast_process.returncode == 0:
                            if os.path.exists(tmp_xml) and os.path.getsize(tmp_xml) > 0:
                                xml_by_db[db_name] = tmp_xml
                            else:
                                self._append_log(
                                    f"[BLAST] No result generated for {db_name}."
                                )
                        else:
                            self._append_log(
                                f"[BLAST] Failed on {db_name}:\n{stderr}"
                            )
                    except Exception as e:
                        self._append_log(
                            f"[BLAST] Exception on {db_name}: {str(e)}"
                        )
                    finally:
                        self.current_blast_process = None

                if not xml_by_db:
                    return False, "BLAST finished but no results were generated.", {}

                hit_count = 0
                query_count = 0
                for index, path in enumerate(xml_by_db.values()):
                    root = ET.parse(path).getroot()
                    iterations = root.findall(
                        "./BlastOutput_iterations/Iteration"
                    )
                    if index == 0:
                        query_count = len(iterations)
                    hit_count += sum(
                        len(iteration.findall("./Iteration_hits/Hit"))
                        for iteration in iterations
                    )

                tree_xmls = []
                outputs = {}
                if merge:
                    sources = list(xml_by_db.values())
                    if len(sources) == 1:
                        merged_source = sources[0]
                    else:
                        merged_source = os.path.join(run_dir, "merged.xml")
                        _merge_blast_xml(sources, merged_source)
                    if xml_selected:
                        final_xml = final_paths["xml"]
                    else:
                        final_xml = os.path.join(cache_dir, "merged.xml")
                    shutil.copyfile(merged_source, final_xml)
                    tree_xmls = [final_xml]
                    if "tabular" in formats:
                        xml_to_table(
                            final_xml, final_paths["tabular"], mode="blast",
                            log=self._append_log,
                        )
                    if "json" in formats:
                        xml_to_json(
                            final_xml, final_paths["json"],
                            log=self._append_log,
                        )
                    fasta_written = False
                    if "fasta" in formats:
                        sources = [path for path in (
                            _database_fasta_path(name) for name in db_names
                        ) if path is not None]
                        if sources:
                            temporary_fasta = os.path.join(
                                run_dir, "subject.fasta"
                            )
                            with open(temporary_fasta, "w",
                                      encoding="utf-8") as out_handle:
                                for source in sources:
                                    with open(source, "r",
                                              encoding="utf-8") as in_handle:
                                        shutil.copyfileobj(in_handle, out_handle)
                                    out_handle.write("\n")
                            shutil.copyfile(
                                temporary_fasta, final_paths["fasta"]
                            )
                            fasta_written = True
                            self._append_log(
                                "[BLAST] Subject FASTA written: "
                                + final_paths["fasta"]
                            )
                        else:
                            self._append_log(
                                "[BLAST] Warning: no subject FASTA backup "
                                "found for the selected database(s)."
                            )
                    for kind in formats:
                        if kind == "fasta" and not fasta_written:
                            continue
                        outputs[kind] = final_paths[kind]
                    primary = (
                        outputs.get("tabular") or outputs.get("xml")
                        or outputs.get("json") or outputs.get("fasta")
                    )
                    message = (
                        f"Successfully merged BLAST results from "
                        f"{len(xml_by_db)} databases."
                    )
                else:
                    for db_name, source_xml in xml_by_db.items():
                        if xml_selected:
                            final_xml = final_paths[(db_name, "xml")]
                        else:
                            safe_name = re.sub(
                                r"[^0-9A-Za-z._-]", "_", db_name
                            )
                            final_xml = os.path.join(
                                cache_dir, safe_name + ".xml"
                            )
                        shutil.copyfile(source_xml, final_xml)
                        tree_xmls.append(final_xml)
                        if "tabular" in formats:
                            xml_to_table(
                                final_xml, final_paths[(db_name, "tabular")],
                                mode="blast", log=self._append_log,
                            )
                        if "json" in formats:
                            xml_to_json(
                                final_xml, final_paths[(db_name, "json")],
                                log=self._append_log,
                            )
                        fasta_written = False
                        if "fasta" in formats:
                            source = _database_fasta_path(db_name)
                            if source is not None:
                                shutil.copyfile(
                                    source, final_paths[(db_name, "fasta")]
                                )
                                fasta_written = True
                                self._append_log(
                                    f"[BLAST] Subject FASTA written for "
                                    f"{db_name}: "
                                    f"{final_paths[(db_name, 'fasta')]}"
                                )
                            else:
                                self._append_log(
                                    f"[BLAST] Warning: no subject FASTA backup "
                                    f"found for database {db_name}."
                                )
                        for kind in formats:
                            if kind == "fasta" and not fasta_written:
                                continue
                            outputs[f"{kind}:{db_name}"] = final_paths[
                                (db_name, kind)
                            ]
                    first_db = next(iter(xml_by_db))
                    primary = (
                        final_paths.get((first_db, "tabular"))
                        or final_paths.get((first_db, "xml"))
                        or final_paths.get((first_db, "json"))
                        or final_paths.get((first_db, "fasta"))
                    )
                    message = (
                        f"Successfully wrote BLAST results for "
                        f"{len(xml_by_db)} databases."
                    )

                return True, message, {
                    "xmls": tree_xmls,
                    "db_names": list(xml_by_db),
                    "db_types": {
                        name: db_type_by_name.get(name, "")
                        for name in xml_by_db
                    },
                    "primary": primary,
                    "outputs": outputs,
                    "queries": query_count,
                    "hits": hit_count,
                }
            except Exception as error:  # noqa: BLE001 - reported in the log
                self._append_log(f"[BLAST] Output error: {error}")
                return False, f"BLAST output failed: {error}", {}
            finally:
                shutil.rmtree(run_dir, ignore_errors=True)

        def on_done(success, output_msg, info=None):
            self.run_btn.set_sensitive(True)
            self.build_tree_btn.set_sensitive(True)
            self.stop_blast_btn.set_sensitive(False)
            self.blast_progress.set_fraction(0.0)
            self._append_log(output_msg)
            if success and info:
                self._last_blast_xmls = list(info.get("xmls", []))
                self._last_blast_db_names = list(info.get("db_names", []))
                self._last_blast_db_types = dict(info.get("db_types", {}))
                self._last_blast_primary = info.get("primary", "")
                self._update_tree_tooltip()
                self._append_log(
                    f"[BLAST] Query sequences: {info.get('queries', 0)}, "
                    f"Hits: {info.get('hits', 0)}"
                )
                for label, path in info.get("outputs", {}).items():
                    self._append_log(f"[BLAST] {label}: {path}")
                try:
                    self.result_textview.get_buffer().set_text(
                        head_lines(info.get("primary", ""))
                    )
                except Exception:
                    pass

        threading.Thread(
            target=lambda: GLib.idle_add(on_done, *run_task()), daemon=True
        ).start()

    # ================== 建树 Pipeline 执行 ==================
    def _on_build_tree_clicked(self, btn):
        xml_paths = [path for path in self._last_blast_xmls
                     if path and os.path.exists(path)]
        if not xml_paths:
            candidate = self.output_entry.get_text().strip()
            if candidate and candidate.lower().endswith(".xml") and \
                    os.path.exists(candidate):
                xml_paths = [candidate]
        if not xml_paths:
            self._append_log(
                "[Tree] Error: No BLAST XML result found. Run BLAST first."
            )
            return
        output_file = self._last_blast_primary or xml_paths[0]

        self.build_tree_btn.set_sensitive(False)
        self.run_btn.set_sensitive(False)
        self.stop_tree_btn.set_sensitive(True)
        self._update_tree_ui(0.0, "Initializing...")
        
        top_n = self.tree_top_entry.get_text() or "5"
        self.current_tree_path = None
        if self.visualize_btn:
            self.visualize_btn.set_sensitive(False)

        def run_pipeline():
            try:
                work_dir = Path(output_file).parent / f"{Path(output_file).stem}_Tree_Workspace"
                work_dir.mkdir(parents=True, exist_ok=True)
                self._append_log(f"[Tree] Workspace created at: {work_dir}")

                self._update_tree_ui(0.1, "Extracting IDs from XML...")
                try:
                    ids = _xml_hit_ids(xml_paths, int(top_n))
                except (TypeError, ValueError):
                    ids = _xml_hit_ids(xml_paths, 5)
                if not ids:
                    return "[Tree] Error: No subject IDs found in XML output."
                
                self._update_tree_ui(0.15, "Gathering reference sequences...")
                all_fastas = []
                fasta_type_by_path = {}
                for db_name in self._last_blast_db_names:
                    db_type = self._last_blast_db_types.get(db_name, "")
                    for suffix in (".fasta", ".fa"):
                        candidate = config.blast_db_dir / (db_name + suffix)
                        if candidate.is_file() and candidate not in all_fastas:
                            all_fastas.append(candidate)
                        if candidate.is_file() and not db_type:
                            detected = self._detect_sequence_type(str(candidate))
                            db_type = "Protein" if detected == "prot" else "DNA"
                        if candidate.is_file():
                            fasta_type_by_path[str(candidate)] = (
                                db_type or "DNA"
                            )
                if not all_fastas:
                    all_fastas = (list(config.blast_db_dir.glob("*.fasta"))
                                  + list(config.blast_db_dir.glob("*.fa")))
                    for path in all_fastas:
                        detected = self._detect_sequence_type(str(path))
                        fasta_type_by_path[str(path)] = (
                            "Protein" if detected == "prot" else "DNA"
                        )
                if not all_fastas:
                     return f"[Tree] Error: No reference FASTA files found in BLAST DB directory."
                
                combined_fasta = work_dir / "all_reference.fa"
                _written, skipped_duplicates, id_types = \
                    _write_unique_reference_fasta(
                        all_fastas, combined_fasta, fasta_type_by_path
                    )
                if skipped_duplicates:
                    self._append_log(
                        f"[Tree] Skipped {skipped_duplicates} duplicate "
                        "reference sequence(s) with the same ID."
                    )
                
                original_fasta = combined_fasta

                self._update_tree_ui(0.2, "Extracting Sequences from original FASTA...")
                fasta_out = work_dir / "top_sequences.fa"
                tmp_id_file = work_dir / "ids.txt"
                with open(tmp_id_file, "w") as f:
                    f.write("\n".join(ids))
                    
                cmd_extract = ["seqkit", "grep", "-f", str(tmp_id_file), str(original_fasta), "-o", str(fasta_out)]
                self.current_tree_process = subprocess.Popen(cmd_extract, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                _, err = self.current_tree_process.communicate()
                if self.current_tree_process.returncode != 0:
                    return f"[Tree] Seqkit extract failed:\n{err}"
                if _fasta_record_count(fasta_out) == 0:
                    sample_ids = ", ".join(ids[:5])
                    return (
                        "[Tree] Error: None of the XML subject IDs matched the "
                        "selected database FASTA. Extracted IDs: "
                        f"{sample_ids}"
                    )

                alignment_input = fasta_out
                last_types = set(self._last_blast_db_types.values())
                mixed_types = {"DNA", "Protein"}.issubset(last_types)
                if mixed_types:
                    translated_out = work_dir / "top_sequences_protein.fa"
                    translated, unchanged, skipped = _translate_fasta_to_protein(
                        fasta_out, translated_out, id_types
                    )
                    self._append_log(
                        "[Tree] Mixed DNA/Protein databases: translated "
                        f"{translated} DNA subject sequence(s) to protein "
                        "(six-frame translation, longest ORF); kept "
                        f"{unchanged} protein sequence(s)."
                    )
                    if skipped:
                        self._append_log(
                            f"[Tree] Skipped {skipped} DNA sequence(s) without "
                            "a valid ORF."
                        )
                    if _fasta_record_count(translated_out) == 0:
                        return (
                            "[Tree] Error: No subject sequences could be "
                            "translated to protein for tree building."
                        )
                    alignment_input = translated_out
                    is_protein = True
                else:
                    seq_type = self._detect_sequence_type(str(original_fasta))
                    is_protein = (seq_type == "prot")

                self._update_tree_ui(0.4, "Running MAFFT alignment...")
                msa_out = work_dir / "aligned.fa"
                mafft_mode = "--amino" if is_protein else "--nuc"
                with open(msa_out, "w") as out_f:
                    self.current_tree_process = subprocess.Popen(
                        ["mafft", mafft_mode, "--auto", str(alignment_input)],
                        stdout=out_f, stderr=subprocess.PIPE, text=True
                    )
                    _, err = self.current_tree_process.communicate()
                if self.current_tree_process.returncode != 0:
                    return f"[Tree] MAFFT failed:\n{err}"
                
                self._update_tree_ui(0.6, "Running modeltest-ng...")
                modeltest_base = work_dir / "modeltest"
                for f in work_dir.glob("modeltest*"):
                    try: f.unlink()
                    except: pass

                datatype_flag = "aa" if is_protein else "nt"
                cmd_mt = ["modeltest-ng", "-i", str(msa_out), "-o", str(modeltest_base), "-d", datatype_flag, "-T", "raxml", "--force"]
                self.current_tree_process = subprocess.Popen(cmd_mt, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                stdout_mt, _ = self.current_tree_process.communicate()
                
                if self.current_tree_process.returncode != 0:
                    if "MSA has not enough sites" in stdout_mt:
                        return "[Tree] ERROR: The MSA has very LOW HOMOLOGY or lacks sufficient informative sites."
                    return f"[Tree] modeltest-ng failed:\n{stdout_mt}"

                actual_out_file = None
                for f in work_dir.glob("modeltest*"):
                    if f.suffix == ".out" or f.name.endswith(".out.out"):
                        actual_out_file = f
                        break
                if not actual_out_file:
                    return f"[Tree] Error: Could not find any modeltest output file in {work_dir}."

                best_model = None
                top_models_text = ""
                try:
                    with open(actual_out_file, "r") as f:
                        content = f.read()
                        lines = content.splitlines()
                        for i, line in enumerate(lines):
                            if "Best model according to BIC" in line:
                                for j in range(1, 6):
                                    if i+j < len(lines) and "Model:" in lines[i+j]:
                                        best_model = lines[i+j].split(":")[1].strip()
                                        break
                                break
                        if not best_model:
                            for i, line in enumerate(lines):
                                if "Best model according to AIC" in line:
                                    for j in range(1, 6):
                                        if i+j < len(lines) and "Model:" in lines[i+j]:
                                            best_model = lines[i+j].split(":")[1].strip()
                                            break
                                    break
                        top_models = []
                        for i, line in enumerate(lines):
                            if "AIC       model" in line or "BIC       model" in line:
                                for j in range(2, 5):
                                    if i+j < len(lines):
                                        top_models.append(lines[i+j].strip())
                                break
                        if top_models:
                            top_models_text = "Top 3 Models from modeltest-ng:\n" + "\n".join(top_models)
                except Exception as e:
                    self._append_log(f"[Tree] Parse error: {e}")

                if not best_model:
                    return f"[Tree] Error: Failed to find the best model. Please check {actual_out_file.name}."

                self._append_log(f"[Tree] Selected Model for RAxML: {best_model}")

                if top_models_text:
                    with open(work_dir / "top_models.txt", "w") as f:
                        f.write(top_models_text)
                    self._append_log(top_models_text)
                    self._show_results_in_textview(top_models_text)

                self._update_tree_ui(0.85, f"Running raxml-ng (Model: {best_model})...")
                tree_prefix = work_dir / "output_tree"
                data_type_flag = "AA" if is_protein else "DNA"
                
                for f in work_dir.glob("output_tree.raxml.*"):
                    try: f.unlink()
                    except Exception: pass
                
                cmd4 = [
                    "raxml-ng", "--all", "--msa", str(msa_out), "--model", best_model, 
                    "--data-type", data_type_flag, "--prefix", str(tree_prefix), 
                    "--threads", "2", "--force", "perf", "--redo"
                ]
                
                self.current_tree_process = subprocess.Popen(
                    cmd4, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, 
                    text=True, bufsize=1, universal_newlines=True
                )

                def read_output():
                    ansi_escape = re.compile(r'(?:\x1B[@-_]|[\x80-\x9F])[0-?]*[ -/]*[@-~]')
                    for line in self.current_tree_process.stdout:
                        clean_line = ansi_escape.sub('', line).strip()
                        if not clean_line: continue
                        self._append_log(f"[RAxML] {clean_line}")
                        bs_match = re.search(r"Bootstrap\s+\[(\d+)/(\d+)\]", clean_line)
                        if bs_match:
                            current_bs = int(bs_match.group(1))
                            total_bs = int(bs_match.group(2))
                            progress = current_bs / total_bs if total_bs > 0 else 0
                            mapped_progress = 0.85 + (progress * 0.10)
                            self._update_tree_ui(mapped_progress, f"Bootstrap: {current_bs}/{total_bs}")
                        elif "ML search" in clean_line or "Starting ML tree" in clean_line:
                            self._update_tree_ui(0.95, "Searching for the best ML tree...")

                stdout_thread = threading.Thread(target=read_output)
                stdout_thread.start()
                self.current_tree_process.wait()
                stdout_thread.join()

                if self.current_tree_process.returncode != 0:
                    self._append_result(f"[RAxML] Error occurred. Please check the 'Log' tab for details.")
                    return f"[Tree] raxml-ng failed. Please check the 'Log' tab for the full error log."
                
                self._update_tree_ui(1.0, "Done")
                
                final_msg = (
                    f"\n[Tree] ==================================================\n"
                    f"[Tree] SUCCESS! Phylogenetic tree built successfully.\n"
                    f"[Tree] Best Model Used: {best_model}\n"
                    f"[Tree] Result Prefix: {tree_prefix}\n"
                    f"[Tree] All result files are saved in: {work_dir}\n"
                    f"[Tree] ==================================================\n"
                )
                
                with open(work_dir / "final_model.txt", "w") as f:
                    f.write(f"Best Model Selected: {best_model}\n")
                
                self._append_log(final_msg)
                
                def update_results():
                    buf = self.result_textview.get_buffer()
                    buf.set_text(final_msg.strip())
                GLib.idle_add(update_results)

                return f"[Tree] Done."
                
            except Exception as e:
                return f"[Tree] Pipeline Error: {str(e)}"
            finally:
                self.current_tree_process = None

        def on_done(result_message):
            self.build_tree_btn.set_sensitive(True)
            self.run_btn.set_sensitive(True)
            self.stop_tree_btn.set_sensitive(False)
            self._append_log(result_message)
            
            if output_file:
                work_dir = Path(output_file).parent / f"{Path(output_file).stem}_Tree_Workspace"
                support_file = work_dir / "output_tree.raxml.support"
                
                if support_file.exists():
                    self.current_tree_path = str(support_file)
                    if self.visualize_btn:
                        self.visualize_btn.set_sensitive(True)
                        self._append_log(f"[Tree] Unlocked Visualize button. Tree ready: {self.current_tree_path}")
                else:
                    self._append_log("[Tree] Warning: Tree file (.raxml.support) not found. Could not unlock visualize button.")

        threading.Thread(target=lambda: GLib.idle_add(on_done, run_pipeline()), daemon=True).start()

    # ================== 可视化 ==================   
    def _on_visualize_clicked(self, btn):
        if not self.current_tree_path or not os.path.exists(self.current_tree_path):
            self._append_log("[Visualize] Error: Tree file not found. Please build the tree first.")
            return

        btn.set_sensitive(False)
        self._append_log(f"[Visualize] Generating tree visualization from: {self.current_tree_path}...")

        def run_draw():
            try:
                from gntools.tools.tree_visualizer import draw_blast_tree
                output_img = draw_blast_tree(self.current_tree_path)
                
                self._append_log(f"[Visualize] SUCCESS! Image saved to: {output_img}")
                self._append_result(f"Tree visualization generated successfully!\nSaved to: {output_img}")
                
                GLib.idle_add(self._open_visualize_image, output_img)
            except Exception as e:
                self._append_log(f"[Visualize] Error: {str(e)}")
                GLib.idle_add(btn.set_sensitive, True)

        threading.Thread(target=run_draw, daemon=True).start()

    def _open_visualize_image(self, output_img):
        """Open the rendered tree image in the system default image viewer."""
        self.visualize_btn.set_sensitive(True)
        from gntools.tools.tree_visualizer import open_file_with_default_app

        self._append_log("[Visualize] Opening image in the default viewer...")
        open_file_with_default_app(output_img)
        return False

    # ================== 辅助方法 ==================
    def _update_tree_ui(self, fraction, text):
        def update():
            self.tree_progress.set_fraction(fraction)
            self.tree_step_label.set_label(text)
        GLib.idle_add(update)

    def _append_result(self, text):
        def update():
            buf = self.result_textview.get_buffer()
            end_iter = buf.get_end_iter()
            buf.insert(end_iter, text + "\n")
            mark = buf.create_mark(None, buf.get_end_iter(), False)
            self.result_textview.scroll_mark_onscreen(mark)
        GLib.idle_add(update)

    def _stop_process(self, process_type):
        if process_type == "blast" and self.current_blast_process and self.current_blast_process.poll() is None:
            self._append_log("[Stop] Terminating BLAST process...")
            self.current_blast_process.terminate()
        elif process_type == "tree" and self.current_tree_process and self.current_tree_process.poll() is None:
            self._append_log("[Stop] Terminating Tree pipeline...")
            self.current_tree_process.terminate()

    def _append_log(self, text):
        def update():
            buf = self.log_textview.get_buffer()
            end_iter = buf.get_end_iter()
            buf.insert(end_iter, text + "\n")
            mark = buf.create_mark(None, buf.get_end_iter(), False)
            self.log_textview.scroll_mark_onscreen(mark)
        GLib.idle_add(update)

    def _show_results_in_textview(self, text):
        def update():
            if self.result_textview:
                self.result_textview.get_buffer().set_text(text)
        GLib.idle_add(update)

    def _on_output_temp_clicked(self, btn):
        tmp = tempfile.NamedTemporaryFile(delete=False, suffix=".tsv")
        self.output_entry.set_text(tmp.name)
        tmp.close()

    def _detect_sequence_type(self, fasta_path: str) -> str:
        if not fasta_path or not os.path.exists(fasta_path): return "nucl"
        seq_chars = set()
        chars_read = 0
        try:
            with open(fasta_path, "r", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if line.startswith(">"): continue
                    for c in line.strip().upper():
                        if c.isalpha() or c == '*':
                            seq_chars.add(c)
                            chars_read += 1
                    if chars_read > 1000: break
        except Exception: return "nucl"

        if not seq_chars: return "nucl"
        nucl_chars = set("ATCGUNRYKMSWBDHV")
        prot_chars = set("EFILPQZXJO*")
        if seq_chars.intersection(prot_chars): return "prot"
        if seq_chars.issubset(nucl_chars): return "nucl"
        return "prot"

    def _guess_blast_program(self, db_path: str, query_path: str) -> str:
        query_type = self._detect_sequence_type(query_path)
        db_type = "nucl"
        if os.path.exists(db_path + ".pin") or os.path.exists(db_path + ".psq"):
            db_type = "prot"
        if db_type == "nucl":
            return "blastn" if query_type == "nucl" else "tblastn"
        else:
            return "blastx" if query_type == "nucl" else "blastp"


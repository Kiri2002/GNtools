# table_merge.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Merge: join several tables on a key column, a port of TBtools'
# TableMerger.  Duplicate keys can be collapsed first (TableCollasper) and the
# merged output can carry a merged-key column, a file-name header row and NA
# filling for missing files.

import os
import re

from gntools.tools.table_collapse import table_collapse_text

_SEPARATORS = {"tab": "\t", "comma": ",", "space": r"\s+"}


def _java_split(line, separator, keep_trailing=False):
    parts = re.split(separator, line)
    if not keep_trailing:
        while parts and parts[-1] == "":
            parts.pop()
    return parts


def table_merge(files, out_path, key_index=0, separator="tab",
                header=True, comment_prefix="#", na_value="",
                add_file_name_row=True, append_merged_keys=True,
                remove_key_columns=True, append_only=False,
                auto_collapse=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not files:
        raise ValueError("Select at least one table to merge.")
    unique = []
    for path in files:
        if path not in unique:
            unique.append(path)
    files = unique
    for path in files:
        if not os.path.isfile(path):
            raise ValueError(f"Table not found: {path}")
    by_name = {"tab": "\t", "comma": ",", "space": r"\s+"}
    if separator not in by_name:
        raise ValueError(f"Unknown separator: {separator}")
    sep = by_name[separator]
    key_index = int(key_index)
    if key_index < 0:
        raise ValueError("The key column index must not be negative.")

    headers = {}
    column_counts = {}
    collapsed = {}
    merged = {}
    first_file = files[0]
    for path in files:
        try:
            with open(path, "r", encoding="utf-8", errors="replace",
                      newline=None) as handle:
                text = handle.read()
        except OSError as error:
            raise ValueError(f"Cannot read {path}: {error}") from None
        lines = text.splitlines()
        seen = set()
        duplicate = False
        max_columns = 0
        for line in lines:
            if line.startswith(comment_prefix):
                continue
            columns = _java_split(line, sep, keep_trailing=True)
            if key_index >= len(columns):
                raise ValueError(
                    f"Values in key column {key_index} are missing in "
                    f"{os.path.basename(path)}."
                )
            if columns[key_index] in seen:
                duplicate = True
            seen.add(columns[key_index])
            max_columns = max(max_columns, len(columns))
        if duplicate:
            if not auto_collapse:
                raise ValueError(
                    "Duplicate keys are not unique in "
                    f"{os.path.basename(path)}; enable auto-collapse."
                )
            collapsed_text = table_collapse_text(
                text, key_index=key_index, separator=re.escape(sep),
                header=header, comment_prefix=comment_prefix,
                na_value=na_value,
            )
            lines = collapsed_text.splitlines()
            max_columns = 0
            for line in lines:
                columns = _java_split(line, sep, keep_trailing=True)
                max_columns = max(max_columns, len(columns))
            log(f"[Merge] Collapsed duplicate keys in "
                f"{os.path.basename(path)}")
        column_counts[path] = max_columns
        data_start = 0
        if header:
            for index, line in enumerate(lines):
                if line.startswith(comment_prefix):
                    continue
                header_line = line
                count = len(_java_split(line, sep, keep_trailing=True))
                while count < max_columns:
                    header_line += sep
                    count += 1
                headers[path] = header_line
                data_start = index + 1
                break
        for line in lines[data_start:]:
            if line.startswith(comment_prefix):
                continue
            columns = _java_split(line, sep, keep_trailing=True)
            for _missing in range(len(columns), max_columns):
                line += sep
            columns = _java_split(line, sep, keep_trailing=True)
            if key_index >= len(columns):
                continue
            merged.setdefault(columns[key_index], {})[path] = line

    def strip_key(line, keep_trailing=True):
        columns = _java_split(line, sep, keep_trailing=keep_trailing)
        if key_index >= len(columns):
            return line
        kept = [value for index, value in enumerate(columns)
                if index != key_index]
        return sep.join(kept)

    output = []
    if add_file_name_row:
        cells = []
        for path in files:
            index = 0
            for column in range(column_counts[path]):
                if not remove_key_columns or column != key_index:
                    cells.append(f"{os.path.basename(path)}.V{index}")
                index += 1
        row = sep.join(cells)
        if append_merged_keys:
            row = "MergedKey" + sep + row
        output.append(row)
    if headers:
        cells = []
        for path in files:
            if path in headers:
                if remove_key_columns:
                    cells.append(strip_key(headers[path], keep_trailing=False))
                else:
                    cells.append(headers[path])
            else:
                count = column_counts[path] - (1 if remove_key_columns
                                               else 0)
                cells.extend([na_value] * count)
        row = sep.join(cells)
        if append_merged_keys:
            row = "MergedKey" + sep + row
        output.append(row)
    for key, per_file in merged.items():
        if append_only and first_file not in per_file:
            continue
        cells = []
        for path in files:
            if path in per_file:
                line = per_file[path]
                cells.append(strip_key(line) if remove_key_columns else line)
            else:
                count = column_counts[path] - (1 if remove_key_columns
                                               else 0)
                cells.extend([na_value] * count)
        row = sep.join(cells)
        if append_merged_keys:
            row = key + sep + row
        output.append(row)
    result = "".join(line + "\n" for line in output)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[Merge] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableMergeController(GxfPageController):
    def setup(self):
        self.files_textview = self.builder.get_object("files_textview")
        self.add_files_btn = self.builder.get_object("add_files_btn")
        self.key_spin = self.builder.get_object("key_spin")
        self.sep_dropdown = self.builder.get_object("sep_dropdown")
        self.header_check = self.builder.get_object("header_check")
        self.comment_entry = self.builder.get_object("comment_entry")
        self.na_entry = self.builder.get_object("na_entry")
        self.filename_check = self.builder.get_object("filename_check")
        self.mergekey_check = self.builder.get_object("mergekey_check")
        self.rmkey_check = self.builder.get_object("rmkey_check")
        self.appendonly_check = self.builder.get_object("appendonly_check")
        self.collapse_check = self.builder.get_object("collapse_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Merged Table",
        )
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_drop)
        self.files_textview.add_controller(target)
        self.add_files_btn.connect("clicked", self._on_add_files)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _append_files(self, paths):
        if not paths:
            return
        buffer = self.files_textview.get_buffer()
        existing = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        lines = [line for line in existing.splitlines() if line]
        for path in paths:
            if path not in lines:
                lines.append(path)
        buffer.set_text("\n".join(lines))

    def _on_add_files(self, _button):
        dialog = Gtk.FileDialog()
        dialog.set_title("Select Tables to Merge")
        dialog.open_multiple(
            self.window, None, self._on_add_files_done
        )

    def _on_add_files_done(self, dialog, result):
        try:
            files = dialog.open_multiple_finish(result)
        except Exception:
            return
        paths = []
        for index in range(files.get_n_items()):
            path = files.get_item(index).get_path()
            if path:
                paths.append(path)
        self._append_files(paths)

    def _on_drop(self, _target, value, _x, _y):
        try:
            paths = [f.get_path() for f in value.get_files() if f.get_path()]
        except Exception:
            return False
        self._append_files(paths)
        return True

    def _files(self):
        buffer = self.files_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_run_clicked(self, _button):
        files = self._files()
        if not files:
            self._append_log("[Merge] Error: add at least one table.")
            return
        missing = [path for path in files if not os.path.isfile(path)]
        if missing:
            self._append_log(
                f"[Merge] Error: file not found: {missing[0]}"
            )
            return
        out_path = self.output_entry.get_text().strip()
        if not out_path or os.path.isdir(out_path):
            directory = out_path or os.path.dirname(files[0]) or "."
            out_path = os.path.join(directory, "MergedTable.tsv")
        separators = ("tab", "comma", "space")
        chosen = self.sep_dropdown.get_selected()
        separator = separators[chosen] if 0 <= chosen < 3 else "tab"
        self._append_log(f"[Merge] Merging {len(files)} table(s) ...")

        def done(_result, error):
            if error is not None:
                self._append_log(f"[Merge] Error: {error}")
                self._set_result(f"# Table Merge\n\nError:\n{error}\n")
                return
            self._append_log("[Merge] Done.")
            self._set_result(
                "# Table Merge\n"
                f"Tables: {len(files)}\n"
                f"Key column: {int(self.key_spin.get_value())}\n"
                f"Separator: {separator}\n"
                f"Output: {out_path}\n"
            )

        self.run_in_background(
            lambda: table_merge(
                files, out_path,
                key_index=int(self.key_spin.get_value()),
                separator=separator,
                header=self.header_check.get_active(),
                comment_prefix=self.comment_entry.get_text(),
                na_value=self.na_entry.get_text(),
                add_file_name_row=self.filename_check.get_active(),
                append_merged_keys=self.mergekey_check.get_active(),
                remove_key_columns=self.rmkey_check.get_active(),
                append_only=self.appendonly_check.get_active(),
                auto_collapse=self.collapse_check.get_active(),
                log=self._append_log,
            ),
            done,
        )

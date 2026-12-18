# table_collapse.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Collapse: merge rows sharing a key, joining each column's values with
# semicolons, a port of TBtools' TableCollasper.

import os
import re


def table_collapse_text(text, key_index=0, separator="\\t",
                        header=True, comment_prefix="#", na_value="NA",
                        remove_empty=True, remove_duplicate=True,
                        only_retain_first=False, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    lines = text.splitlines()
    header_line = ""
    max_columns = 0
    start = 0
    if header:
        while start < len(lines):
            line = lines[start]
            start += 1
            if line.startswith(comment_prefix):
                continue
            header_line = line
            max_columns = len(re.split(separator, line))
            break
    for line in lines[start:]:
        max_columns = max(
            max_columns, len(re.split(separator, line))
        )
    start = 0
    if header:
        while start < len(lines):
            line = lines[start]
            start += 1
            if line.startswith(comment_prefix):
                continue
            header_line = line
            break
    rows = {}
    for line in lines[start:]:
        columns = re.split(separator, line)
        if len(columns) <= key_index:
            log(f"[Collapse] Skip short line: {line[:60]!r}")
            continue
        key = columns[key_index]
        if key in rows:
            if only_retain_first:
                continue
            original = rows[key]
            for index in range(max_columns):
                if index == key_index:
                    continue
                value = columns[index] if len(columns) > index else na_value
                original[index] = original[index] + ";" + value
            continue
        row = [
            columns[index] if len(columns) > index else na_value
            for index in range(max_columns)
        ]
        rows[key] = row
    output = []
    if header:
        output.append(header_line)
    for row in rows.values():
        cells = []
        for value in row:
            parts = value.split(";")
            seen = set()
            kept = []
            for part in parts:
                if remove_empty and part == "":
                    continue
                if remove_duplicate and part in seen:
                    continue
                seen.add(part)
                kept.append(part)
            cells.append(";".join(kept) if kept else na_value)
        output.append("\t".join(cells))
    return "".join(line + "\n" for line in output)


def table_collapse(in_path, out_path=None, **options):
    log = options.get("log")
    if log is None:
        log = lambda message: None  # noqa: E731
        options["log"] = log
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text = handle.read()
    result = table_collapse_text(text, **options)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[Collapse] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableCollapseController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.key_spin = self.builder.get_object("key_spin")
        self.sep_entry = self.builder.get_object("sep_entry")
        self.comment_entry = self.builder.get_object("comment_entry")
        self.na_entry = self.builder.get_object("na_entry")
        self.header_check = self.builder.get_object("header_check")
        self.empty_check = self.builder.get_object("empty_check")
        self.dup_check = self.builder.get_object("dup_check")
        self.first_check = self.builder.get_object("first_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Collapsed Table",
        )
        for entry in (self.input_entry, self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, _target, value, _x, _y, entry):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if path:
            entry.set_text(path)
            return True
        return False

    def _on_run_clicked(self, _button):
        in_path = self.input_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log("[Collapse] Error: select an input table file.")
            return
        out_path = self.output_entry.get_text().strip()
        self._append_log(f"[Collapse] Collapsing {in_path} ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[Collapse] Error: {error}")
                self._set_result(f"# Table Collapse\n\nError:\n{error}\n")
                return
            self._append_log("[Collapse] Done.")
            heading = "# Table Collapse\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: table_collapse(
                in_path, out_path or None,
                key_index=int(self.key_spin.get_value()),
                separator=self.sep_entry.get_text() or "\\t",
                header=self.header_check.get_active(),
                comment_prefix=self.comment_entry.get_text(),
                na_value=self.na_entry.get_text() or "NA",
                remove_empty=self.empty_check.get_active(),
                remove_duplicate=self.dup_check.get_active(),
                only_retain_first=self.first_check.get_active(),
                log=self._append_log,
            ),
            done,
        )

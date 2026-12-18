# table_row_manipulate.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Row Manipulate: extract or filter rows by a value list, a port of
# TBtools' TableRowManipulator.  It reproduces the Java behaviour, including
# the sort-by-list ordering and the numeric conditions comparing only the
# first list value.

import gzip
import os
import re

SEPARATORS = {"tab": "\t", "comma": ",", "space": r"\s+"}
CONDITIONS = ("Match", "Contain", "Equal", "Bigger", "Smaller")
MODES = ("Extract", "Filter")


def _open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace",
                         newline=None)
    return open(path, "r", encoding="utf-8", errors="replace", newline=None)


def _split(line, separator):
    parts = re.split(separator, line)
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def _numeric_match(value, target, condition):
    try:
        number = float(value)
        bound = float(target)
    except ValueError:
        return False
    if condition == "Bigger":
        return number > bound
    if condition == "Smaller":
        return number < bound
    return number == bound


def table_row_manipulate_text(text, id_list, selected_column,
                              separator="tab", contain_header=True,
                              case_sensitive=True, regex=False,
                              sort_by_id=True, condition="Match",
                              mode="Extract", comment_prefix="#", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    condition = condition.capitalize()
    mode = mode.capitalize()
    if condition not in CONDITIONS:
        raise ValueError(f"Unknown condition: {condition}")
    if mode not in MODES:
        raise ValueError(f"Unknown mode: {mode}")
    sep = SEPARATORS[separator]
    lines = text.splitlines()
    selected_index = 0
    output = []
    start = 0
    if contain_header:
        while start < len(lines):
            line = lines[start]
            start += 1
            if not line.strip() or line.startswith(comment_prefix):
                continue
            columns = _split(line, sep)
            output.append(line)
            for index, name in enumerate(columns):
                if name == selected_column:
                    selected_index = index
                    break
            break
    else:
        name = selected_column
        if name.startswith("Column"):
            parts = re.split(r"\s+", name)
            name = parts[1] if len(parts) > 1 else "0"
        selected_index = int(name)

    patterns = []
    if not case_sensitive:
        patterns = [(re.compile(value, re.IGNORECASE), value)
                    for value in id_list]
    elif regex:
        patterns = [(re.compile(value), value) for value in id_list]
    required = set(id_list) if (case_sensitive and not regex) else set()
    id2lines = {}
    for line in lines[start:]:
        if not line.strip() or line.startswith(comment_prefix):
            continue
        columns = _split(line, sep)
        if selected_index >= len(columns):
            log(f"[RowManipulate] Skip short line: {line[:60]!r}")
            continue
        value = columns[selected_index]
        hit = ""
        matched = False
        if condition == "Match":
            if case_sensitive and not regex:
                if value in required:
                    matched = True
                    hit = value
            else:
                for pattern, source in patterns:
                    if pattern.fullmatch(value):
                        matched = True
                        hit = source
                        break
        elif condition == "Contain":
            if case_sensitive and not regex:
                for entry in id_list:
                    if entry in value:
                        matched = True
                        hit = entry
                        break
            else:
                for pattern, source in patterns:
                    if pattern.search(value):
                        matched = True
                        hit = source
                        break
        else:
            if id_list and _numeric_match(value, id_list[0], condition):
                matched = True
                hit = id_list[0]
        if mode == "Extract":
            if not matched:
                continue
            if sort_by_id:
                id2lines.setdefault(hit, []).append(line)
            else:
                output.append(line)
        else:
            if not matched:
                output.append(line)
    if sort_by_id and mode == "Extract":
        for entry in id_list:
            for line in id2lines.get(entry, []):
                output.append(line)
    return "".join(line + "\n" for line in output)


def table_row_manipulate(in_path, id_list, selected_column, out_path=None,
                         separator="tab", contain_header=True,
                         case_sensitive=True, regex=False, sort_by_id=True,
                         condition="Match", mode="Extract",
                         comment_prefix="#", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    with _open_text(in_path) as handle:
        text = handle.read()
    result = table_row_manipulate_text(
        text, id_list, selected_column, separator=separator,
        contain_header=contain_header, case_sensitive=case_sensitive,
        regex=regex, sort_by_id=sort_by_id, condition=condition,
        mode=mode, comment_prefix=comment_prefix, log=log,
    )
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[RowManipulate] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableRowManipulateController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.column_entry = self.builder.get_object("column_entry")
        self.sep_dropdown = self.builder.get_object("sep_dropdown")
        self.cond_dropdown = self.builder.get_object("cond_dropdown")
        self.mode_dropdown = self.builder.get_object("mode_dropdown")
        self.comment_entry = self.builder.get_object("comment_entry")
        self.header_check = self.builder.get_object("header_check")
        self.case_check = self.builder.get_object("case_check")
        self.regex_check = self.builder.get_object("regex_check")
        self.sort_check = self.builder.get_object("sort_check")
        self.ids_textview = self.builder.get_object("ids_textview")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Selected Rows",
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

    def _ids(self):
        buffer = self.ids_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line for line in text.splitlines() if line]

    def _on_run_clicked(self, _button):
        in_path = self.input_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                "[RowManipulate] Error: select an existing table file."
            )
            return
        ids = self._ids()
        if not ids:
            self._append_log(
                "[RowManipulate] Error: list at least one ID or value."
            )
            return
        column = self.column_entry.get_text().strip()
        if not column:
            self._append_log(
                "[RowManipulate] Error: name the selected column."
            )
            return
        separators = ("tab", "comma", "space")
        chosen = self.sep_dropdown.get_selected()
        separator = separators[chosen] if 0 <= chosen < 3 else "tab"
        condition = CONDITIONS[
            self.cond_dropdown.get_selected()
            if 0 <= self.cond_dropdown.get_selected() < len(CONDITIONS)
            else 0
        ]
        mode = MODES[
            self.mode_dropdown.get_selected()
            if 0 <= self.mode_dropdown.get_selected() < len(MODES)
            else 0
        ]
        out_path = self.output_entry.get_text().strip()
        self._append_log(
            f"[RowManipulate] {mode} rows by {condition} on {column} ..."
        )

        def done(result, error):
            if error is not None:
                self._append_log(f"[RowManipulate] Error: {error}")
                self._set_result(
                    f"# Table Row Manipulate\n\nError:\n{error}\n"
                )
                return
            self._append_log("[RowManipulate] Done.")
            heading = "# Table Row Manipulate\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: table_row_manipulate(
                in_path, ids, column, out_path or None,
                separator=separator,
                contain_header=self.header_check.get_active(),
                case_sensitive=self.case_check.get_active(),
                regex=self.regex_check.get_active(),
                sort_by_id=self.sort_check.get_active(),
                condition=condition, mode=mode,
                comment_prefix=self.comment_entry.get_text(),
                log=self._append_log,
            ),
            done,
        )

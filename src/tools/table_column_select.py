# table_column_select.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Column(Simple) Manipulate: keep only the listed columns, a port of
# TBtools' TableColManipulator.

import gzip
import os
import re

SEPARATORS = {"tab": "\t", "comma": ",", "space": r"\s+"}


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


def table_column_select_text(text, selected_columns, separator="tab",
                             contain_header=True, comment_prefix="#",
                             log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    sep = SEPARATORS[separator]
    lines = text.splitlines()
    indices = []
    start = 0
    output = []
    if contain_header:
        while start < len(lines):
            line = lines[start]
            start += 1
            if not line.strip() or line.startswith(comment_prefix):
                continue
            columns = _split(line, sep)
            positions = {
                name: index for index, name in enumerate(columns)
            }
            missing = [
                name for name in selected_columns if name not in positions
            ]
            if missing:
                raise ValueError(
                    "Unknown column name(s): " + ", ".join(missing)
                )
            indices = [positions[name] for name in selected_columns]
            output.append("\t".join(columns[index] for index in indices))
            break
    else:
        for name in selected_columns:
            if not name.startswith("Column"):
                log(f"[ColumnSelect] Ignore unnamed column: {name!r}")
                continue
            parts = re.split(r"\s+", name)
            try:
                indices.append(int(parts[1]))
            except (IndexError, ValueError):
                log(f"[ColumnSelect] Ignore malformed column: {name!r}")
    if not indices:
        raise ValueError("No column was selected.")
    for line in lines[start:]:
        if not line.strip() or line.startswith(comment_prefix):
            continue
        columns = _split(line, sep)
        try:
            cells = [columns[index] for index in indices]
        except IndexError:
            log(f"[ColumnSelect] Skip short line: {line[:60]!r}")
            continue
        output.append("\t".join(cells))
    return "".join(line + "\n" for line in output)


def table_column_select(in_path, selected_columns, out_path=None,
                        separator="tab", contain_header=True,
                        comment_prefix="#", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    with _open_text(in_path) as handle:
        text = handle.read()
    result = table_column_select_text(
        text, selected_columns, separator=separator,
        contain_header=contain_header, comment_prefix=comment_prefix,
        log=log,
    )
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[ColumnSelect] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableColumnSelectController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.sep_dropdown = self.builder.get_object("sep_dropdown")
        self.comment_entry = self.builder.get_object("comment_entry")
        self.header_check = self.builder.get_object("header_check")
        self.columns_textview = self.builder.get_object("columns_textview")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Selected Columns",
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

    def _selected_columns(self):
        buffer = self.columns_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_run_clicked(self, _button):
        in_path = self.input_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                "[ColumnSelect] Error: select an existing table file."
            )
            return
        columns = self._selected_columns()
        if not columns:
            self._append_log(
                "[ColumnSelect] Error: list at least one column name."
            )
            return
        out_path = self.output_entry.get_text().strip()
        separators = ("tab", "comma", "space")
        chosen = self.sep_dropdown.get_selected()
        separator = separators[chosen] if 0 <= chosen < 3 else "tab"
        self._append_log(
            f"[ColumnSelect] Keeping {len(columns)} column(s) of {in_path} ..."
        )

        def done(result, error):
            if error is not None:
                self._append_log(f"[ColumnSelect] Error: {error}")
                self._set_result(
                    f"# Table Column(Simple) Manipulate\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ColumnSelect] Done.")
            heading = "# Table Column(Simple) Manipulate\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: table_column_select(
                in_path, columns, out_path or None, separator=separator,
                contain_header=self.header_check.get_active(),
                comment_prefix=self.comment_entry.get_text(),
                log=self._append_log,
            ),
            done,
        )

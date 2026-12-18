# table_append.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Append: append matching rows of a second table to a first table, a port
# of TBtools' TableAppend.

import os


def _split(line):
    parts = line.split("\t")
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def build_key_map(lines, key_index, skip_index, source_name="second table",
                  log=None):
    """Builds key -> tab-joined value, skipping ``skip_index``.

    TBtools skips ``colIndex_1`` (the *first* table's key column) when joining
    the second table's values, even though ``colIndex_2`` is the key.  That
    quirk is reproduced deliberately.
    """
    if log is None:
        log = lambda message: None  # noqa: E731
    mapping = {}
    for line in lines:
        columns = _split(line)
        if len(columns) <= key_index:
            log(
                f"[Append] Warning: {source_name} has fewer than "
                f"{key_index + 1} columns: {line[:60]!r}"
            )
            continue
        values = [
            column for index, column in enumerate(columns)
            if index != skip_index
        ]
        joined = "\t".join(values)
        key = columns[key_index]
        if key in mapping:
            mapping[key] = mapping[key] + ";" + joined
        else:
            mapping[key] = joined
    return mapping


def table_append_text(text1, text2, index1, index2, log=None):
    """Returns the appended table exactly as TableAppend writes it."""
    if log is None:
        log = lambda message: None  # noqa: E731
    mapping = build_key_map(
        text2.splitlines(), index2, index1,
        source_name="second table", log=log,
    )
    output = []
    for line in text1.splitlines():
        columns = _split(line)
        if len(columns) <= index1:
            log(
                "[Append] Warning: first table has fewer than "
                f"{index1 + 1} columns: {line[:60]!r}"
            )
            continue
        output.append(
            line + "\t" + mapping.get(columns[index1], "")
        )
    return "".join(line + "\n" for line in output)


def table_append(in1, in2, index1, index2, out_path=None, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    for path, label in ((in1, "First"), (in2, "Second")):
        if not os.path.isfile(path):
            raise ValueError(f"{label} table not found: {path}")
    with open(in1, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text1 = handle.read()
    with open(in2, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text2 = handle.read()
    result = table_append_text(text1, text2, index1, index2, log=log)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[Append] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableAppendController(GxfPageController):
    def setup(self):
        self.input1_entry = self.builder.get_object("input1_entry")
        self.input1_btn = self.builder.get_object("input1_btn")
        self.input2_entry = self.builder.get_object("input2_entry")
        self.input2_btn = self.builder.get_object("input2_btn")
        self.index1_spin = self.builder.get_object("index1_spin")
        self.index2_spin = self.builder.get_object("index2_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input1_btn, self.input1_entry, self.window,
            mode="open", title="Select First Table",
        )
        bind_file_chooser(
            self.input2_btn, self.input2_entry, self.window,
            mode="open", title="Select Second Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Appended Table",
        )
        for entry in (self.input1_entry, self.input2_entry,
                      self.output_entry):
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
        in1 = self.input1_entry.get_text().strip()
        in2 = self.input2_entry.get_text().strip()
        if not in1 or not os.path.isfile(in1):
            self._append_log(
                "[Append] Error: select the first table file."
            )
            return
        if not in2 or not os.path.isfile(in2):
            self._append_log(
                "[Append] Error: select the second table file."
            )
            return
        out_path = self.output_entry.get_text().strip()
        index1 = int(self.index1_spin.get_value())
        index2 = int(self.index2_spin.get_value())
        self._append_log(
            f"[Append] {in1} (key {index1}) <- {in2} (key {index2}) ..."
        )

        def done(result, error):
            if error is not None:
                self._append_log(f"[Append] Error: {error}")
                self._set_result(f"# Table Append\n\nError:\n{error}\n")
                return
            self._append_log("[Append] Done.")
            heading = "# Table Append\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: table_append(
                in1, in2, index1, index2, out_path or None,
                log=self._append_log,
            ),
            done,
        )

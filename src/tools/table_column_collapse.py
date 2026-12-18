# table_column_collapse.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Column Collapse: aggregate the columns of a value matrix into groups,
# a port of TBtools' TableColCollaspe.  Sample order follows java.util.HashSet
# so floating-point sums are bit-identical.

import math
import os

from gntools.tools.blast_xml_tables import _java_double_to_string
from gntools.tools.java_collections import JavaHashSet

TYPES = ("Mean", "Sum", "Max", "Min", "Var", "Std")


def _get_sum(values):
    total = 0.0
    for value in values:
        if math.isnan(value):
            continue
        total += value
    return total


def _get_mean(values):
    if not values:
        return float("nan")
    size = sum(1 for value in values if not math.isnan(value))
    if size == 0:
        size = 1
    return _get_sum(values) / float(size)


def _get_max(values):
    if not values:
        return float("nan")
    maximum = values[0]
    for value in values:
        if math.isnan(value) or not maximum < value:
            continue
        maximum = value
    return maximum


def _get_min(values):
    if not values:
        return float("nan")
    minimum = values[0]
    for value in values:
        if not minimum > value:
            continue
        minimum = value
    return minimum


def _get_var(values):
    if not values:
        return float("nan")
    mean = _get_mean(values)
    squares = [(value - mean) * (value - mean) for value in values]
    return _get_sum(squares) / float(len(squares) - 1)


def _get_sd(values):
    if not values:
        return float("nan")
    mean = _get_mean(values)
    squares = []
    reported = False
    for value in values:
        if not reported and math.isnan(value):
            reported = True
            continue
        squares.append((value - mean) * (value - mean))
    total = _get_sum(squares)
    if total == 0.0:
        return 0.0
    return math.sqrt(total / float(len(squares) - 1))


_AGGREGATORS = {
    "Mean": _get_mean,
    "Sum": _get_sum,
    "Max": _get_max,
    "Min": _get_min,
    "Var": _get_var,
    "Std": _get_sd,
}


def table_column_collapse_text(text, group_text, collapse_type="Mean",
                               log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if collapse_type not in _AGGREGATORS:
        raise ValueError(f"Unknown collapse type: {collapse_type}")
    group2samples = {}
    for line in group_text.splitlines():
        columns = line.split("\t")
        if len(columns) < 2:
            log(f"[ColCollapse] Skip map line: {line[:60]!r}")
            continue
        sample, group = columns[0], columns[1]
        if group not in group2samples:
            group2samples[group] = JavaHashSet()
        group2samples[group].add(sample)
    lines = text.splitlines()
    if not lines:
        raise ValueError("The input table is empty.")
    col_names = lines[0].split("\t")
    sample2column = {name: index for index, name in enumerate(col_names)}
    aggregate = _AGGREGATORS[collapse_type]
    header = "\t" + "\t".join(group2samples.keys())
    output = [header]
    for line in lines[1:]:
        columns = line.split("\t")
        gene = columns[0]
        cells = []
        for group, samples in group2samples.items():
            values = []
            for sample in samples:
                if sample not in sample2column:
                    raise ValueError(
                        f"Sample {sample!r} is not a column of the table."
                    )
                values.append(
                    float(columns[sample2column[sample]])
                )
            cells.append(_java_double_to_string(aggregate(values)))
        output.append(gene + "\t" + "\t".join(cells))
    return "".join(line + "\n" for line in output)


def table_column_collapse(in_path, group_path, out_path=None,
                          collapse_type="Mean", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    for path, label in ((in_path, "Input table"), (group_path, "Group map")):
        if not os.path.isfile(path):
            raise ValueError(f"{label} not found: {path}")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text = handle.read()
    with open(group_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        group_text = handle.read()
    result = table_column_collapse_text(
        text, group_text, collapse_type=collapse_type, log=log
    )
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[ColCollapse] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableColumnCollapseController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.group_entry = self.builder.get_object("group_entry")
        self.group_btn = self.builder.get_object("group_btn")
        self.type_dropdown = self.builder.get_object("type_dropdown")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.group_btn, self.group_entry, self.window,
            mode="open", title="Select Sample-to-Group Map",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Collapsed Table",
        )
        for entry in (self.input_entry, self.group_entry,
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
        in_path = self.input_entry.get_text().strip()
        group_path = self.group_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                "[ColCollapse] Error: select an input table file."
            )
            return
        if not group_path or not os.path.isfile(group_path):
            self._append_log(
                "[ColCollapse] Error: select a sample-to-group map."
            )
            return
        out_path = self.output_entry.get_text().strip()
        chosen = self.type_dropdown.get_selected()
        collapse_type = TYPES[chosen] if 0 <= chosen < len(TYPES) else "Mean"
        self._append_log(
            f"[ColCollapse] Collapsing {in_path} by {collapse_type} ..."
        )

        def done(result, error):
            if error is not None:
                self._append_log(f"[ColCollapse] Error: {error}")
                self._set_result(
                    f"# Table Column Collapse\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ColCollapse] Done.")
            heading = "# Table Column Collapse\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: table_column_collapse(
                in_path, group_path, out_path or None,
                collapse_type=collapse_type, log=self._append_log,
            ),
            done,
        )

# qpcr_summary.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Simple q-PCR Summary: 2^-ddCt summary from a name/control Ct/gene Ct table.

import math
import os
import re

from gntools.tools.blast_xml_tables import _java_double_to_string

NUMBER_PATTERN = re.compile(r"[\d. ]+")


def _mean(values):
    total = 0.0
    for value in values:
        total += value
    return total / len(values)


def _sd(values):
    mean = _mean(values)
    total = 0.0
    for value in values:
        difference = value - mean
        total += difference * difference
    if total == 0.0:
        return 0.0
    return (total / (len(values) - 1)) ** 0.5


def qpcr_summary(input_path, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(input_path):
        raise ValueError(f"q-PCR table not found: {input_path}")
    groups = {}
    order = []
    with open(input_path, "r", encoding="utf-8",
              errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line:
                continue
            columns = line.split("\t")
            while columns and columns[-1] == "":
                columns.pop()
            if len(columns) < 3:
                log(f"[qPCR] Skip: {line}")
                continue
            if not (NUMBER_PATTERN.fullmatch(columns[1])
                    and NUMBER_PATTERN.fullmatch(columns[2])):
                log(f"[qPCR] Skip: {line}")
                continue
            try:
                control = float(columns[1].strip())
                experiment = float(columns[2].strip())
            except ValueError:
                log(f"[qPCR] Skip: {line}")
                continue
            name = columns[0]
            if name not in groups:
                groups[name] = []
                order.append(name)
            groups[name].append((control, experiment))
    if not order:
        raise ValueError("No usable q-PCR rows were found.")
    delta_ct = {}
    for name in order:
        rows = groups[name]
        mean_control = _mean([control for control, _exp in rows])
        delta_ct[name] = [experiment - mean_control
                          for _control, experiment in rows]
    reference = _mean(delta_ct[order[0]])
    results = {}
    for name in order:
        powers = [math.pow(2.0, -(value - reference))
                  for value in delta_ct[name]]
        results[name] = (_mean(powers), _sd(powers))
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("Sample\tMean\tStdev\n")
        for name in order:
            mean, sd = results[name]
            writer.write(name + "\t" + _java_double_to_string(mean)
                         + "\t" + _java_double_to_string(sd) + "\n")
    log(f"[qPCR] {len(order)} sample(s), "
        f"{sum(len(rows) for rows in groups.values())} measurement(s)")
    log(f"[qPCR] Wrote {out_path}")
    return {"out_path": out_path, "samples": len(order)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class QpcrSummaryController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select q-PCR Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save q-PCR Summary",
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
        table = self.input_entry.get_text().strip()
        if not table or not os.path.isfile(table):
            self._append_log(
                "[qPCR] Error: select a q-PCR result table."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table) or "."
            output = os.path.join(directory, "qPCR_Summary.tab")
        self._append_log(f"[qPCR] Summarising {table} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[qPCR] Error: {error}")
                self._set_result(
                    f"# Simple q-PCR Summary\n\nError:\n{error}\n"
                )
                return
            self._append_log("[qPCR] Done.")
            with open(stats["out_path"], "r", encoding="utf-8") as handle:
                preview = handle.read(100000)
            self._set_result(
                "# Simple q-PCR Summary\n"
                f"Samples: {stats['samples']}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: qpcr_summary(table, output, log=self._append_log),
            done,
        )

# tau_calc.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Tissue Specificity Index (TAU) Calc: port of TBtools' TAUCalc.

import os
import re

_NUMBER = re.compile(r"[-+.eE\d]+")


def _java_double(value):
    from gntools.tools.blast_xml_tables import _java_double_to_string

    return _java_double_to_string(value)


def _is_number(value):
    return bool(_NUMBER.fullmatch(value.strip()))


def tau(values):
    """TAU index for non-negative values; NaN when a value is invalid."""
    numbers = []
    maximum = float("-inf")
    for value in values:
        if not _is_number(value):
            return float("nan")
        number = float(value)
        if number < 0.0:
            return float("nan")
        maximum = max(maximum, number)
        numbers.append(number)
    if maximum == 0.0:
        return 0.0
    if len(numbers) == 1:
        return float("nan")
    total = 0.0
    for number in numbers:
        total += 1.0 - number / maximum
    return total / float(len(values) - 1)


def tau_table(text, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    lines = text.splitlines()
    if not lines:
        raise ValueError("The expression matrix is empty.")
    col_names = lines[0].split("\t")
    output = ["Preferred Sample\tTAU Index\t" + "\t".join(col_names)]
    for line in lines[1:]:
        columns = line.split("\t")
        tau_index = tau(columns[1:])
        preferred = "NA"
        invalid = False
        max_value = float("-inf")
        max_index = -1
        for index in range(1, len(columns)):
            if not _is_number(columns[index]):
                invalid = True
                break
            value = float(columns[index])
            if max_value < value:
                max_value = value
                max_index = index
        if invalid:
            log(f"[TAU] Invalid value in line: {line[:60]!r}")
            output.append("NA\tNA\t" + line)
            continue
        preferred = col_names[max_index]
        row = preferred + "\t" + _java_double(tau_index) + "\t" + line
        output.append(row)
    return "".join(line + "\n" for line in output)


def tau_calc(in_path, out_path=None, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text = handle.read()
    result = tau_table(text, log=log)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[TAU] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TauCalcController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Expression Matrix",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save TAU Table",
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
            self._append_log("[TAU] Error: select an existing matrix file.")
            return
        out_path = self.output_entry.get_text().strip()
        self._append_log(f"[TAU] Computing TAU for {in_path} ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[TAU] Error: {error}")
                self._set_result(f"# TAU Calc\n\nError:\n{error}\n")
                return
            self._append_log("[TAU] Done.")
            heading = "# TAU Calc\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: tau_calc(in_path, out_path or None,
                             log=self._append_log),
            done,
        )

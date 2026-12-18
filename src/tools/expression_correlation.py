# expression_correlation.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Expression Correlation Calc: Pearson correlation matrix of the sample
# columns of an expression matrix, formatted like TBtools.

import math
import os
from decimal import Decimal, ROUND_HALF_EVEN


def _mean(values):
    total = 0.0
    for value in values:
        if not math.isnan(value):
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
    return math.sqrt(total / (len(values) - 1))


def _covariance(first, second):
    mean_x = _mean(first)
    mean_y = _mean(second)
    total = 0.0
    for index in range(len(first)):
        total += (first[index] - mean_x) * (second[index] - mean_y)
    return total / (len(first) - 1)


def pearson(first, second):
    return _covariance(first, second) / (_sd(first) * _sd(second))


def java_decimal(value):
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "Infinity" if value > 0 else "-Infinity"
    quantized = Decimal(value).quantize(
        Decimal("0.0001"), rounding=ROUND_HALF_EVEN
    )
    text = format(quantized, "f")
    negative = text.startswith("-")
    if negative:
        text = text[1:]
    if "." not in text:
        text += ".0"
    integer, fraction = text.split(".", 1)
    fraction = fraction.rstrip("0") or "0"
    if integer == "0":
        integer = ""
    return ("-" if negative else "") + integer + "." + fraction


def expression_correlation(matrix_path, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(matrix_path):
        raise ValueError(f"Matrix not found: {matrix_path}")
    with open(matrix_path, "r", encoding="utf-8",
              errors="replace") as handle:
        header = handle.readline().rstrip("\r\n")
        columns = header.split("\t")
        while columns and columns[-1] == "":
            columns.pop()
        if len(columns) < 2:
            raise ValueError("The matrix needs a header and at least one sample.")
        samples = columns[1:]
        values = [[] for _sample in samples]
        rows = 0
        for line in handle:
            line = line.rstrip("\r\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < len(columns):
                raise ValueError(
                    f"Row has {len(fields)} column(s), expected {len(columns)}"
                )
            rows += 1
            for index in range(len(samples)):
                values[index].append(float(fields[index + 1]))
    if not rows:
        raise ValueError("The matrix has no data rows.")
    matrix = [[pearson(first, second) for second in values]
              for first in values]
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("\t" + "\t".join(samples) + "\n")
        for index, sample in enumerate(samples):
            writer.write(sample + "\t" + "\t".join(
                java_decimal(value) for value in matrix[index]
            ) + "\n")
    log(f"[ExprCorr] {rows} gene(s), {len(samples)} sample(s)")
    log(f"[ExprCorr] Wrote {out_path}")
    return {"out_path": out_path, "samples": len(samples), "genes": rows}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class ExpressionCorrelationController(GxfPageController):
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
            mode="save", title="Save Correlation Matrix",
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
        matrix = self.input_entry.get_text().strip()
        if not matrix or not os.path.isfile(matrix):
            self._append_log(
                "[ExprCorr] Error: select an expression matrix."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(matrix) or "."
            output = os.path.join(directory, "CorrelationMatrix.tab")
        self._append_log(f"[ExprCorr] Calculating correlations ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[ExprCorr] Error: {error}")
                self._set_result(
                    f"# Expression Correlation Calc\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ExprCorr] Done.")
            with open(stats["out_path"], "r", encoding="utf-8") as handle:
                preview = handle.read(100000)
            self._set_result(
                "# Expression Correlation Calc\n"
                f"Genes: {stats['genes']}\n"
                f"Samples: {stats['samples']}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: expression_correlation(
                matrix, output, log=self._append_log
            ),
            done,
        )

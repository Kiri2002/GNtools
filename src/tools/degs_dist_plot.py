# degs_dist_plot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# DEGs Dist Plot: grouped up/down DEG counts per comparison, drawn as grouped
# bars with formatted value labels (matplotlib version of TBtools' DEGs Dist).

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_counts(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) < 3:
                log(f"[DEGsDist] Skip short line {line_number}")
                continue
            try:
                up = float(columns[1])
                down = float(columns[2])
            except ValueError:
                log(f"[DEGsDist] Skip non-numeric line {line_number}")
                continue
            rows.append((columns[0], up, down))
    if not rows:
        raise ValueError(
            "No data rows found (need group<TAB>up<TAB>down)."
        )
    return rows


def degs_dist_plot(table_path, out_png, number_format="%.0f",
                   title="DEGs Dist Plot", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(table_path):
        raise ValueError(f"Table not found: {table_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    rows = read_counts(table_path, log=log)
    labels = [row[0] for row in rows]
    up_values = [row[1] for row in rows]
    down_values = [row[2] for row in rows]
    positions = np.arange(len(rows), dtype=float)
    width = 0.38
    height = max(3.6, min(14.0, len(rows) * 0.55 + 2.0))
    figure, axis = plt.subplots(figsize=(max(6.5, len(rows) * 1.1 + 2.0),
                                         height))
    up_bars = axis.bar(positions - width / 2.0, up_values, width,
                       color="#e01b24", label="Up")
    down_bars = axis.bar(positions + width / 2.0, down_values, width,
                         color="#1c71d8", label="Down")

    def label(bars, values):
        for bar, value in zip(bars, values):
            try:
                text = number_format % value
            except (TypeError, ValueError):
                text = str(value)
            axis.text(bar.get_x() + bar.get_width() / 2.0,
                      bar.get_height(), text, ha="center", va="bottom",
                      fontsize=7)

    label(up_bars, up_values)
    label(down_bars, down_values)
    axis.set_xticks(positions)
    axis.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    axis.set_ylabel("Number of DEGs")
    if title:
        axis.set_title(title)
    axis.legend(frameon=False, fontsize=8)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[DEGsDist] {len(rows)} comparison(s)")
    log(f"[DEGsDist] Wrote {out_png}")
    return {
        "out_path": out_png,
        "comparisons": len(rows),
        "up": sum(up_values),
        "down": sum(down_values),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class DegsDistPlotController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.format_entry = self.builder.get_object("format_entry")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select DEG Count Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save DEGs Dist Plot PNG",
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
            self._append_log("[DEGsDist] Error: select a DEG count table.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table) or "."
            output = os.path.join(directory, "DEGsDistPlot.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[DEGsDist] Drawing {table} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[DEGsDist] Error: {error}")
                self._set_result(f"# DEGs Dist Plot\n\nError:\n{error}\n")
                return
            self._append_log("[DEGsDist] Done.")
            self._set_result(
                "# DEGs Dist Plot\n"
                f"Comparisons: {stats['comparisons']}\n"
                f"Total up: {stats['up']:.0f}\n"
                f"Total down: {stats['down']:.0f}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: degs_dist_plot(
                table, output,
                number_format=self.format_entry.get_text() or "%.0f",
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

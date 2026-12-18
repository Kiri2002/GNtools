# heatmap.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# HeatMap: matrix heat map with optional per-row scaling, rendered with
# matplotlib (a simple replacement for TBtools' HeatMap Illustrator).

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

COLORMAPS = ("Viridis", "RdBu", "Coolwarm", "YlGnBu", "Magma")


def read_matrix(path):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        lines = [line.rstrip("\n") for line in handle
                 if line.strip() and not line.startswith("#")]
    if len(lines) < 2:
        raise ValueError("The matrix needs a header row and data rows.")
    header = lines[0].split("\t")
    rows = []
    names = []
    for line_number, line in enumerate(lines[1:], start=2):
        columns = line.split("\t")
        names.append(columns[0])
        cells = columns[1:]
        if len(cells) != len(header) - 1:
            raise ValueError(
                f"Row {line_number} has {len(cells)} value(s), expected "
                f"{len(header) - 1}."
            )
        try:
            rows.append([float(cell) for cell in cells])
        except ValueError:
            raise ValueError(
                f"Non-numeric value on row {line_number}."
            ) from None
    return header[1:], names, rows


def heatmap(matrix_path, out_png, scale_rows=False,
            colormap="Viridis", title="HeatMap", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(matrix_path):
        raise ValueError(f"Matrix not found: {matrix_path}")
    if colormap not in COLORMAPS:
        raise ValueError(f"Unknown colormap: {colormap}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    columns, rows, values = read_matrix(matrix_path)
    data = np.asarray(values, dtype=float)
    if scale_rows:
        means = data.mean(axis=1, keepdims=True)
        stds = data.std(axis=1, keepdims=True)
        stds[stds == 0.0] = 1.0
        data = (data - means) / stds
    height = max(3.0, min(24.0, len(rows) * 0.24 + 1.6))
    width = max(4.0, min(18.0, len(columns) * 0.6 + 2.4))
    figure, axis = plt.subplots(figsize=(width, height))
    image = axis.imshow(data, aspect="auto", cmap=colormap.lower(),
                        interpolation="nearest")
    axis.set_xticks(range(len(columns)))
    axis.set_xticklabels(columns, rotation=45, ha="right", fontsize=8)
    axis.set_yticks(range(len(rows)))
    axis.set_yticklabels(rows, fontsize=8)
    figure.colorbar(image, ax=axis, fraction=0.03, pad=0.02,
                    label="Scaled value" if scale_rows else "Value")
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[HeatMap] {len(rows)} row(s) x {len(columns)} column(s)")
    log(f"[HeatMap] Wrote {out_png}")
    return {
        "out_path": out_png,
        "rows": len(rows),
        "columns": len(columns),
        "scaled": bool(scale_rows),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class HeatMapController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.scale_check = self.builder.get_object("scale_check")
        self.colormap_dropdown = self.builder.get_object("colormap_dropdown")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Matrix",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save HeatMap PNG",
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
            self._append_log("[HeatMap] Error: select a numeric matrix.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(matrix) or "."
            output = os.path.join(directory, "HeatMap.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        chosen = self.colormap_dropdown.get_selected()
        colormap = COLORMAPS[chosen] if 0 <= chosen < len(COLORMAPS) else \
            "Viridis"
        self._append_log(f"[HeatMap] Drawing {matrix} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[HeatMap] Error: {error}")
                self._set_result(f"# HeatMap\n\nError:\n{error}\n")
                return
            self._append_log("[HeatMap] Done.")
            self._set_result(
                "# HeatMap\n"
                f"Rows: {stats['rows']}\n"
                f"Columns: {stats['columns']}\n"
                f"Row scaling: {'on' if stats['scaled'] else 'off'}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: heatmap(
                matrix, output,
                scale_rows=self.scale_check.get_active(),
                colormap=colormap,
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

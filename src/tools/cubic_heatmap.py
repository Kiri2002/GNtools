# cubic_heatmap.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Cubic HeatMap: heat map with user-provided row (gene) and column (sample)
# arrangements, a port of the idea behind TBtools' CubicHeatMap.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def _read_order(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not path:
        return []
    if not os.path.isfile(path):
        raise ValueError(f"Arrangement file not found: {path}")
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        return [line.strip() for line in handle
                if line.strip() and not line.startswith("#")]


def _reorder(items, order):
    if not order:
        return items, []
    position = {name: index for index, name in enumerate(order)}
    wanted = [item for item in order if item in items]
    rest = [item for item in items if item not in position]
    ordered = wanted + rest
    missing = [item for item in order if item not in items]
    return ordered, missing


def read_matrix(path):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        lines = [line.rstrip("\n") for line in handle
                 if line.strip() and not line.startswith("#")]
    if len(lines) < 2:
        raise ValueError("The matrix needs a header row and data rows.")
    header = lines[0].split("\t")
    row_names = []
    rows = {}
    for line_number, line in enumerate(lines[1:], start=2):
        columns = line.split("\t")
        row_names.append(columns[0])
        cells = columns[1:]
        if len(cells) != len(header) - 1:
            raise ValueError(
                f"Row {line_number} has {len(cells)} value(s), expected "
                f"{len(header) - 1}."
            )
        try:
            rows[columns[0]] = [float(cell) for cell in cells]
        except ValueError:
            raise ValueError(
                f"Non-numeric value on row {line_number}."
            ) from None
    return header[1:], row_names, rows


def cubic_heatmap(matrix_path, out_png, row_order_path=None,
                  column_order_path=None, title="Cubic HeatMap",
                  border_color="#333333", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(matrix_path):
        raise ValueError(f"Matrix not found: {matrix_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    columns, row_names, rows = read_matrix(matrix_path)
    row_order, missing_rows = _reorder(
        row_names, _read_order(row_order_path, log=log)
    )
    column_order, missing_columns = _reorder(
        columns, _read_order(column_order_path, log=log)
    )
    if missing_rows:
        log(f"[CubicHeatMap] {len(missing_rows)} arranged row(s) absent")
    if missing_columns:
        log(f"[CubicHeatMap] {len(missing_columns)} arranged column(s) absent")
    data = np.asarray(
        [[rows[row][columns.index(column)] for column in column_order]
         for row in row_order],
        dtype=float,
    )
    height = max(3.0, min(26.0, len(row_order) * 0.24 + 1.6))
    width = max(4.0, min(18.0, len(column_order) * 0.6 + 2.4))
    figure, axis = plt.subplots(figsize=(width, height))
    image = axis.imshow(data, aspect="auto", cmap="viridis",
                        interpolation="nearest")
    axis.set_xticks(range(len(column_order)))
    axis.set_xticklabels(column_order, rotation=45, ha="right", fontsize=8)
    axis.set_yticks(range(len(row_order)))
    axis.set_yticklabels(row_order, fontsize=8)
    for spine in axis.spines.values():
        spine.set_edgecolor(border_color)
        spine.set_linewidth(1.2)
    figure.colorbar(image, ax=axis, fraction=0.03, pad=0.02, label="Value")
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[CubicHeatMap] {len(row_order)} row(s) x "
        f"{len(column_order)} column(s)")
    log(f"[CubicHeatMap] Wrote {out_png}")
    return {
        "out_path": out_png,
        "rows": len(row_order),
        "columns": len(column_order),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class CubicHeatMapController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.row_order_entry = self.builder.get_object("row_order_entry")
        self.row_order_btn = self.builder.get_object("row_order_btn")
        self.column_order_entry = self.builder.get_object("column_order_entry")
        self.column_order_btn = self.builder.get_object("column_order_btn")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Matrix",
        )
        bind_file_chooser(
            self.row_order_btn, self.row_order_entry, self.window,
            mode="open", title="Select Row Arrangement",
        )
        bind_file_chooser(
            self.column_order_btn, self.column_order_entry, self.window,
            mode="open", title="Select Column Arrangement",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Cubic HeatMap PNG",
        )
        for entry in (self.input_entry, self.row_order_entry,
                      self.column_order_entry, self.output_entry):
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
            self._append_log("[CubicHeatMap] Error: select a matrix.")
            return
        row_order = self.row_order_entry.get_text().strip() or None
        column_order = self.column_order_entry.get_text().strip() or None
        if row_order and not os.path.isfile(row_order):
            self._append_log(
                "[CubicHeatMap] Error: row arrangement not found."
            )
            return
        if column_order and not os.path.isfile(column_order):
            self._append_log(
                "[CubicHeatMap] Error: column arrangement not found."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(matrix) or "."
            output = os.path.join(directory, "CubicHeatMap.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[CubicHeatMap] Drawing {matrix} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[CubicHeatMap] Error: {error}")
                self._set_result(
                    f"# Cubic HeatMap\n\nError:\n{error}\n"
                )
                return
            self._append_log("[CubicHeatMap] Done.")
            self._set_result(
                "# Cubic HeatMap\n"
                f"Rows: {stats['rows']}\n"
                f"Columns: {stats['columns']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: cubic_heatmap(
                matrix, output,
                row_order_path=row_order,
                column_order_path=column_order,
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

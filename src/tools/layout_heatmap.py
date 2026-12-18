# layout_heatmap.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Layout HeatMap: heat map of an expression matrix arranged on a sample layout
# grid (rows of sample names with gaps), with an optional renaming map.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def _read_layout(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not path or not os.path.isfile(path):
        raise ValueError(f"Sample layout not found: {path}")
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            rows.append([cell.strip() for cell in line.split("\t")])
    if not rows:
        raise ValueError("The sample layout is empty.")
    return rows


def _read_renaming(path):
    mapping = {}
    if not path:
        return mapping
    if not os.path.isfile(path):
        raise ValueError(f"Renaming map not found: {path}")
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) >= 2:
                mapping[columns[0]] = columns[1]
    return mapping


def layout_heatmap(matrix_path, layout_path, out_png, renaming_path=None,
                   title="Layout HeatMap", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(matrix_path):
        raise ValueError(f"Matrix not found: {matrix_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    from gntools.tools.heatmap import read_matrix

    columns, row_names, values = read_matrix(matrix_path)
    column_index = {name: index for index, name in enumerate(columns)}
    layout = _read_layout(layout_path, log=log)
    renaming = _read_renaming(renaming_path)
    data = np.asarray(values, dtype=float)
    strips = []
    used = 0
    for layout_row in layout:
        indices = []
        labels = []
        for name in layout_row:
            if not name:
                indices.append(-1)
                labels.append("")
                continue
            if name not in column_index:
                log(f"[LayoutHeatMap] Sample not in matrix: {name}")
                indices.append(-1)
                labels.append(name)
                continue
            indices.append(column_index[name])
            labels.append(renaming.get(name, name))
            used += 1
        strips.append((indices, labels))
    if not used:
        raise ValueError(
            "None of the layout samples occur in the expression matrix."
        )
    width = max(4.0, min(20.0, max(len(row) for row in layout) * 0.55 + 2.0))
    height = max(3.0, min(26.0, len(row_names) * 0.22 + len(strips) * 0.9))
    figure, axes = plt.subplots(
        len(strips), 1, figsize=(width, height),
        gridspec_kw={"hspace": 0.45},
    )
    if len(strips) == 1:
        axes = [axes]
    finite = data[np.isfinite(data)]
    vmin = float(finite.min()) if finite.size else 0.0
    vmax = float(finite.max()) if finite.size else 1.0
    image = None
    for axis, (indices, labels) in zip(axes, strips):
        strip = np.full((len(row_names), len(indices)), np.nan)
        for column, sample_index in enumerate(indices):
            if sample_index >= 0:
                strip[:, column] = data[:, sample_index]
        image = axis.imshow(strip, aspect="auto", cmap="viridis",
                            interpolation="nearest", vmin=vmin, vmax=vmax)
        axis.set_xticks(range(len(labels)))
        axis.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
        axis.set_yticks(range(len(row_names)))
        axis.set_yticklabels(row_names, fontsize=6)
    if title:
        axes[0].set_title(title)
    if image is not None:
        figure.colorbar(image, ax=list(axes), fraction=0.02, pad=0.02,
                        label="Value")
    figure.savefig(out_png, dpi=dpi, bbox_inches="tight")
    plt.close(figure)
    log(f"[LayoutHeatMap] {used} sample(s), {len(strips)} layout row(s)")
    log(f"[LayoutHeatMap] Wrote {out_png}")
    return {
        "out_path": out_png,
        "samples": used,
        "strips": len(strips),
        "genes": len(row_names),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class LayoutHeatMapController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.layout_entry = self.builder.get_object("layout_entry")
        self.layout_btn = self.builder.get_object("layout_btn")
        self.renaming_entry = self.builder.get_object("renaming_entry")
        self.renaming_btn = self.builder.get_object("renaming_btn")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Expression Matrix",
        )
        bind_file_chooser(
            self.layout_btn, self.layout_entry, self.window,
            mode="open", title="Select Sample Layout",
        )
        bind_file_chooser(
            self.renaming_btn, self.renaming_entry, self.window,
            mode="open", title="Select Renaming Map",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Layout HeatMap PNG",
        )
        for entry in (self.input_entry, self.layout_entry,
                      self.renaming_entry, self.output_entry):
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
        layout = self.layout_entry.get_text().strip()
        if not matrix or not os.path.isfile(matrix):
            self._append_log("[LayoutHeatMap] Error: select a matrix.")
            return
        if not layout or not os.path.isfile(layout):
            self._append_log(
                "[LayoutHeatMap] Error: select a sample layout file."
            )
            return
        renaming = self.renaming_entry.get_text().strip() or None
        if renaming and not os.path.isfile(renaming):
            self._append_log(
                "[LayoutHeatMap] Error: renaming map not found."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(matrix) or "."
            output = os.path.join(directory, "LayoutHeatMap.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[LayoutHeatMap] Drawing {matrix} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[LayoutHeatMap] Error: {error}")
                self._set_result(
                    f"# Layout HeatMap\n\nError:\n{error}\n"
                )
                return
            self._append_log("[LayoutHeatMap] Done.")
            self._set_result(
                "# Layout HeatMap\n"
                f"Genes: {stats['genes']}\n"
                f"Samples: {stats['samples']}\n"
                f"Layout rows: {stats['strips']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: layout_heatmap(
                matrix, layout, output,
                renaming_path=renaming,
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

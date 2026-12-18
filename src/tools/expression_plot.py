# expression_plot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Expression Plot: line plot of gene expression across samples, one line per
# selected gene (static replacement for TBtools' interactive Expression Shower).

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def expression_plot(matrix_path, out_png, gene_ids=None, max_genes=50,
                    title=None, dpi=150, log=None):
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
    data = np.asarray(values, dtype=float)
    index = {name: position for position, name in enumerate(row_names)}
    try:
        max_genes = int(max_genes)
    except (TypeError, ValueError):
        raise ValueError("Max genes must be an integer.") from None
    if gene_ids:
        chosen = []
        for name in gene_ids:
            if name in index:
                chosen.append(index[name])
            else:
                log(f"[ExpressionPlot] Gene not in matrix: {name}")
        if not chosen:
            raise ValueError("None of the listed genes occur in the matrix.")
    else:
        chosen = list(range(len(row_names)))
    if max_genes > 0:
        if len(chosen) > max_genes:
            log(f"[ExpressionPlot] Drawing the first {max_genes} gene(s) "
                f"of {len(chosen)}.")
        chosen = chosen[:max_genes]
    if not chosen:
        raise ValueError("No genes to draw.")
    figure, axis = plt.subplots(figsize=(max(7.0, len(columns) * 0.45 + 3.0),
                                         max(4.5, len(chosen) * 0.25 + 3.0)))
    palette = plt.get_cmap("tab20")
    x = np.arange(len(columns), dtype=float)
    for number, gene_index in enumerate(chosen):
        axis.plot(x, data[gene_index], marker="o", markersize=3.5,
                  linewidth=1.4, color=palette(number % 20),
                  label=row_names[gene_index])
    axis.set_xticks(x)
    axis.set_xticklabels(columns, rotation=45, ha="right", fontsize=7)
    axis.set_ylabel("Expression")
    if title:
        axis.set_title(title)
    if len(chosen) <= 25:
        axis.legend(frameon=False, fontsize=6, ncol=1,
                    bbox_to_anchor=(1.01, 1.0), loc="upper left")
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi, bbox_inches="tight")
    plt.close(figure)
    log(f"[ExpressionPlot] {len(chosen)} gene(s), {len(columns)} sample(s)")
    log(f"[ExpressionPlot] Wrote {out_png}")
    return {
        "out_path": out_png,
        "genes": len(chosen),
        "samples": len(columns),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class ExpressionPlotController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.ids_textview = self.builder.get_object("ids_textview")
        self.max_spin = self.builder.get_object("max_spin")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Expression Matrix",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Expression Plot PNG",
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

    def _gene_ids(self):
        buffer = self.ids_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_run_clicked(self, _button):
        matrix = self.input_entry.get_text().strip()
        if not matrix or not os.path.isfile(matrix):
            self._append_log(
                "[ExpressionPlot] Error: select an expression matrix."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(matrix) or "."
            output = os.path.join(directory, "ExpressionPlot.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[ExpressionPlot] Drawing {matrix} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[ExpressionPlot] Error: {error}")
                self._set_result(
                    f"# Expression Plot\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ExpressionPlot] Done.")
            self._set_result(
                "# Expression Plot\n"
                f"Genes: {stats['genes']}\n"
                f"Samples: {stats['samples']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: expression_plot(
                matrix, output,
                gene_ids=self._gene_ids() or None,
                max_genes=int(self.max_spin.get_value()),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

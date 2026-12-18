# simple_pca.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Basic PCA Analysis: principal components of a numeric matrix (samples in
# columns, features in rows), rendered as a PC1/PC2 scatter with matplotlib.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def _read_matrix(path, contain_row_names=True,
                 contain_column_names=True):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        raw = [line.rstrip("\n") for line in handle]
    lines = [line for line in raw
             if line.strip() and not line.startswith("#")]
    if not lines:
        raise ValueError("The matrix is empty.")
    table = [line.split("\t") for line in lines]
    if contain_column_names:
        header = table[0]
        samples = header[1:] if contain_row_names else header
        rows = table[1:]
    else:
        rows = table
        width = len(rows[0]) - (1 if contain_row_names else 0)
        samples = [f"Sample{i + 1}" for i in range(width)]
    if not rows:
        raise ValueError("The matrix contains no data rows.")
    features = []
    values = []
    for line_number, columns in enumerate(rows, start=2):
        if contain_row_names:
            features.append(columns[0])
            cells = columns[1:]
        else:
            cells = columns
        if len(cells) != len(samples):
            raise ValueError(
                f"Row {line_number} has {len(cells)} value(s), expected "
                f"{len(samples)}."
            )
        try:
            values.append([float(cell) for cell in cells])
        except ValueError:
            raise ValueError(
                f"Non-numeric value on row {line_number}."
            ) from None
    return samples, features, values


def simple_pca(matrix_path, out_png, contain_row_names=True,
               contain_column_names=True, scale=True, show_labels=True,
               dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(matrix_path):
        raise ValueError(f"Matrix not found: {matrix_path}")
    import numpy as np
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    samples, features, values = _read_matrix(
        matrix_path, contain_row_names=contain_row_names,
        contain_column_names=contain_column_names,
    )
    data = np.asarray(values, dtype=float)  # features x samples
    if data.shape[0] < 2 or data.shape[1] < 2:
        raise ValueError(
            "PCA needs at least two features and two samples."
        )
    if scale:
        means = data.mean(axis=1, keepdims=True)
        stds = data.std(axis=1, keepdims=True)
        stds[stds == 0.0] = 1.0
        data = (data - means) / stds
    centred = data - data.mean(axis=1, keepdims=True)
    # Observations are the sample columns: transpose to samples x features.
    decomposition = np.linalg.svd(centred.T, full_matrices=False)
    u, singular, _vt = decomposition
    scores = u * singular
    variance = singular ** 2
    total = variance.sum()
    ratios = variance / total if total > 0 else np.zeros_like(variance)
    pc1 = scores[:, 0] if scores.shape[1] > 0 else np.zeros(len(samples))
    pc2 = scores[:, 1] if scores.shape[1] > 1 else np.zeros(len(samples))

    figure, axis = plt.subplots(figsize=(6.4, 5.2))
    axis.scatter(pc1, pc2, s=35, color="#1c71d8", edgecolor="white",
                 linewidth=0.6, zorder=3)
    if show_labels:
        for index, sample in enumerate(samples):
            axis.annotate(sample, (pc1[index], pc2[index]),
                          xytext=(4, 4), textcoords="offset points",
                          fontsize=8, color="#333333")
    axis.axhline(0.0, color="#bbbbbb", linewidth=0.8, zorder=1)
    axis.axvline(0.0, color="#bbbbbb", linewidth=0.8, zorder=1)
    axis.set_xlabel(f"PC1 ({ratios[0] * 100:.1f}%)" if len(ratios) else "PC1")
    axis.set_ylabel(
        f"PC2 ({ratios[1] * 100:.1f}%)" if len(ratios) > 1 else "PC2"
    )
    axis.set_title("PCA")
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[PCA] {len(samples)} sample(s), {len(features)} feature(s)")
    log(f"[PCA] Wrote {out_png}")
    return {
        "out_path": out_png,
        "samples": len(samples),
        "features": len(features),
        "pc1": float(ratios[0] * 100.0) if len(ratios) else 0.0,
        "pc2": float(ratios[1] * 100.0) if len(ratios) > 1 else 0.0,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class SimplePcaController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.row_names_check = self.builder.get_object("row_names_check")
        self.col_names_check = self.builder.get_object("col_names_check")
        self.scale_check = self.builder.get_object("scale_check")
        self.labels_check = self.builder.get_object("labels_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Numeric Matrix",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save PCA Plot PNG",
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
            self._append_log("[PCA] Error: select a numeric matrix.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(matrix) or "."
            output = os.path.join(directory, "PCAplot.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[PCA] Analysing {matrix} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[PCA] Error: {error}")
                self._set_result(f"# Basic PCA Analysis\n\nError:\n{error}\n")
                return
            self._append_log("[PCA] Done.")
            self._set_result(
                "# Basic PCA Analysis\n"
                f"Samples: {stats['samples']}\n"
                f"Features: {stats['features']}\n"
                f"PC1: {stats['pc1']:.2f}%\n"
                f"PC2: {stats['pc2']:.2f}%\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: simple_pca(
                matrix, output,
                contain_row_names=self.row_names_check.get_active(),
                contain_column_names=self.col_names_check.get_active(),
                scale=self.scale_check.get_active(),
                show_labels=self.labels_check.get_active(),
                log=self._append_log,
            ),
            done,
        )

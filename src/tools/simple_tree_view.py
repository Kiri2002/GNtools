# simple_tree_view.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Simple Tree View: draw a Newick tree as a rectangular cladogram or
# phylogram with leaf labels.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def _layout(tree, use_branch_lengths=True):
    if use_branch_lengths:
        x = tree.depths()
    else:
        x = tree.depths(unit_branch_length=True)
    if max(x.values()) == 0:
        x = tree.depths(unit_branch_length=True)
    y = {}
    for index, leaf in enumerate(tree.get_terminals()):
        y[leaf] = index

    def assign(clade):
        if clade.is_terminal():
            return y[clade]
        values = [assign(child) for child in clade.clades]
        y[clade] = sum(values) / len(values)
        return y[clade]

    assign(tree.root)
    return x, y


def simple_tree_view(newick_path, out_png, use_branch_lengths=True,
                     ladderize=True, show_labels=True,
                     title="Simple Tree View", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(newick_path):
        raise ValueError(f"Newick file not found: {newick_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from Bio import Phylo

    try:
        tree = Phylo.read(newick_path, "newick")
    except Exception as error:
        raise ValueError(f"Could not parse the Newick tree: {error}") from None
    if ladderize:
        tree.ladderize()
    x, y = _layout(tree, use_branch_lengths)
    leaves = tree.get_terminals()
    max_x = max(x.values()) or 1.0
    figure, axis = plt.subplots(
        figsize=(9.0, max(3.0, min(30.0, len(leaves) * 0.35 + 1.5)))
    )

    def draw(clade):
        for child in clade.clades:
            axis.plot([x[clade], x[clade]], [y[child], y[clade]],
                      color="#333333", linewidth=1.0)
            axis.plot([x[clade], x[child]], [y[child], y[child]],
                      color="#333333", linewidth=1.0)
            draw(child)

    draw(tree.root)
    if show_labels:
        for leaf in leaves:
            if leaf.name:
                axis.text(x[leaf] + max_x * 0.01, y[leaf], leaf.name,
                          va="center", fontsize=8)
    axis.set_ylim(-1, len(leaves))
    if use_branch_lengths:
        axis.set_xlim(0, max_x * 1.15)
    axis.set_xlabel("Branch length" if use_branch_lengths else "Cladogram")
    axis.set_yticks([])
    for side in ("top", "right", "left"):
        axis.spines[side].set_visible(False)
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi, bbox_inches="tight")
    plt.close(figure)
    log(f"[SimpleTree] {len(leaves)} leaf/leaves")
    log(f"[SimpleTree] Wrote {out_png}")
    return {"out_path": out_png, "leaves": len(leaves)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class SimpleTreeViewController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.branch_check = self.builder.get_object("branch_check")
        self.ladderize_check = self.builder.get_object("ladderize_check")
        self.labels_check = self.builder.get_object("labels_check")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Newick Tree",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Tree PNG",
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
        path = self.input_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log(
                "[SimpleTree] Error: select a Newick tree file."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "SimpleTree.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[SimpleTree] Drawing {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[SimpleTree] Error: {error}")
                self._set_result(
                    f"# Simple Tree View\n\nError:\n{error}\n"
                )
                return
            self._append_log("[SimpleTree] Done.")
            self._set_result(
                "# Simple Tree View\n"
                f"Leaves: {stats['leaves']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: simple_tree_view(
                path, output,
                use_branch_lengths=self.branch_check.get_active(),
                ladderize=self.ladderize_check.get_active(),
                show_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

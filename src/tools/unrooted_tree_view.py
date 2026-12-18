# unrooted_tree_view.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Unrooted Tree Viz: draw a Newick tree in a radial (equal-angle) layout.

import math
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def _prepare(tree, use_branch_lengths):
    if use_branch_lengths:
        depths = tree.depths()
    else:
        depths = tree.depths(unit_branch_length=True)
    if max(depths.values()) == 0:
        depths = tree.depths(unit_branch_length=True)

    def leaf_count(clade):
        if clade.is_terminal():
            return 1
        return sum(leaf_count(child) for child in clade.clades)

    angles = {}

    def assign(clade, start, end):
        middle = (start + end) / 2.0
        if clade.is_terminal():
            angles[clade] = middle
            return
        total = sum(leaf_count(child) for child in clade.clades)
        cursor = start
        for child in clade.clades:
            span = (end - start) * leaf_count(child) / total
            assign(child, cursor, cursor + span)
            cursor += span
        angles[clade] = sum(angles[child] for child in clade.clades) \
            / len(clade.clades)

    assign(tree.root, 0.0, 2.0 * math.pi)
    return depths, angles


def unrooted_tree_view(newick_path, out_png, use_branch_lengths=True,
                       ladderize=True, show_labels=True,
                       title="Unrooted Tree", dpi=150, log=None):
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
    depths, angles = _prepare(tree, use_branch_lengths)
    max_depth = max(depths.values()) or 1.0
    figure, axis = plt.subplots(figsize=(8.0, 8.0))
    for clade in tree.find_clades():
        for child in clade.clades:
            x1 = depths[clade] * math.cos(angles[clade])
            y1 = depths[clade] * math.sin(angles[clade])
            x2 = depths[child] * math.cos(angles[child])
            y2 = depths[child] * math.sin(angles[child])
            axis.plot([x1, x2], [y1, y2], color="#333333", linewidth=1.0)
    if show_labels:
        for leaf in tree.get_terminals():
            radius = depths[leaf] * 1.04
            x = radius * math.cos(angles[leaf])
            y = radius * math.sin(angles[leaf])
            if math.cos(angles[leaf]) >= 0:
                alignment = "left"
            else:
                alignment = "right"
            axis.text(x, y, leaf.name or "", fontsize=7,
                      ha=alignment, va="center")
    axis.set_aspect("equal")
    axis.axis("off")
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi, bbox_inches="tight")
    plt.close(figure)
    log(f"[UnrootedTree] {tree.count_terminals()} leaf/leaves")
    log(f"[UnrootedTree] Wrote {out_png}")
    return {"out_path": out_png, "leaves": tree.count_terminals()}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class UnrootedTreeViewController(GxfPageController):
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
            mode="save", title="Save Unrooted Tree PNG",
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
                "[UnrootedTree] Error: select a Newick tree file."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "UnrootedTree.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[UnrootedTree] Drawing {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[UnrootedTree] Error: {error}")
                self._set_result(
                    f"# Unrooted Tree Viz\n\nError:\n{error}\n"
                )
                return
            self._append_log("[UnrootedTree] Done.")
            self._set_result(
                "# Unrooted Tree Viz\n"
                f"Leaves: {stats['leaves']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: unrooted_tree_view(
                path, output,
                use_branch_lengths=self.branch_check.get_active(),
                ladderize=self.ladderize_check.get_active(),
                show_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

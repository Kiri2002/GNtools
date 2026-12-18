# newick_subtree.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Newick SubTree: keep only the requested taxa (exact or substring matching),
# prune everything else and collapse single-child nodes.

import os


def _read_names(path):
    names = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            name = line.strip()
            if name:
                names.append(name)
    if not names:
        raise ValueError("The taxon list is empty.")
    return names


def _matches(leaf_name, names, contain):
    if not leaf_name:
        return False
    if contain:
        return any(name in leaf_name for name in names)
    return leaf_name in names


def _prune(clade, names, contain):
    if clade.is_terminal():
        return _matches(clade.name, names, contain)
    kept = []
    for child in list(clade.clades):
        if _prune(child, names, contain):
            kept.append(child)
    clade.clades = kept
    return bool(kept)


def _collapse(clade):
    while True:
        if not clade.clades:
            return
        for child in list(clade.clades):
            _collapse(child)
        if len(clade.clades) != 1:
            return
        child = clade.clades[0]
        parent_length = clade.branch_length
        child_length = child.branch_length
        if parent_length is not None and child_length is not None:
            child.branch_length = parent_length + child_length
        elif parent_length is not None:
            child.branch_length = parent_length
        clade.clades = child.clades
        clade.name = child.name
        clade.confidence = child.confidence
        clade.branch_length = child.branch_length
        if not clade.clades:
            return


def _format_length(value):
    if value is None:
        return ""
    return f"{value:g}"


def _to_newick(clade, is_root=True):
    if clade.is_terminal():
        text = clade.name or ""
    else:
        text = "(" + ",".join(_to_newick(child, False)
                              for child in clade.clades) + ")"
        if clade.name:
            text += clade.name
    if not is_root and clade.branch_length is not None:
        text += ":" + _format_length(clade.branch_length)
    return text


def newick_subtree(tree_path, names_path, out_path, contain=False, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(tree_path):
        raise ValueError(f"Newick file not found: {tree_path}")
    if not os.path.isfile(names_path):
        raise ValueError(f"Taxon list not found: {names_path}")
    from Bio import Phylo

    try:
        tree = Phylo.read(tree_path, "newick")
    except Exception as error:
        raise ValueError(f"Could not parse the Newick tree: {error}") from None
    names = _read_names(names_path)
    if not _prune(tree.root, names, contain):
        raise ValueError(
            "None of the requested taxa occur in the input tree."
        )
    _collapse(tree.root)
    newick = _to_newick(tree.root) + ";"
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(newick + "\n")
    kept = tree.get_terminals()
    log(f"[SubTree] Kept {len(kept)} taxon/taxa")
    log(f"[SubTree] Wrote {out_path}")
    return {
        "out_path": out_path,
        "leaves": len(kept),
        "newick": newick,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class NewickSubTreeController(GxfPageController):
    def setup(self):
        self.tree_entry = self.builder.get_object("tree_entry")
        self.tree_btn = self.builder.get_object("tree_btn")
        self.names_entry = self.builder.get_object("names_entry")
        self.names_btn = self.builder.get_object("names_btn")
        self.contain_check = self.builder.get_object("contain_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.tree_btn, self.tree_entry, self.window,
            mode="open", title="Select Newick Tree",
        )
        bind_file_chooser(
            self.names_btn, self.names_entry, self.window,
            mode="open", title="Select Taxon List",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Sub-Tree",
        )
        for entry in (self.tree_entry, self.names_entry,
                      self.output_entry):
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
        tree_path = self.tree_entry.get_text().strip()
        names_path = self.names_entry.get_text().strip()
        if not tree_path or not os.path.isfile(tree_path):
            self._append_log("[SubTree] Error: select a Newick tree.")
            return
        if not names_path or not os.path.isfile(names_path):
            self._append_log("[SubTree] Error: select a taxon list.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(tree_path) or "."
            output = os.path.join(directory, "SubTree.nwk")
        if not output.lower().endswith((".nwk", ".newick", ".tree", ".txt")):
            output += ".nwk"
        self._append_log(f"[SubTree] Extracting from {tree_path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[SubTree] Error: {error}")
                self._set_result(
                    f"# Newick SubTree\n\nError:\n{error}\n"
                )
                return
            self._append_log("[SubTree] Done.")
            self._set_result(
                "# Newick SubTree\n"
                f"Taxa kept: {stats['leaves']}\n"
                f"Output: {stats['out_path']}\n\n"
                f"{stats['newick']}\n"
            )

        self.run_in_background(
            lambda: newick_subtree(
                tree_path, names_path, output,
                contain=self.contain_check.get_active(),
                log=self._append_log,
            ),
            done,
        )

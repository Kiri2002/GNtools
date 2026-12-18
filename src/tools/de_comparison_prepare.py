# de_comparison_prepare.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Differential Expression Analysis Prepare: build sample/group/comparison
# metadata for DESeq2-style differential expression analysis.

import os


def read_matrix_samples(path, text=""):
    raw = ""
    if path:
        if not os.path.isfile(path):
            raise ValueError(f"Expression matrix not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    for line in raw.splitlines():
        line = line.rstrip("\r\n")
        if not line.strip() or line.startswith("#"):
            continue
        if "\t" in line:
            columns = line.split("\t")
        else:
            columns = line.split(",")
        return [column.strip() for column in columns[1:]]
    raise ValueError("The expression matrix has no header row.")


def write_metadata(out_dir, groups, comparisons):
    """groups: [(name, [samples])]; comparisons: [(first, second)]."""
    os.makedirs(out_dir, exist_ok=True)
    sample_path = os.path.join(out_dir, "sample.info")
    comparison_path = os.path.join(out_dir, "comp.info")
    with open(sample_path, "w", encoding="utf-8", newline="\n") as writer:
        for name, samples in groups:
            for sample in samples:
                writer.write(f"{sample}\tflag\t{name}\n")
    with open(comparison_path, "w", encoding="utf-8", newline="\n") as writer:
        for first, second in comparisons:
            writer.write(f"{first}\t{second}\n")
    return sample_path, comparison_path


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class DeComparisonPrepareController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.load_button = self.builder.get_object("load_button")
        self.sample_list = self.builder.get_object("sample_list")
        self.group_entry = self.builder.get_object("group_entry")
        self.group_button = self.builder.get_object("group_button")
        self.group_list = self.builder.get_object("group_list")
        self.compare_button = self.builder.get_object("compare_button")
        self.compare_remove_button = self.builder.get_object(
            "compare_remove_button"
        )
        self.comparison_list = self.builder.get_object("comparison_list")
        self.dir_entry = self.builder.get_object("dir_entry")
        self.dir_btn = self.builder.get_object("dir_btn")
        self.export_button = self.builder.get_object("export_button")

        self.sample_list.set_selection_mode(Gtk.SelectionMode.MULTIPLE)
        self.group_list.set_selection_mode(Gtk.SelectionMode.MULTIPLE)
        self.comparison_list.set_selection_mode(Gtk.SelectionMode.MULTIPLE)
        self.groups = []
        self.comparisons = []

        bind_file_chooser(self.input_btn, self.input_entry, self.window,
                          mode="open", title="Select Expression Matrix")
        bind_file_chooser(self.dir_btn, self.dir_entry, self.window,
                          mode="folder", title="Select Output Directory")
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_drop, self.input_entry)
        self.input_entry.add_controller(target)
        self.load_button.connect("clicked", lambda _b: self._load_samples())
        self.group_button.connect("clicked", lambda _b: self._add_group())
        self.compare_button.connect("clicked", lambda _b: self._add_comparison())
        self.compare_remove_button.connect(
            "clicked", lambda _b: self._remove_comparisons()
        )
        self.export_button.connect("clicked", lambda _b: self._export())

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

    def _clear_list(self, listbox):
        while True:
            row = listbox.get_row_at_index(0)
            if row is None:
                break
            listbox.remove(row)

    def _fill_list(self, listbox, items):
        self._clear_list(listbox)
        for item in items:
            label = Gtk.Label(label=item, xalign=0)
            label.set_margin_top(4)
            label.set_margin_bottom(4)
            label.set_margin_start(6)
            label.set_margin_end(6)
            row = Gtk.ListBoxRow()
            row.set_child(label)
            listbox.append(row)

    def _load_samples(self):
        path = self.input_entry.get_text().strip()
        try:
            samples = read_matrix_samples(path)
        except ValueError as error:
            self._append_log(f"[DEPrepare] Error: {error}")
            return
        self._fill_list(self.sample_list, samples)
        self.groups = []
        self.comparisons = []
        self._fill_list(self.group_list, [])
        self._fill_list(self.comparison_list, [])
        self._append_log(
            f"[DEPrepare] Loaded {len(samples)} sample(s) from the header"
        )

    def _selected_labels(self, listbox):
        labels = []
        for row in listbox.get_selected_rows():
            child = row.get_child()
            if child is not None:
                labels.append(child.get_text())
        return labels

    def _add_group(self):
        selected = self._selected_labels(self.sample_list)
        name = self.group_entry.get_text().strip()
        if not selected:
            self._append_log("[DEPrepare] Error: select at least one sample.")
            return
        if not name:
            self._append_log("[DEPrepare] Error: set a group name.")
            return
        self.groups.append((name, selected))
        self._fill_list(self.group_list,
                        [f"{group}: {','.join(members)}"
                         for group, members in self.groups])
        self._append_log(
            f"[DEPrepare] Group '{name}' with {len(selected)} sample(s)."
        )

    def _add_comparison(self):
        selected = self._selected_labels(self.group_list)
        if len(selected) != 2:
            self._append_log(
                "[DEPrepare] Error: select exactly two groups to compare."
            )
            return
        first = selected[0].split(":", 1)[0]
        second = selected[1].split(":", 1)[0]
        self.comparisons.append((first, second))
        self._fill_list(self.comparison_list,
                        [f"{a} vs {b}" for a, b in self.comparisons])
        self._append_log(f"[DEPrepare] Added comparison '{first} vs {second}'.")

    def _remove_comparisons(self):
        selected = set(self._selected_labels(self.comparison_list))
        if not selected:
            self._append_log("[DEPrepare] Error: select comparisons to remove.")
            return
        self.comparisons = [
            (first, second) for first, second in self.comparisons
            if f"{first} vs {second}" not in selected
        ]
        self._fill_list(self.comparison_list,
                        [f"{a} vs {b}" for a, b in self.comparisons])
        self._append_log("[DEPrepare] Removed selected comparison(s).")

    def _export(self):
        directory = self.dir_entry.get_text().strip()
        if not directory:
            self._append_log(
                "[DEPrepare] Error: select an output directory."
            )
            return
        if not self.groups:
            self._append_log("[DEPrepare] Error: define at least one group.")
            return
        sample_path, comparison_path = write_metadata(
            directory, self.groups, self.comparisons
        )
        self._append_log(f"[DEPrepare] Wrote {sample_path}")
        self._append_log(f"[DEPrepare] Wrote {comparison_path}")
        with open(sample_path, "r", encoding="utf-8") as handle:
            sample_text = handle.read(100000)
        with open(comparison_path, "r", encoding="utf-8") as handle:
            comparison_text = handle.read(100000)
        self._set_result(
            "# Differential Expression Analysis Prepare\n"
            f"Groups: {len(self.groups)}\n"
            f"Comparisons: {len(self.comparisons)}\n"
            f"Sample info: {sample_path}\n"
            f"Comparison info: {comparison_path}\n\n"
            "## sample.info\n" + sample_text +
            "\n## comp.info\n" + comparison_text
        )

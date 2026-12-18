# ab1_view.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Multi. Ab1 View: stacked Sanger chromatograms for several .ab1 files.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

from gntools.tools.ab1_utils import (  # noqa: E402
    BASE_COLORS,
    read_ab1,
    read_paths,
)


def ab1_view(paths, out_png, max_reads=8, show_bases=True, dpi=150,
             log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not paths:
        raise ValueError("Provide at least one AB1 file.")
    paths = paths[:max(1, int(max_reads))]
    reads = []
    for path in paths:
        read = read_ab1(path)
        reads.append(read)
        log(f"[Ab1View] {read['sample']}: {len(read['bases'])} bases")

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = len(reads)
    figure, axes = plt.subplots(rows, 1, figsize=(12.0, 1.8 * rows),
                                squeeze=False)
    channel_order = ("A", "C", "G", "T")
    for index, read in enumerate(reads):
        axis = axes[index][0]
        length = read["length"]
        for channel_index, base in enumerate(channel_order):
            values = read["channels"][channel_index]
            axis.plot(range(len(values)), values,
                      color=BASE_COLORS[base], linewidth=0.6, alpha=0.9)
        if show_bases and read["bases"]:
            for base, position in zip(read["bases"], read["positions"]):
                axis.text(position, 0, base,
                          color=BASE_COLORS.get(base, BASE_COLORS["N"]),
                          fontsize=7, ha="center", va="bottom")
        axis.set_xlim(0, length)
        axis.set_yticks([])
        axis.set_ylabel(read["sample"], rotation=0, ha="right", va="center",
                        fontsize=8, labelpad=30)
        for spine in ("top", "right", "left"):
            axis.spines[spine].set_visible(False)
        axis.tick_params(axis="x", labelsize=6)
    axes[-1][0].set_xlabel("Trace position (scan)")
    figure.suptitle("Multi. Ab1 View", fontsize=10)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[Ab1View] {len(reads)} read(s)")
    log(f"[Ab1View] Wrote {out_png}")
    return {"out_path": out_png, "reads": len(reads),
            "bases": sum(len(read["bases"]) for read in reads)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class Ab1ViewController(GxfPageController):
    def setup(self):
        self.list_entry = self.builder.get_object("list_entry")
        self.list_btn = self.builder.get_object("list_btn")
        self.files_textview = self.builder.get_object("files_textview")
        self.max_spin = self.builder.get_object("max_spin")
        self.show_check = self.builder.get_object("show_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.list_btn, self.list_entry, self.window,
                          mode="open", title="Select AB1 File List")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Chromatogram Figure")
        for entry in (self.list_entry, self.output_entry):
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
        list_path = self.list_entry.get_text().strip()
        buffer = self.files_textview.get_buffer()
        text = buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)
        try:
            paths = read_paths(list_path, text if not list_path else "")
        except ValueError as error:
            self._append_log(f"[Ab1View] Error: {error}")
            return
        if not paths:
            self._append_log("[Ab1View] Error: provide AB1 file paths.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(paths[0]) or "."
            output = os.path.join(directory, "Ab1View.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[Ab1View] Drawing {len(paths)} read(s) ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Ab1View] Error: {error}")
                self._set_result(f"# Multi. Ab1 View\n\nError:\n{error}\n")
                return
            self._append_log("[Ab1View] Done.")
            self._set_result(
                "# Multi. Ab1 View\n"
                f"Reads: {stats['reads']}\n"
                f"Bases: {stats['bases']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: ab1_view(
                paths, output,
                max_reads=int(self.max_spin.get_value()),
                show_bases=self.show_check.get_active(),
                log=self._append_log,
            ),
            done,
        )

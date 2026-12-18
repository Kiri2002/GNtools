# ab1_align.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Multi. Ab1 Align: align several Sanger reads to the first (reference) read
# and draw the alignment as coloured bases with mismatch highlights.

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


def align_to_reference(reference, query):
    from Bio import Align

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -2.0
    aligner.extend_gap_score = -1.0
    aligner.left_gap_score = -2.0
    aligner.extend_left_gap_score = -1.0
    aligner.right_gap_score = 0.0
    aligner.extend_right_gap_score = 0.0
    alignments = aligner.align(reference, query)
    if not alignments:
        raise ValueError("No alignment could be computed.")
    alignment = alignments[0]
    return str(alignment[0]), str(alignment[1])


def ab1_align(paths, out_png, max_reads=8, block_width=60, dpi=150,
              log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not paths:
        raise ValueError("Provide at least one AB1 file.")
    paths = paths[:max(1, int(max_reads))]
    reads = [read_ab1(path) for path in paths]
    reference = reads[0]
    aligned_rows = []
    for read in reads:
        if read is reference:
            aligned_rows.append((read["sample"], reference["bases"],
                                 reference["bases"]))
            continue
        ref_aligned, query_aligned = align_to_reference(reference["bases"],
                                                        read["bases"])
        aligned_rows.append((read["sample"], ref_aligned, query_aligned))
        log(f"[Ab1Align] {read['sample']}: aligned to {reference['sample']}")

    columns = max(len(row[1]) for row in aligned_rows)
    blocks = max(1, (columns + block_width - 1) // block_width)
    blocks = min(blocks, 40)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    rows_per_block = len(aligned_rows)
    block_height = 0.45 * rows_per_block + 0.9
    figure, axes = plt.subplots(blocks, 1,
                                figsize=(12.0, block_height * blocks),
                                squeeze=False)
    for block in range(blocks):
        axis = axes[block][0]
        start = block * block_width
        end = min(columns, start + block_width)
        for row_index, (sample, reference_row, sequence) in enumerate(
                aligned_rows):
            y = rows_per_block - row_index - 1
            axis.text(-1.0, y, sample, ha="right", va="center", fontsize=7)
            for offset, base in enumerate(sequence[start:end]):
                x = offset
                if base == "-":
                    axis.text(x, y, "-", color="#9a9996", fontsize=7,
                              ha="center", va="center")
                    continue
                reference_base = reference_row[start + offset]
                mismatch = (row_index > 0 and base != reference_base
                            and reference_base != "-")
                insertion = row_index > 0 and reference_base == "-"
                if mismatch or insertion:
                    axis.add_patch(Rectangle(
                        (x - 0.45, y - 0.42), 0.9, 0.84,
                        facecolor="#f66151" if mismatch else "#3584e4",
                        edgecolor="none", zorder=1,
                    ))
                    color = "white"
                else:
                    color = BASE_COLORS.get(base, BASE_COLORS["N"])
                axis.text(x, y, base, color=color, fontsize=7,
                          ha="center", va="center", zorder=2)
        axis.set_xlim(-4.5, block_width + 0.5)
        axis.set_ylim(-0.7, rows_per_block)
        axis.set_title(f"Columns {start + 1}-{end}", fontsize=7, loc="left")
        axis.axis("off")
    figure.suptitle("Multi. Ab1 Align", fontsize=10)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[Ab1Align] {len(reads)} read(s), {columns} alignment columns")
    log(f"[Ab1Align] Wrote {out_png}")
    return {"out_path": out_png, "reads": len(reads), "columns": columns}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class Ab1AlignController(GxfPageController):
    def setup(self):
        self.list_entry = self.builder.get_object("list_entry")
        self.list_btn = self.builder.get_object("list_btn")
        self.files_textview = self.builder.get_object("files_textview")
        self.max_spin = self.builder.get_object("max_spin")
        self.width_spin = self.builder.get_object("width_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.list_btn, self.list_entry, self.window,
                          mode="open", title="Select AB1 File List")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Alignment Figure")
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
            self._append_log(f"[Ab1Align] Error: {error}")
            return
        if len(paths) < 2:
            self._append_log(
                "[Ab1Align] Error: provide at least two AB1 files."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(paths[0]) or "."
            output = os.path.join(directory, "Ab1Align.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[Ab1Align] Aligning {len(paths)} read(s) ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Ab1Align] Error: {error}")
                self._set_result(f"# Multi. Ab1 Align\n\nError:\n{error}\n")
                return
            self._append_log("[Ab1Align] Done.")
            self._set_result(
                "# Multi. Ab1 Align\n"
                f"Reads: {stats['reads']}\n"
                f"Columns: {stats['columns']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: ab1_align(
                paths, output,
                max_reads=int(self.max_spin.get_value()),
                block_width=int(self.width_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )

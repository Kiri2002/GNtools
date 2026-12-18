# msa_viewer.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Simple MSA Viewer: render an aligned FASTA as coloured, block-wrapped rows.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

NUCLEOTIDE_COLORS = {
    "A": "#10d100", "C": "#0969a2", "G": "#ff8c00", "T": "#fb0a0d",
    "U": "#fb0a0d",
}
AMINO_COLORS = {
    "A": "#0969a2", "R": "#fb0a0d", "D": "#10d100", "C": "#ff8c00",
    "Q": "#0969a2", "E": "#fb0a0d", "H": "#10d100", "I": "#ff8c00",
    "G": "#0969a2", "N": "#fb0a0d", "L": "#10d100", "K": "#ff8c00",
    "M": "#0969a2", "F": "#fb0a0d", "P": "#10d100", "S": "#ff8c00",
    "T": "#0969a2", "W": "#fb0a0d", "Y": "#10d100", "V": "#ff8c00",
}


def read_alignment(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    records = []
    name = None
    chunks = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:].strip() or f"sequence_{len(records) + 1}"
                chunks = []
            elif name is not None:
                chunks.append(line.strip())
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    if not records:
        raise ValueError("No FASTA records found (headers must start with >).")
    lengths = {len(sequence) for _name, sequence in records}
    if len(lengths) > 1:
        raise ValueError(
            "Sequences have different lengths; the input must be an "
            "alignment of equal-length sequences."
        )
    return records


def msa_viewer(path, out_png, char_per_line=80, color=True, fill=True,
               show_ids=True, title="Simple MSA Viewer", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"Alignment not found: {path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    records = read_alignment(path, log=log)
    try:
        char_per_line = int(char_per_line)
    except (TypeError, ValueError):
        raise ValueError("Chars per line must be an integer.") from None
    if char_per_line < 10:
        raise ValueError("Chars per line must be at least 10.")
    length = len(records[0][1])
    alphabet = set("ACGTUN-.")
    is_dna = all(
        set(sequence) <= alphabet for _name, sequence in records
    )
    palette = NUCLEOTIDE_COLORS if is_dna else AMINO_COLORS
    blocks = (length + char_per_line - 1) // char_per_line
    rows_per_block = len(records) + 2
    total_rows = blocks * rows_per_block
    figure, axis = plt.subplots(
        figsize=(max(7.0, char_per_line * 0.13 + 3.0),
                 max(2.5, min(40.0, total_rows * 0.19 + 1.2)))
    )
    for block in range(blocks):
        top = total_rows - block * rows_per_block
        start = block * char_per_line
        axis.text(-0.6, top - 1, f"{start + 1}", ha="right", va="center",
                  fontsize=6, color="#5e5c64", family="monospace")
        for row, (name, sequence) in enumerate(records):
            y = top - 2 - row
            if show_ids:
                axis.text(-0.6, y, name, ha="right", va="center",
                          fontsize=6, family="monospace")
            for offset, char in enumerate(
                    sequence[start:start + char_per_line]):
                color_value = palette.get(char, "#241f31")
                if fill and char in palette:
                    axis.add_patch(plt.Rectangle(
                        (offset - 0.45, y - 0.42), 0.9, 0.84,
                        facecolor=color_value if color else "#deddda",
                        edgecolor="none"))
                    text_color = "white" if color else "#241f31"
                else:
                    text_color = color_value if color else "#241f31"
                axis.text(offset, y, char, ha="center", va="center",
                          fontsize=6, family="monospace",
                          color=text_color)
    axis.set_xlim(-0.5 - len(records[0][0]) * 0.02 - 4,
                  char_per_line + 0.5)
    axis.set_ylim(0, total_rows + 0.5)
    axis.set_xticks([])
    axis.set_yticks([])
    for side in ("top", "right", "left", "bottom"):
        axis.spines[side].set_visible(False)
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    kind = "nucleotide" if is_dna else "protein"
    log(f"[MSAViewer] {len(records)} sequence(s), length {length} "
        f"({kind}, {blocks} block(s))")
    log(f"[MSAViewer] Wrote {out_png}")
    return {
        "out_path": out_png,
        "sequences": len(records),
        "length": length,
        "blocks": blocks,
        "kind": kind,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MsaViewerController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.per_line_spin = self.builder.get_object("per_line_spin")
        self.color_check = self.builder.get_object("color_check")
        self.fill_check = self.builder.get_object("fill_check")
        self.ids_check = self.builder.get_object("ids_check")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Aligned FASTA",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save MSA View PNG",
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
                "[MSAViewer] Error: select an aligned FASTA file."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "MSAView.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[MSAViewer] Drawing {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MSAViewer] Error: {error}")
                self._set_result(
                    f"# Simple MSA Viewer\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MSAViewer] Done.")
            self._set_result(
                "# Simple MSA Viewer\n"
                f"Sequences: {stats['sequences']}\n"
                f"Alignment length: {stats['length']}\n"
                f"Molecule: {stats['kind']}\n"
                f"Blocks: {stats['blocks']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: msa_viewer(
                path, output,
                char_per_line=int(self.per_line_spin.get_value()),
                color=self.color_check.get_active(),
                fill=self.fill_check.get_active(),
                show_ids=self.ids_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

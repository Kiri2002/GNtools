# seq_logo.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# SeqLogo: information-content sequence logo of an aligned FASTA file,
# rendered with matplotlib (replacing TBtools' JIGplot SeqLogo window).

import math
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

_DNA_COLORS = {
    "A": "#2ec27e",
    "C": "#1c71d8",
    "G": "#e5a50a",
    "T": "#e01b24",
    "U": "#e01b24",
}


def read_alignment(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    sequences = []
    current = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current:
                    sequences.append("".join(current))
                    current = []
                continue
            current.append(line)
    if current:
        sequences.append("".join(current))
    if not sequences:
        raise ValueError("No FASTA sequences found.")
    lengths = {len(sequence) for sequence in sequences}
    if len(lengths) != 1:
        raise ValueError(
            "All sequences must have the same length for a sequence logo."
        )
    log(f"[SeqLogo] {len(sequences)} sequence(s) of length "
        f"{lengths.pop()}")
    return [sequence.upper() for sequence in sequences]


def _is_dna(sequences):
    alphabet = set("".join(sequences)) - {"-", ".", "N", "X"}
    return alphabet and alphabet <= set("ACGTU")


def _information(column, alphabet_size):
    counts = {}
    for letter in column:
        if letter in "-.":
            continue
        counts[letter] = counts.get(letter, 0) + 1
    total = sum(counts.values())
    if not total:
        return 0.0, {}
    probabilities = {letter: count / total
                     for letter, count in counts.items()}
    entropy = -sum(p * math.log2(p) for p in probabilities.values() if p)
    information = math.log2(alphabet_size) - entropy
    return max(0.0, information), probabilities


def seq_logo(fasta_path, out_png, molecule="Auto", title="Sequence Logo",
             dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(fasta_path):
        raise ValueError(f"FASTA file not found: {fasta_path}")
    if molecule not in ("Auto", "DNA", "Protein"):
        raise ValueError(f"Unknown molecule type: {molecule}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sequences = read_alignment(fasta_path, log=log)
    if molecule == "Auto":
        molecule = "DNA" if _is_dna(sequences) else "Protein"
    alphabet_size = 4 if molecule == "DNA" else 20
    width = len(sequences[0])
    columns = list(zip(*sequences))
    figure_width = max(6.0, min(24.0, width * 0.28 + 2.0))
    figure, axis = plt.subplots(figsize=(figure_width, 3.6))
    max_bits = math.log2(alphabet_size)
    for position, column in enumerate(columns):
        information, probabilities = _information(column,
                                                  alphabet_size)
        if not probabilities:
            continue
        letters = sorted(probabilities,
                         key=lambda letter: probabilities[letter])
        base = 0.0
        for letter in letters:
            height = probabilities[letter] * information
            if height <= 0.0:
                continue
            if molecule == "DNA":
                color = _DNA_COLORS.get(letter, "#77767b")
            else:
                color = "#1c71d8"
            axis.text(position, base + height / 2.0, letter,
                      ha="center", va="center", color=color,
                      fontsize=max(4.0, height * 62.0),
                      fontweight="bold", clip_on=True)
            base += height
    axis.set_xlim(-0.6, width - 0.4)
    axis.set_ylim(0.0, max_bits)
    axis.set_xlabel("Position")
    axis.set_ylabel("Bits")
    if title:
        axis.set_title(title)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[SeqLogo] Molecule: {molecule}, positions: {width}")
    log(f"[SeqLogo] Wrote {out_png}")
    return {
        "out_path": out_png,
        "sequences": len(sequences),
        "positions": width,
        "molecule": molecule,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class SeqLogoController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.molecule_dropdown = self.builder.get_object("molecule_dropdown")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Aligned FASTA",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Sequence Logo PNG",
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
        fasta = self.input_entry.get_text().strip()
        if not fasta or not os.path.isfile(fasta):
            self._append_log("[SeqLogo] Error: select an aligned FASTA file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(fasta) or "."
            output = os.path.join(directory, "SeqLogo.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        molecules = ("Auto", "DNA", "Protein")
        chosen = self.molecule_dropdown.get_selected()
        molecule = molecules[chosen] if 0 <= chosen < 3 else "Auto"
        self._append_log(f"[SeqLogo] Drawing {fasta} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[SeqLogo] Error: {error}")
                self._set_result(f"# SeqLogo\n\nError:\n{error}\n")
                return
            self._append_log("[SeqLogo] Done.")
            self._set_result(
                "# SeqLogo\n"
                f"Sequences: {stats['sequences']}\n"
                f"Positions: {stats['positions']}\n"
                f"Molecule: {stats['molecule']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: seq_logo(
                fasta, output, molecule=molecule,
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )

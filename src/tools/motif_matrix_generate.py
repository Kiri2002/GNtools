# motif_matrix_generate.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Generate Motif Matrix from Sequences: build a TBtools/MEME-style
# letter-probability matrix from equal-length sequences.

import os

from gntools.tools.blast_xml_tables import _java_double_to_string

ALPHABETS = {
    "DNA": "ACGT",
    "RNA": "ACGU",
    "Protein": "ACDEFGHIKLMNPQRSTVWY",
}


def generate_motif_matrix(sequences, out_path, molecule_type="DNA", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    alphabet = ALPHABETS.get(molecule_type)
    if alphabet is None:
        raise ValueError(f"Unknown molecule type: {molecule_type}")
    rows = [
        line.strip() for line in sequences
        if line.strip() and not line.startswith("#")
    ]
    if not rows:
        raise ValueError("No sequences were provided.")
    width = len(rows[0])
    for index, row in enumerate(rows, start=1):
        if len(row) != width:
            raise ValueError(
                f"Sequence {index} has length {len(row)}, expected {width} "
                "(all sequences must be equal length)."
            )
    alphabet_chars = list(alphabet)
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("MEME version 4\n")
        handle.write(f"ALPHABET= {alphabet}\n")
        handle.write("MOTIF TBtools\n")
        handle.write("letter-probability matrix:\n")
        for position in range(width):
            counts = {}
            for row in rows:
                char = row[position]
                counts[char] = counts.get(char, 0) + 1
            total = 0.0
            for index, char in enumerate(alphabet_chars):
                if index == len(alphabet_chars) - 1:
                    frequency = 1.0 - total
                else:
                    frequency = counts.get(char, 0) / len(rows)
                total += frequency
                handle.write(_java_double_to_string(frequency))
                if index == len(alphabet_chars) - 1:
                    handle.write("\n")
                else:
                    handle.write("\t")
    log(f"[MotifMatrix] {len(rows)} sequence(s), width {width}, "
        f"{molecule_type}")
    log(f"[MotifMatrix] Wrote {out_path}")
    return {
        "out_path": out_path,
        "sequences": len(rows),
        "width": width,
        "molecule": molecule_type,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MotifMatrixController(GxfPageController):
    def setup(self):
        self.sequences_textview = self.builder.get_object(
            "sequences_textview"
        )
        self.molecule_combo = self.builder.get_object("molecule_combo")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        for index, name in enumerate(("DNA", "RNA", "Protein")):
            self.molecule_combo.append_text(name)
            if index == 0:
                self.molecule_combo.set_active(0)
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Motif Matrix",
        )
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_drop)
        self.sequences_textview.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, _target, value, _x, _y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            text = handle.read()
        self.sequences_textview.get_buffer().set_text(text)
        return True

    def _on_run_clicked(self, _button):
        buffer = self.sequences_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        if not text.strip():
            self._append_log(
                "[MotifMatrix] Error: paste sequences (one per line)."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(
                self.output_entry.get_text().strip()
            ) or "."
            output = os.path.join(directory, "MotifMatrix.txt")
        molecule = self.molecule_combo.get_active_text() or "DNA"
        self._append_log(f"[MotifMatrix] Generating {molecule} matrix ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MotifMatrix] Error: {error}")
                self._set_result(
                    f"# Generate Motif Matrix\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MotifMatrix] Done.")
            with open(stats["out_path"], "r", encoding="utf-8") as handle:
                preview = handle.read(100000)
            self._set_result(
                "# Generate Motif Matrix from Sequences\n"
                f"Sequences: {stats['sequences']}\n"
                f"Width: {stats['width']}\n"
                f"Molecule: {stats['molecule']}\n"
                f"Output: {stats['out_path']}\n\n"
                f"{preview}"
            )

        self.run_in_background(
            lambda: generate_motif_matrix(
                text.splitlines(), output, molecule,
                log=self._append_log,
            ),
            done,
        )

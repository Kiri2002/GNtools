# protein_parameter_calc.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Protein Parameter Calc: length, molecular weight, theoretical pI and other
# ProtParam-style descriptors for protein sequences.

import os

COLUMNS = [
    "Protein", "Length", "MolecularWeight", "TheoreticalPI",
    "InstabilityIndex", "AliphaticIndex", "GRAVY", "Aromaticity",
]


def read_fasta(path, text):
    raw = ""
    if path:
        if not os.path.isfile(path):
            raise ValueError(f"Protein FASTA not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    records = []
    name = None
    parts = []
    for line in raw.splitlines():
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(parts)))
            header = line[1:].strip()
            name = header.split()[0] if header.split() else header
            parts = []
        else:
            parts.append(line.strip())
    if name is not None:
        records.append((name, "".join(parts)))
    records = [(name, sequence.upper()) for name, sequence in records
               if sequence]
    if not records:
        raise ValueError("No protein sequences were found.")
    return records


def protein_parameters(fasta_path, out_path, text="", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    records = read_fasta(fasta_path, text)
    rows = []
    skipped = 0
    for name, sequence in records:
        cleaned = "".join(character for character in sequence
                          if character.isalpha())
        if not cleaned:
            skipped += 1
            continue
        analysis = ProteinAnalysis(cleaned)
        try:
            molecular_weight = analysis.molecular_weight()
            isoelectric = analysis.isoelectric_point()
            instability = analysis.instability_index()
            percent = analysis.amino_acids_percent
            aliphatic = (
                percent.get("A", 0.0)
                + 2.9 * percent.get("V", 0.0)
                + 3.9 * (percent.get("I", 0.0) + percent.get("L", 0.0))
            )
            gravy = analysis.gravy()
            aromaticity = analysis.aromaticity()
        except Exception as error:  # noqa: BLE001
            log(f"[ProtParam] Skipping {name}: {error}")
            skipped += 1
            continue
        rows.append([
            name, str(len(cleaned)), f"{molecular_weight:.2f}",
            f"{isoelectric:.2f}", f"{instability:.2f}",
            f"{aliphatic:.2f}", f"{gravy:.4f}", f"{aromaticity:.4f}",
        ])
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            writer.write("\t".join(row) + "\n")
    log(f"[ProtParam] {len(rows)} protein(s) parameterised"
        + (f", {skipped} skipped" if skipped else ""))
    log(f"[ProtParam] Wrote {out_path}")
    return {"out_path": out_path, "proteins": len(rows),
            "skipped": skipped}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class ProteinParameterController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.input_textview = self.builder.get_object("input_textview")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Protein FASTA",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Parameter Table",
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
        buffer = self.input_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        if path and not os.path.isfile(path):
            self._append_log("[ProtParam] Error: FASTA file not found.")
            return
        if not path and not text.strip():
            self._append_log(
                "[ProtParam] Error: provide a FASTA file or paste sequences."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or (os.path.dirname(path) if path else ".") or "."
            output = os.path.join(directory, "ProteinParameters.tab")
        self._append_log("[ProtParam] Calculating ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[ProtParam] Error: {error}")
                self._set_result(
                    f"# Protein Parameter Calc\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ProtParam] Done.")
            with open(stats["out_path"], "r", encoding="utf-8") as handle:
                preview = handle.read(100000)
            self._set_result(
                "# Protein Parameter Calc\n"
                f"Proteins: {stats['proteins']}\n"
                f"Skipped: {stats['skipped']}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: protein_parameters(
                path, output, text=text if not path else "",
                log=self._append_log,
            ),
            done,
        )

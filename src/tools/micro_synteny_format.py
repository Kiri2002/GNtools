# micro_synteny_format.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Text Transformat for Micro-Synteny View: convert gene-pair or BLAST tabular
# tables into the linked-region table used by the multiple GFF viewer.

import os

INPUT_FORMATS = ["GenePair", "BlastTab6"]


def _read_gene_index(path):
    if not os.path.isfile(path):
        raise ValueError(f"Simplified GFF not found: {path}")
    genes = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 2:
                continue
            genes[columns[1]] = columns
    return genes


def transform_micro_synteny(in_path, out_path, input_format="GenePair",
                            gff_path="", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    written = 0
    skipped = 0
    if input_format == "BlastTab6":
        with open(in_path, "r", encoding="utf-8",
                  errors="replace") as reader:
            with open(out_path, "w", encoding="utf-8",
                      newline="\n") as writer:
                for line in reader:
                    line = line.rstrip("\r\n")
                    if line.startswith("#") or not line.strip():
                        continue
                    columns = line.split("\t")
                    if len(columns) < 12:
                        skipped += 1
                        continue
                    writer.write("\t".join([
                        columns[0], columns[6], columns[7],
                        columns[1], columns[8], columns[9],
                        columns[11], columns[10],
                    ]))
                    writer.write("\n")
                    written += 1
    else:
        if not gff_path:
            raise ValueError(
                "A simplified GFF file is required for GenePair input."
            )
        genes = _read_gene_index(gff_path)
        with open(in_path, "r", encoding="utf-8",
                  errors="replace") as reader:
            with open(out_path, "w", encoding="utf-8",
                      newline="\n") as writer:
                for line in reader:
                    line = line.rstrip("\r\n")
                    if line.startswith("#") or not line.strip():
                        continue
                    columns = line.split("\t")
                    if len(columns) < 2:
                        continue
                    if columns[0] not in genes or columns[1] not in genes:
                        skipped += 1
                        continue
                    first = genes[columns[0]]
                    second = genes[columns[1]]
                    fields = [first[0], first[2], first[3],
                              second[0], second[2], second[3]]
                    if len(columns) > 2:
                        fields.append(columns[2])
                    writer.write("\t".join(fields))
                    writer.write("\n")
                    written += 1
    log(f"[MicroSynteny] {written} linked region(s)"
        + (f", {skipped} skipped" if skipped else ""))
    log(f"[MicroSynteny] Wrote {out_path}")
    return {"out_path": out_path, "written": written, "skipped": skipped}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MicroSyntenyFormatController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.gff_entry = self.builder.get_object("gff_entry")
        self.gff_btn = self.builder.get_object("gff_btn")
        self.format_combo = self.builder.get_object("format_combo")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.input_btn, self.input_entry, self.window,
                          mode="open", title="Select Input Table")
        bind_file_chooser(self.gff_btn, self.gff_entry, self.window,
                          mode="open", title="Select Simplified GFF")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Linked Region Table")
        for name in INPUT_FORMATS:
            self.format_combo.append_text(name)
        self.format_combo.set_active(0)
        for entry in (self.input_entry, self.gff_entry, self.output_entry):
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
            self._append_log("[MicroSynteny] Error: select the input table.")
            return
        mode = self.format_combo.get_active_text() or "GenePair"
        gff = self.gff_entry.get_text().strip()
        if mode == "GenePair" and (not gff or not os.path.isfile(gff)):
            self._append_log(
                "[MicroSynteny] Error: select the simplified GFF."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "LinkedRegion.txt")
        self._append_log("[MicroSynteny] Transforming ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MicroSynteny] Error: {error}")
                self._set_result(
                    "# Text Transformat for Micro-Synteny View\n\n"
                    f"Error:\n{error}\n"
                )
                return
            self._append_log("[MicroSynteny] Done.")
            self._set_result(
                "# Text Transformat for Micro-Synteny View\n"
                f"Linked regions: {stats['written']}\n"
                f"Skipped: {stats['skipped']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: transform_micro_synteny(
                path, output, input_format=mode, gff_path=gff,
                log=self._append_log,
            ),
            done,
        )

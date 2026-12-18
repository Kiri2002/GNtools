# mast_xml_parse.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Parse MAST XML File: turn a MAST (MEME suite) XML result into a motif
# region table and a sequence/motif table.

import os
import xml.etree.ElementTree as ET

from gntools.tools.blast_xml_tables import _java_double_to_string


def parse_mast_xml(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    try:
        tree = ET.parse(path)
    except ET.ParseError as error:
        raise ValueError(f"Invalid XML: {error}") from None
    root = tree.getroot()
    if root.tag != "MAST":
        log(f"[MastParse] Warning: root element is <{root.tag}>, "
            "not <MAST>")
    sequences = root.find("sequences")
    if sequences is None:
        raise ValueError("No <sequences> section found in the MAST XML.")
    sequence_rows = []
    region_rows = []
    for sequence in sequences.findall("sequence"):
        name = sequence.get("name", "")
        try:
            length = int(sequence.get("length", "0"))
        except ValueError:
            length = 0
        hits = []
        for segment in sequence.findall("seg"):
            for hit in segment.findall("hit"):
                position = hit.get("pos")
                index = hit.get("idx")
                match = hit.get("match", "")
                if position is None or index is None:
                    continue
                try:
                    start = int(position)
                except ValueError:
                    continue
                hits.append((index, start, len(match)))
        for index, start, motif_length in hits:
            sequence_rows.append((name, length, index, start, motif_length))
            region_rows.append(
                (name, start, start + motif_length - 1, f"Motif-{index}")
            )
    motif_rows = []
    motifs = root.find("motifs")
    if motifs is not None:
        for motif in motifs:
            try:
                length = int(motif.get("length", "0"))
                nsites = int(motif.get("nsites", "0"))
                evalue = float(motif.get("evalue", "0"))
            except ValueError:
                continue
            motif_rows.append((
                motif.get("db", ""), motif.get("id", ""),
                motif.get("alt", ""), length, nsites,
                _java_double_to_string(evalue),
                "true" if motif.get("bad") is not None else "false",
            ))
    log(f"[MastParse] {len(sequences)} sequence(s), "
        f"{len(motif_rows)} motif(s), {len(sequence_rows)} hit(s)")
    return sequence_rows, region_rows, motif_rows


def write_mast_tables(xml_path, region_path, sequence_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(xml_path):
        raise ValueError(f"MAST XML not found: {xml_path}")
    sequence_rows, region_rows, motif_rows = parse_mast_xml(
        xml_path, log=log
    )
    if region_path:
        with open(region_path, "w", encoding="utf-8", newline="\n") as handle:
            for row in region_rows:
                handle.write("\t".join(str(value) for value in row) + "\n")
        log(f"[MastParse] Wrote {region_path}")
    if sequence_path:
        with open(sequence_path, "w", encoding="utf-8",
                  newline="\n") as handle:
            handle.write("SeqID\tSeqLength\tMotifId\tStart\tLength\n")
            for row in sequence_rows:
                handle.write(
                    "\t".join(str(value) for value in row) + "\n"
                )
        log(f"[MastParse] Wrote {sequence_path}")
    return {
        "sequences": len(sequence_rows),
        "regions": len(region_rows),
        "motifs": len(motif_rows),
        "region_path": region_path,
        "sequence_path": sequence_path,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MastXmlParseController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.region_entry = self.builder.get_object("region_entry")
        self.region_btn = self.builder.get_object("region_btn")
        self.sequence_entry = self.builder.get_object("sequence_entry")
        self.sequence_btn = self.builder.get_object("sequence_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select MAST XML",
        )
        bind_file_chooser(
            self.region_btn, self.region_entry, self.window,
            mode="save", title="Save Motif Region Table",
        )
        bind_file_chooser(
            self.sequence_btn, self.sequence_entry, self.window,
            mode="save", title="Save Sequence / Motif Table",
        )
        for entry in (self.input_entry, self.region_entry,
                      self.sequence_entry):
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
        xml_path = self.input_entry.get_text().strip()
        if not xml_path or not os.path.isfile(xml_path):
            self._append_log("[MastParse] Error: select a MAST XML file.")
            return
        stem = os.path.splitext(xml_path)[0]
        region_path = self.region_entry.get_text().strip()
        sequence_path = self.sequence_entry.get_text().strip()
        if region_path and os.path.isdir(region_path):
            region_path = os.path.join(region_path,
                                       "MastMotifRegion.tab")
        if sequence_path and os.path.isdir(sequence_path):
            sequence_path = os.path.join(sequence_path,
                                         "MastSequenceInfo.tab")
        region_path = region_path or f"{stem}_MotifRegion.tab"
        sequence_path = sequence_path or f"{stem}_SequenceInfo.tab"
        self._append_log(f"[MastParse] Parsing {xml_path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MastParse] Error: {error}")
                self._set_result(f"# Parse MAST XML\n\nError:\n{error}\n")
                return
            self._append_log("[MastParse] Done.")
            self._set_result(
                "# Parse MAST XML File\n"
                f"Sequence hits: {stats['sequences']}\n"
                f"Motif regions: {stats['regions']}\n"
                f"Motifs: {stats['motifs']}\n"
                f"Motif region table: {stats['region_path']}\n"
                f"Sequence info table: {stats['sequence_path']}\n"
            )

        self.run_in_background(
            lambda: write_mast_tables(
                xml_path, region_path, sequence_path,
                log=self._append_log,
            ),
            done,
        )

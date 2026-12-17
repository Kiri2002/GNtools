# gxf_representative_id.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Representative mRNA ID Select: pick the longest transcript per gene by a
# target feature (default CDS). Mirrors TBtools GXFToRepresentativeIDs.

import os
import re

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_io import GTF, detect_gxf_type, gtf_to_gff, iter_gxf  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

SEP = "#TBtools#"
_MRNA_FLAG = re.compile(r"(?:mRNA)|(?:transcript\b)", re.IGNORECASE)
_GENE_KEYS = ("Parent", "parent", "gene_id", "geneID", "gene", "Gene_id", "Name", "name")


def _split_ids(values):
    return [value.split(SEP)[-1] for value in values]


def representative_ids(in_path, out_path, feature_pattern="CDS"):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    is_gtf = gxf_type == GTF
    try:
        feature_flag = re.compile(feature_pattern, re.IGNORECASE)
    except re.error as exc:
        raise ValueError(f"Invalid feature pattern: {exc}") from exc

    gene2trans = {}
    trans_len = {}
    warnings = []

    for record in iter_gxf(in_path, gxf_type):
        start = int(record.start)
        end = int(record.end)
        if _MRNA_FLAG.fullmatch(record.feature):
            if is_gtf:
                gtf_to_gff(record)
            ids = record.attributes.get("ID")
            if not ids:
                continue
            trans_id = record.chr + SEP + ids[0]
            gene_id = None
            for key in _GENE_KEYS:
                values = record.attributes.get(key)
                if values:
                    gene_id = record.chr + SEP + values[0]
                    break
            if gene_id is None or gene_id == trans_id:
                if not warnings:
                    warnings.append(
                        f"Record without a usable parent attribute: "
                        f"{record.original}"
                    )
                gene_id = trans_id
            gene2trans.setdefault(gene_id, []).append(trans_id)
            continue

        if not feature_flag.fullmatch(record.feature):
            continue
        if is_gtf:
            gtf_to_gff(record)
        parents = record.attributes.get("Parent")
        if not parents:
            continue
        trans_id = record.chr + SEP + parents[0]
        cur_len = abs(end - start) + 1
        trans_len[trans_id] = trans_len.get(trans_id, 0) + cur_len

    if not gene2trans:
        for trans_id in trans_len:
            gene2trans[trans_id] = [trans_id]

    rows = []
    for gene_id, trans_ids in gene2trans.items():
        possess = any(trans_id in trans_len for trans_id in trans_ids)
        for trans_id in trans_ids:
            trans_len.setdefault(trans_id, 0)
        if not possess:
            continue
        ordered = sorted(trans_ids, key=lambda value: -trans_len[value])
        best = ordered[0]
        rows.append(
            f"{_split_ids([best])[0]}\t{_split_ids([gene_id])[0]}\t"
            f"{trans_len[best]}"
        )

    with_parents = set()
    for trans_ids in gene2trans.values():
        with_parents.update(trans_ids)
    for trans_id in trans_len:
        if trans_id in with_parents:
            continue
        rows.append(
            f"{_split_ids([trans_id])[0]}\t{_split_ids([trans_id])[0]}\t"
            f"{trans_len[trans_id]}\tNo Valid Parent."
        )

    with open(out_path, "w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(row + "\n")

    return {
        "type": gxf_type,
        "rows": len(rows),
        "genes": len(gene2trans),
        "transcripts": len(trans_len),
        "no_parent": sum(1 for r in rows if r.endswith("No Valid Parent.")),
        "warnings": warnings,
    }


class GxfRepresentativeIdController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.feature_entry = self.builder.get_object("feature_entry")
        self.output_entry = self.builder.get_object("output_table_entry")
        self.output_btn = self.builder.get_object("output_table_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Representative ID Table",
        )
        for entry, is_output in (
            (self.input_entry, False),
            (self.output_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, target, value, x, y, entry, is_output):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        if os.path.isdir(path) and not is_output:
            return False
        entry.set_text(path)
        return True

    def _on_run_clicked(self, btn):
        in_path = self.input_entry.get_text().strip()
        pattern = self.feature_entry.get_text().strip() or "CDS"
        out_path = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFRepID] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0]
                + ".representativeIDs.txt",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0]
                + ".representativeIDs.txt",
            )

        self._append_log(f"[GXFRepID] Starting: {in_path} -> {out_path}")
        self._append_log(f"[GXFRepID] Target feature pattern: {pattern}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFRepID] Error: {error}")
                self._set_result(
                    f"# GXF Representative mRNA ID Select\n\nError:\n{error}\n"
                )
                return
            for warning in stats["warnings"]:
                self._append_log(f"[GXFRepID] Warning: {warning}")
            self._append_log(
                f"[GXFRepID] Finished: {stats['rows']} row(s), "
                f"{stats['genes']} gene(s), {stats['transcripts']} "
                f"transcript(s), {stats['no_parent']} without a valid parent."
            )
            self._append_log(f"[GXFRepID] Output: {out_path}")
            self._set_result(
                "# GXF Representative mRNA ID Select\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Input format: {stats['type']}\n"
                f"Target feature: {pattern}\n"
                f"Genes: {stats['genes']}\n"
                f"Transcripts: {stats['transcripts']}\n"
                f"Rows: {stats['rows']}\n"
                f"No valid parent rows: {stats['no_parent']}\n"
            )

        self.run_in_background(
            lambda: representative_ids(in_path, out_path, pattern), done
        )
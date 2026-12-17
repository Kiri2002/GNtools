# gxf_mrna_feature_re_calc.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF mRNA Feature Re-calc: add missing mRNA features derived from exon-like
# records (exon/CDS/UTR/codon). Mirrors TBtools RecallmRNAFeature.

import os
import re

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_io import (  # noqa: E402
    GFF3,
    GTF,
    detect_gxf_type,
    gtf_to_gff,
    iter_gxf,
    write_records,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_EXON_LIKE = re.compile(
    r"(?:exon)|(?:cds)|(?:utr)|(?:.*codon.*)", re.IGNORECASE
)


def recall_mrna_features(in_path, out_path):
    """Write a GFF3 where every exon-like group has an mRNA feature."""
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    is_gtf = gxf_type == GTF
    records = []
    recalled = {}
    existing_ids = set()
    created = 0
    skipped = 0

    for record in iter_gxf(in_path, gxf_type):
        if is_gtf:
            gtf_to_gff(record)
        if not _EXON_LIKE.search(record.feature):
            ids = record.attributes.get("ID")
            if ids:
                existing_ids.update(ids)
            else:
                skipped += 1
            records.append(record)
            continue

        parents = record.attributes.get("Parent")
        if not parents:
            self_ids = record.attributes.get("ID") or []
            record.attributes["Parent"] = [f"{value}-mRNA" for value in self_ids]
            parents = record.attributes["Parent"]
        if not parents:
            skipped += 1
            records.append(record)
            continue
        mrna_id = parents[0]

        current = recalled.get(mrna_id)
        if current is None:
            mrna = record.copy()
            mrna.feature = "mRNA"
            mrna.source = "Recall"
            mrna.score = "."
            mrna.phase = "."
            attributes = {
                key: list(values) for key, values in record.attributes.items()
            }
            attributes.pop("Parent", None)
            if "gene_id" in attributes:
                attributes["Parent"] = list(attributes["gene_id"])
            if "gene_name" in attributes:
                attributes.setdefault("Parent", [])
                for value in attributes["gene_name"]:
                    if value not in attributes["Parent"]:
                        attributes["Parent"].append(value)
            attributes["ID"] = [mrna_id]
            mrna.attributes = attributes
            recalled[mrna_id] = mrna
            created += 1
        else:
            if int(current.start) > int(record.start):
                current.start = record.start
            if int(current.end) < int(record.end):
                current.end = record.end
        records.append(record)

    for mrna_id, mrna in recalled.items():
        if mrna_id in existing_ids:
            continue
        records.append(mrna)

    write_records(out_path, records, GFF3, header=True)
    return {
        "input_type": gxf_type,
        "records": len(records),
        "mrna_created": created,
        "mrna_added": sum(1 for m in recalled if m not in existing_ids),
        "skipped": skipped,
    }


class GxfMrnaFeatureReCalcController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.output_entry = self.builder.get_object("output_gxf_entry")
        self.output_btn = self.builder.get_object("output_gxf_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Output GFF3 File",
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
        out_path = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFRecall] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0] + ".recalled.gff3",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0] + ".recalled.gff3",
            )

        self._append_log(f"[GXFRecall] Starting: {in_path} -> {out_path}")
        self._append_log(
            "[GXFRecall] Adding an mRNA feature for every exon-like group that "
            "has none."
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFRecall] Error: {error}")
                self._set_result(f"# GXF mRNA Feature Re-calc\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFRecall] Finished: {stats['mrna_created']} mRNA feature(s) "
                f"derived, {stats['mrna_added']} appended, "
                f"{stats['records']} record(s) written."
            )
            self._append_log(f"[GXFRecall] Output: {out_path}")
            if stats["skipped"]:
                self._append_log(
                    f"[GXFRecall] Warning: {stats['skipped']} record(s) without "
                    f"an ID were left unchanged."
                )
            self._set_result(
                "# GXF mRNA Feature Re-calc\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Input format: {stats['input_type']}\n"
                f"Records written: {stats['records']}\n"
                f"mRNA features derived: {stats['mrna_created']}\n"
                f"mRNA features appended: {stats['mrna_added']}\n"
                f"Records without ID: {stats['skipped']}\n"
                "Output format: GFF3\n"
            )

        self.run_in_background(
            lambda: recall_mrna_features(in_path, out_path), done
        )
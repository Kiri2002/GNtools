# gxf_representative_gxf.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Representative GXF Obtain: keep one representative transcript per gene (the
# longest by a target feature) together with its gene and attached features.
# Mirrors TBtools GXFToRepresentativeGXF.filter.

import os
import re
import tempfile

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_io import (  # noqa: E402
    GTF,
    detect_gxf_type,
    gtf_to_gff,
    iter_gxf,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.gxf_representative_id import representative_ids  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_MRNA_FLAG = re.compile(r"(?:mRNA)|(?:transcript\b)", re.IGNORECASE)
DEFAULT_ATTACH = "(.*exon.*)|(.*UTR.*)"


def representative_gxf(in_path, out_path, feature_pattern="CDS",
                       attach_pattern=DEFAULT_ATTACH):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    if attach_pattern.strip().lower() == feature_pattern.strip().lower():
        attach_pattern = ""
    try:
        cds_flag = re.compile(feature_pattern, re.IGNORECASE)
    except re.error as exc:
        raise ValueError(f"Invalid target feature pattern: {exc}") from exc
    attach_flag = None
    if attach_pattern:
        try:
            attach_flag = re.compile(attach_pattern, re.IGNORECASE)
        except re.error as exc:
            raise ValueError(f"Invalid attaching feature pattern: {exc}") from exc

    duplicate, ids_path = tempfile.mkstemp(prefix="gntools_repgxf_", suffix=".ids")
    os.close(duplicate)
    try:
        representative_ids(in_path, ids_path, feature_pattern)
        mrna_ids = set()
        gene_ids = set()
        with open(ids_path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                columns = line.split("\t")
                if len(columns) < 2:
                    continue
                mrna_ids.add(columns[0])
                gene_ids.add(columns[1])
    finally:
        try:
            os.remove(ids_path)
        except OSError:
            pass

    is_gtf = gxf_type == GTF
    kept = 0
    total = 0
    with open(out_path, "w", encoding="utf-8") as writer:
        for record in iter_gxf(in_path, gxf_type):
            total += 1
            converted = record.copy()
            if is_gtf:
                gtf_to_gff(converted)
            attributes = converted.attributes
            if _MRNA_FLAG.fullmatch(converted.feature):
                ids = attributes.get("ID")
                if not ids or ids[0] not in mrna_ids:
                    continue
                writer.write(record.original + "\n")
                kept += 1
                continue
            if cds_flag.fullmatch(converted.feature):
                parents = attributes.get("Parent")
                if not parents or parents[0] not in mrna_ids:
                    continue
                writer.write(record.original + "\n")
                kept += 1
                continue
            if attach_flag is not None and attach_flag.search(converted.feature):
                parents = attributes.get("Parent")
                if not parents or parents[0] not in mrna_ids:
                    continue
                writer.write(record.original + "\n")
                kept += 1
                continue
            ids = attributes.get("ID")
            if ids and ids[0] in gene_ids:
                writer.write(record.original + "\n")
                kept += 1
    return {
        "type": gxf_type,
        "kept": kept,
        "total": total,
        "transcripts": len(mrna_ids),
        "genes": len(gene_ids),
    }


class GxfRepresentativeGxfController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.feature_entry = self.builder.get_object("feature_entry")
        self.attach_entry = self.builder.get_object("attach_entry")
        self.output_entry = self.builder.get_object("output_gxf_entry")
        self.output_btn = self.builder.get_object("output_gxf_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Representative GXF File",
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
        feature = self.feature_entry.get_text().strip() or "CDS"
        attach = self.attach_entry.get_text().strip()
        out_path = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFRepGXF] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0]
                + ".representative.gxf",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0]
                + ".representative.gxf",
            )

        self._append_log(f"[GXFRepGXF] Starting: {in_path} -> {out_path}")
        self._append_log(
            f"[GXFRepGXF] Target feature: {feature!r}, attaching feature: "
            f"{attach!r}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFRepGXF] Error: {error}")
                self._set_result(f"# Representative GXF Obtain\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFRepGXF] Finished: {stats['kept']} of {stats['total']} "
                f"record(s) kept for {stats['transcripts']} representative "
                f"transcript(s) in {stats['genes']} gene(s)."
            )
            self._append_log(f"[GXFRepGXF] Output: {out_path}")
            self._set_result(
                "# Representative GXF Obtain\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Input format: {stats['type']}\n"
                f"Target feature: {feature}\n"
                f"Attaching feature: {attach or '(disabled)'}\n"
                f"Genes: {stats['genes']}\n"
                f"Representative transcripts: {stats['transcripts']}\n"
                f"Records kept: {stats['kept']} / {stats['total']}\n"
            )

        self.run_in_background(
            lambda: representative_gxf(in_path, out_path, feature, attach),
            done,
        )
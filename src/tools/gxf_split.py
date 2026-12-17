# gxf_split.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Split: fix an annotation, keep transcript/exon/CDS records, de-collapse
# multi-Parent records and split the annotation into N files by overlapping
# region groups. Mirrors TBtools GXFsplit.

import os
import re
import shutil
import tempfile

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_fix import fix_gxf  # noqa: E402
from gntools.tools.gxf_io import (  # noqa: E402
    GTF,
    detect_gxf_type,
    gtf_to_gff,
    iter_gxf,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_MRNA_FLAG = re.compile(r"(?:mRNA)|(?:transcript\b)", re.IGNORECASE)
_CDS_FLAG = re.compile(r"cds", re.IGNORECASE)
_EXON_FLAG = re.compile(r"exon", re.IGNORECASE)

_KEEP_FEATURES = {
    "mRNA", "antisense lncRNA", "antisense RNA", "ncRNA",
    "pseudogenic_transcript", "transcript", "lncRNA", "miRNA",
    "miRNA_primary_transcript", "PHAS21", "PHAS24",
}


def _keep_feature(feature):
    if feature in _KEEP_FEATURES:
        return True
    if _CDS_FLAG.search(feature):
        return True
    return bool(_EXON_FLAG.search(feature))


def _collect_attr_order(in_path):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    is_gtf = gxf_type == GTF
    order = []
    seen = set()
    for record in iter_gxf(in_path, gxf_type):
        if is_gtf:
            gtf_to_gff(record)
        for key in record.attributes:
            if key not in seen:
                seen.add(key)
                order.append(key)
    return order


def _joined(attributes, key):
    values = attributes.get(key)
    return ",".join(values) if values else None


def _decollapsed_line(record, attributes, attr_order):
    columns = [
        record.chr, record.source, record.feature, str(int(record.start)),
        str(int(record.end)), record.score or ".", record.strand or ".",
        record.phase or ".",
    ]
    text = "\t".join(columns) + "\t"
    for key in attr_order:
        value = _joined(attributes, key)
        if value is None:
            continue
        text += f"{key}={value};"
    return text[:-1]


def _prepare(in_path, work_dir, attr_order):
    fixed_path = os.path.join(work_dir, "fixed.gff3")
    fix_gxf(in_path, fixed_path)

    cleaned = []
    for record in iter_gxf(fixed_path):
        if record.feature in _KEEP_FEATURES or _keep_feature(record.feature):
            if _keep_feature(record.feature):
                cleaned.append(record)

    decollapsed = []
    for record in cleaned:
        if "TBtools" in (record.source or ""):
            continue
        parents = record.attributes.get("Parent") or []
        if len(parents) > 1:
            for parent in parents:
                attributes = {}
                for key, values in record.attributes.items():
                    attributes[key] = (
                        [parent] if key == "Parent" else list(values)
                    )
                decollapsed.append(
                    _make_entry(record, attributes, attr_order)
                )
        else:
            decollapsed.append(
                _make_entry(record, record.attributes, attr_order)
            )
    return decollapsed


def _make_entry(record, attributes, attr_order):
    return {
        "chr": record.chr,
        "start": int(record.start),
        "end": int(record.end),
        "feature": record.feature,
        "parent": (
            attributes["Parent"][0]
            if attributes.get("Parent") else None
        ),
        "line": _decollapsed_line(record, attributes, attr_order),
    }


def _sort_key(entry):
    return (entry["chr"], entry["start"], -entry["end"], entry["feature"])


def _gene_ids(entries):
    genes = set()
    for entry in entries:
        if _MRNA_FLAG.search(entry["feature"]) and entry["parent"]:
            genes.add(entry["parent"])
    return genes


def split_gxf(in_path, out_prefix, num_of_file, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input GXF file not found: {in_path}")
    num_of_file = max(1, int(num_of_file))

    attr_order = _collect_attr_order(in_path)
    work_dir = tempfile.mkdtemp(prefix="TBtools.GXFsplit")
    try:
        log("[GXFSplit] Running GXF Fix first...")
        entries = _prepare(in_path, work_dir, attr_order)
        sorted_entries = sorted(entries, key=_sort_key)

        chr2groups = {}
        for entry in sorted_entries:
            groups = chr2groups.setdefault(entry["chr"], [])
            if not groups:
                groups.append([entry["start"], entry["end"]])
                continue
            last = groups[-1]
            if entry["start"] > last[1]:
                groups.append([entry["start"], entry["end"]])
            elif last[1] >= entry["end"]:
                continue
            else:
                last[1] = entry["end"]

        total_genes = len(_gene_ids(entries))
        genes_per_file = total_genes // num_of_file
        log(f"[GXFSplit] Total genes: {total_genes}")
        log(f"[GXFSplit] Genes per file: {genes_per_file}")

        files = []
        split_index = 1
        current_path = f"{out_prefix}.split.{split_index}.gxf"
        current = open(current_path, "w", encoding="utf-8")
        current.write("##gff-version 3\n")
        files.append(current_path)
        cumulative = 0
        cursor = 0
        # TBtools' reader drops the final record of the de-collapsed file: its
        # gathering loop checks hasNext() before using the record that getNext()
        # already returned, so the last line is never written.
        usable = max(0, len(entries) - 1)
        for chr_id, groups in chr2groups.items():
            for group_start, group_end in groups:
                group_entries = []
                while cursor < usable:
                    candidate = entries[cursor]
                    if candidate["chr"] != chr_id:
                        break
                    if candidate["start"] > group_end:
                        break
                    group_entries.append(candidate)
                    cursor += 1
                group_entries.sort(key=_sort_key)
                for entry in group_entries:
                    current.write(entry["line"] + "\n")
                cumulative += len(_gene_ids(group_entries))
                if cumulative <= genes_per_file:
                    continue
                current.close()
                cumulative = 0
                split_index += 1
                current_path = f"{out_prefix}.split.{split_index}.gxf"
                current = open(current_path, "w", encoding="utf-8")
                current.write("##gff-version 3\n")
                files.append(current_path)
        current.close()
        log(f"[GXFSplit] Wrote {len(files)} file(s).")
        return {
            "files": files,
            "genes": total_genes,
            "genes_per_file": genes_per_file,
            "records": len(entries),
        }
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


class GxfSplitController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.output_entry = self.builder.get_object("output_prefix_entry")
        self.output_btn = self.builder.get_object("output_prefix_btn")
        self.num_spin = self.builder.get_object("num_files_spin")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Set Output File Prefix",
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
        out_prefix = self.output_entry.get_text().strip()
        num_of_file = int(self.num_spin.get_value())
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFSplit] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        if not out_prefix:
            out_prefix = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0] + ".split",
            )
        elif os.path.isdir(out_prefix):
            out_prefix = os.path.join(
                out_prefix,
                os.path.splitext(os.path.basename(in_path))[0] + ".split",
            )

        self._append_log(
            f"[GXFSplit] Starting: {in_path} -> {out_prefix}.split.*.gxf "
            f"({num_of_file} file(s))"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFSplit] Error: {error}")
                self._set_result(f"# GXF Split\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFSplit] Finished: {stats['genes']} gene(s), "
                f"{stats['records']} record(s), {len(stats['files'])} file(s)."
            )
            lines = [
                "# GXF Split",
                f"Input: {in_path}",
                f"Genes: {stats['genes']}",
                f"Genes per file: {stats['genes_per_file']}",
                f"Records: {stats['records']}",
                "",
                "Output files:",
            ]
            lines.extend(f"  {path}" for path in stats["files"])
            self._set_result("\n".join(lines) + "\n")

        self.run_in_background(
            lambda: split_gxf(
                in_path, out_prefix, num_of_file, log=self._append_log
            ),
            done,
        )
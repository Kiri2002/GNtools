# gxf_patch.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Patch: patch a reference annotation with a second annotation. Both files
# are fixed and de-collapsed first; overlapping region groups are compared and
# written as novel/patch/delete records, with unresolved groups collected in
# conflict files. Mirrors TBtools GXFPatch.

import os
import re
import shutil
import tempfile
import time

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_fix import fix_gxf  # noqa: E402
from gntools.tools.gxf_io import GTF, detect_gxf_type, gtf_to_gff, iter_gxf  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_KEEP_FEATURES = {
    "mRNA", "antisense lncRNA", "antisense RNA", "ncRNA",
    "pseudogenic_transcript", "transcript", "lncRNA", "miRNA",
    "miRNA_primary_transcript", "PHAS21", "PHAS24",
}
_CDS_FLAG = re.compile(r"cds", re.IGNORECASE)
_EXON_FLAG = re.compile(r"exon", re.IGNORECASE)


def _clean_timestamp():
    return time.strftime("%Y%m%d%H%M%S")


def _keep_feature(feature):
    if feature in _KEEP_FEATURES:
        return True
    return bool(_CDS_FLAG.search(feature) or _EXON_FLAG.search(feature))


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


def _line_for(record, attributes, attr_order):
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


def _entry(line):
    columns = line.split("\t")
    attributes = {}
    for item in columns[8].split(";"):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        attributes[key] = value.split(",")
    return {
        "line": line,
        "chr": columns[0],
        "start": int(columns[3]),
        "end": int(columns[4]),
        "feature": columns[2],
        "attributes": attributes,
    }


def _prepare(in_path, work_dir, attr_order, label):
    fixed_path = os.path.join(work_dir, label + ".fixed.gff3")
    fix_gxf(in_path, fixed_path)
    entries = []
    for record in iter_gxf(fixed_path):
        if not _keep_feature(record.feature):
            continue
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
                entries.append(
                    _entry(_line_for(record, attributes, attr_order))
                )
        else:
            entries.append(
                _entry(_line_for(record, record.attributes, attr_order))
            )
    return entries


def _sort_key(entry):
    return (entry["chr"], entry["start"], -entry["end"], entry["feature"])


def _region_groups(entries):
    chr2groups = {}
    for entry in sorted(entries, key=lambda e: (e["chr"], e["start"], -e["end"])):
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
    return chr2groups


def patch_gxf(ref_path, patch_path, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    for path in (ref_path, patch_path):
        if not os.path.isfile(path):
            raise ValueError(f"Input GXF file not found: {path}")

    attr_order = []
    seen = set()
    for path in (ref_path, patch_path):
        for key in _collect_attr_order(path):
            if key not in seen:
                seen.add(key)
                attr_order.append(key)

    work_dir = tempfile.mkdtemp(prefix="TBtools.GXFpatch")
    try:
        log("[GXFPatch] Running GXF Fix on both inputs...")
        ref_entries = _prepare(ref_path, work_dir, attr_order, "ref")
        patch_entries = _prepare(patch_path, work_dir, attr_order, "patch")

        merged = [
            entry["line"] for entry in sorted(
                ref_entries + patch_entries,
                key=lambda e: (e["chr"], e["start"], -e["end"]),
            )
        ]
        chr2groups = _region_groups(
            [_entry(line) for line in merged]
        )

        success_path = out_path + ".region.success.tmp"
        deleted_path = out_path + ".region.deleted.gff3"
        conflict_patch_path = out_path + ".region.conflict.patch.gff3"
        conflict_id_path = out_path + ".region.conflict.ID.gff3"
        stamp = _clean_timestamp()

        success = []
        deleted = []
        conflicts = []
        cursor_ref = 0
        cursor_patch = 0
        usable_ref = max(0, len(ref_entries) - 1)
        usable_patch = max(0, len(patch_entries) - 1)
        for chr_id, groups in chr2groups.items():
            for group_start, group_end in groups:
                group_ref = []
                while cursor_ref < usable_ref:
                    candidate = ref_entries[cursor_ref]
                    if candidate["chr"] != chr_id:
                        break
                    if candidate["start"] > group_end:
                        break
                    group_ref.append(candidate)
                    cursor_ref += 1
                group_patch = []
                while cursor_patch < usable_patch:
                    candidate = patch_entries[cursor_patch]
                    if candidate["chr"] != chr_id:
                        break
                    if candidate["start"] > group_end:
                        break
                    group_patch.append(candidate)
                    cursor_patch += 1

                if not group_ref and not group_patch:
                    continue
                if not group_ref:
                    for entry in group_patch:
                        success.append(
                            f'{entry["line"]};gsaman="novel:{stamp}"'
                        )
                    continue
                if not group_patch:
                    for entry in group_ref:
                        deleted.append(
                            f'{entry["line"]};gsaman="delete:{stamp}"'
                        )
                    continue

                group_ref.sort(key=_sort_key)
                group_patch.sort(key=_sort_key)
                ref_text = "".join(entry["line"] for entry in group_ref)
                patch_text = "".join(entry["line"] for entry in group_patch)
                if ref_text == patch_text:
                    for entry in group_patch:
                        success.append(entry["line"])
                    continue
                if 'gsaman="patch:' not in ref_text:
                    for entry in group_patch:
                        success.append(
                            f'{entry["line"]};gsaman="patch:{stamp}"'
                        )
                    continue
                # TBtools writes the marker without a line break first, so the
                # first reference record is glued onto the marker line.
                marker = (
                    ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
                )
                conflicts.append(marker + group_ref[0]["line"])
                for entry in group_ref[1:]:
                    conflicts.append(entry["line"])
                conflicts.append(
                    "=================================================================="
                )
                for entry in group_ref:
                    conflicts.append(f'{entry["line"]};gsaman="patch:{stamp}"')
                conflicts.append(
                    "<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<"
                )

        with open(success_path, "w", encoding="utf-8") as writer:
            for line in success:
                writer.write(line + "\n")
        with open(deleted_path, "w", encoding="utf-8") as writer:
            for line in deleted:
                writer.write(line + "\n")
        with open(conflict_patch_path, "w", encoding="utf-8") as writer:
            for line in conflicts:
                writer.write(line + "\n")

        seed_ids = set()
        conflict_ids = set()
        for line in success:
            entry = _entry(line)
            for cur_id in entry["attributes"].get("ID", []):
                if cur_id in seed_ids:
                    conflict_ids.add(cur_id)
                else:
                    seed_ids.add(cur_id)
        conflict_id_lines = []
        final_lines = []
        for line in success:
            entry = _entry(line)
            is_conflict = False
            for cur_id in entry["attributes"].get("ID", []):
                if cur_id in conflict_ids:
                    is_conflict = True
                    break
            if not is_conflict:
                for parent in entry["attributes"].get("Parent", []):
                    if parent in conflict_ids:
                        is_conflict = True
                        break
            if is_conflict:
                conflict_id_lines.append(line)
            else:
                final_lines.append(line)

        with open(conflict_id_path, "w", encoding="utf-8") as writer:
            for line in conflict_id_lines:
                writer.write(line + "\n")
        with open(out_path, "w", encoding="utf-8") as writer:
            for line in final_lines:
                writer.write(line + "\n")
        os.remove(success_path)

        log(f"[GXFPatch] Finished: {len(final_lines)} record(s) written.")
        return {
            "records": len(final_lines),
            "deleted": len(deleted),
            "conflict_patch": len(conflicts),
            "conflict_id": len(conflict_id_lines),
            "deleted_path": deleted_path,
            "conflict_patch_path": conflict_patch_path,
            "conflict_id_path": conflict_id_path,
        }
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


class GxfPatchController(GxfPageController):
    def setup(self):
        self.ref_entry = self.builder.get_object("ref_gxf_entry")
        self.ref_btn = self.builder.get_object("ref_gxf_btn")
        self.patch_entry = self.builder.get_object("patch_gxf_entry")
        self.patch_btn = self.builder.get_object("patch_gxf_btn")
        self.output_entry = self.builder.get_object("output_gxf_entry")
        self.output_btn = self.builder.get_object("output_gxf_btn")

        bind_file_chooser(
            self.ref_btn, self.ref_entry, self.window,
            mode="open", title="Select Reference GXF File",
        )
        bind_file_chooser(
            self.patch_btn, self.patch_entry, self.window,
            mode="open", title="Select Patch GXF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Patched GXF File",
        )
        for entry, is_output in (
            (self.ref_entry, False),
            (self.patch_entry, False),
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
        ref_path = self.ref_entry.get_text().strip()
        patch_path = self.patch_entry.get_text().strip()
        out_path = self.output_entry.get_text().strip()
        if not ref_path or not os.path.isfile(ref_path):
            self._append_log(
                f"[GXFPatch] Error: reference GXF file not found: "
                f"{ref_path or '(not set)'}"
            )
            return
        if not patch_path or not os.path.isfile(patch_path):
            self._append_log(
                f"[GXFPatch] Error: patch GXF file not found: "
                f"{patch_path or '(not set)'}"
            )
            return
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(ref_path) or ".",
                os.path.splitext(os.path.basename(ref_path))[0]
                + ".patched.gff3",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(ref_path))[0]
                + ".patched.gff3",
            )

        self._append_log(
            f"[GXFPatch] Starting: {ref_path} + {patch_path} -> {out_path}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFPatch] Error: {error}")
                self._set_result(f"# GXF Patch\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFPatch] Finished: {stats['records']} record(s), "
                f"{stats['deleted']} deleted, "
                f"{stats['conflict_id']} conflict-ID record(s)."
            )
            for key in ("deleted_path", "conflict_patch_path", "conflict_id_path"):
                self._append_log(f"[GXFPatch] Output: {stats[key]}")
            self._set_result(
                "# GXF Patch\n"
                f"Reference: {ref_path}\n"
                f"Patch: {patch_path}\n"
                f"Output: {out_path}\n"
                f"Records: {stats['records']}\n"
                f"Deleted records: {stats['deleted']}\n"
                f"Conflict patch lines: {stats['conflict_patch']}\n"
                f"Conflict-ID records: {stats['conflict_id']}\n"
                "\nExtra files:\n"
                f"  {stats['deleted_path']}\n"
                f"  {stats['conflict_patch_path']}\n"
                f"  {stats['conflict_id_path']}\n"
            )

        self.run_in_background(
            lambda: patch_gxf(
                ref_path, patch_path, out_path, log=self._append_log
            ),
            done,
        )
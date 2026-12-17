# gxf_cat.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Cat: merge several GXF files after GXF Fix, flag conflicting regions and
# collect them into per-region files. Mirrors TBtools GXFcat.

import os
import re
import shutil
import tempfile

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gio, Gtk  # noqa: E402

from gntools.tools.gxf_fix import fix_gxf  # noqa: E402
from gntools.tools.gxf_io import GFF3, iter_gxf, write_records  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


def _first(attributes, key):
    values = attributes.get(key)
    return values[0] if values else None


def _conflict_ranges(ranges):
    ranges.sort(key=lambda item: (item[0], -item[1]))
    overlaps = []
    pre_start, pre_end = ranges[0][0], ranges[0][1]
    for start, end in ranges[1:]:
        if pre_end < start:
            pre_end = end
        elif pre_end >= end:
            overlaps.append([start, end])
        else:
            overlaps.append([start, pre_end])
            pre_end = end
    merged = []
    if overlaps:
        merged.append(list(overlaps[0]))
        for start, end in overlaps[1:]:
            last = merged[-1]
            if last[1] < start:
                merged.append([start, end])
            elif last[1] >= end:
                continue
            else:
                last[1] = end
    return merged


def cat_gxf(in_paths, out_path, conflict_prefix, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    in_paths = [os.path.abspath(path) for path in in_paths]
    if not in_paths:
        raise ValueError("No input GXF files were provided.")
    for path in in_paths:
        if not os.path.isfile(path):
            raise ValueError(f"Input GXF file not found: {path}")

    work_dir = tempfile.mkdtemp(prefix="TBtools.FixGxf")
    try:
        fixed_paths = []
        dedup_paths = []
        for index, path in enumerate(in_paths):
            log(f"[GXFCat] Check and fix {os.path.basename(path)}")
            fixed_name = os.path.basename(path) + ".GXFcat.fixed"
            fixed_path = os.path.join(work_dir, fixed_name)
            fix_gxf(path, fixed_path)
            fixed_paths.append(fixed_path)
            dedup_name = fixed_name + ".GXFcat.DuplicatedID.fixed"
            dedup_paths.append(os.path.join(work_dir, dedup_name))

        seen_ids = set()
        for index, fixed_path in enumerate(fixed_paths):
            dup_flag = f".dupflag.{index + 1}"
            local_ids = set()
            records = []
            for record in iter_gxf(fixed_path):
                attributes = record.attributes
                cur_id = _first(attributes, "ID")
                if cur_id is not None:
                    local_ids.add(cur_id)
                    if cur_id in seen_ids:
                        attributes["ID"] = [cur_id + dup_flag]
                cur_parent = _first(attributes, "Parent")
                if cur_parent is not None:
                    local_ids.add(cur_parent)
                    if cur_parent in seen_ids:
                        attributes["Parent"] = [cur_parent + dup_flag]
                records.append(record)
            write_records(dedup_paths[index], records, GFF3, header=True)
            seen_ids.update(local_ids)

        chr2ranges = {}
        for path in dedup_paths:
            file_ranges = {}
            for record in iter_gxf(path):
                start, end = int(record.start), int(record.end)
                current = file_ranges.get(record.chr)
                if current is None:
                    file_ranges[record.chr] = [start, end]
                else:
                    if start < current[0]:
                        current[0] = start
                    if end > current[1]:
                        current[1] = end
            for chr_id, span in file_ranges.items():
                chr2ranges.setdefault(chr_id, []).append(list(span))

        chr2conflicts = {}
        for chr_id, ranges in chr2ranges.items():
            chr2conflicts[chr_id] = _conflict_ranges(ranges)

        conflict_writers = {}
        conflict_paths = []
        for chr_id, ranges in chr2conflicts.items():
            for start, end in ranges:
                path = f"{conflict_prefix}.{chr_id}.{start}.{end}"
                conflict_paths.append(path)
                conflict_writers[(chr_id, start, end)] = open(
                    path, "w", encoding="utf-8"
                )
                conflict_writers[(chr_id, start, end)].write(
                    "##gff-version 3\n"
                )

        merged_records = []
        conflict_counts = {}
        for index, path in enumerate(dedup_paths):
            source_name = re.sub(
                r".GXFcat.*$", "", os.path.basename(path)
            )
            for record in iter_gxf(path):
                chr_id = record.chr
                start, end = int(record.start), int(record.end)
                target = None
                for cur_start, cur_end in chr2conflicts.get(chr_id, []):
                    if start > cur_end or end < cur_start:
                        continue
                    target = (chr_id, cur_start, cur_end)
                    break
                if target is not None:
                    record.attributes["DupSource"] = [source_name]
                    writer = conflict_writers[target]
                    line = _format(record)
                    writer.write(line + "\n")
                    conflict_counts[target] = (
                        conflict_counts.get(target, 0) + 1
                    )
                else:
                    merged_records.append(record)
        for writer in conflict_writers.values():
            writer.close()

        write_records(out_path, merged_records, GFF3, header=True)
        log(f"[GXFCat] Merged {len(in_paths)} file(s).")
        if conflict_paths:
            log(
                f"[GXFCat] {len(conflict_paths)} conflict region file(s) written."
            )
        return {
            "inputs": len(in_paths),
            "records": len(merged_records),
            "conflict_files": conflict_paths,
            "conflict_records": sum(conflict_counts.values()),
        }
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


def _format(record):
    from gntools.tools.gxf_io import format_gff3_record

    return format_gff3_record(record)


class GxfCatController(GxfPageController):
    def setup(self):
        self.input_textview = self.builder.get_object("input_list_textview")
        self.add_btn = self.builder.get_object("add_files_btn")
        self.output_entry = self.builder.get_object("output_gxf_entry")
        self.output_btn = self.builder.get_object("output_gxf_btn")
        self.conflict_entry = self.builder.get_object("conflict_prefix_entry")
        self.conflict_btn = self.builder.get_object("conflict_prefix_btn")

        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Merged GXF File",
        )
        bind_file_chooser(
            self.conflict_btn, self.conflict_entry, self.window,
            mode="save", title="Set Conflict File Prefix",
        )
        self.add_btn.connect("clicked", self._on_add_files)
        drop = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        drop.connect("drop", self._on_multi_drop)
        self.input_textview.add_controller(drop)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _append_paths(self, paths):
        buffer = self.input_textview.get_buffer()
        current = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        prefix = "" if not current or current.endswith("\n") else "\n"
        buffer.insert(buffer.get_end_iter(), prefix + "\n".join(paths) + "\n")

    def _on_add_files(self, btn):
        dialog = Gtk.FileDialog(title="Select GXF Files")
        dialog.open_multiple(
            self.window, None, self._on_files_selected
        )

    def _on_files_selected(self, dialog, result):
        try:
            files = dialog.open_multiple_finish(result)
        except Exception:
            return
        paths = [item.get_path() for item in files if item.get_path()]
        if paths:
            self._append_paths(paths)

    def _on_multi_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        paths = [item.get_path() for item in files if item.get_path()]
        paths = [path for path in paths if os.path.isfile(path)]
        if not paths:
            return False
        self._append_paths(paths)
        return True

    def _input_paths(self):
        buffer = self.input_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_run_clicked(self, btn):
        in_paths = self._input_paths()
        out_path = self.output_entry.get_text().strip()
        conflict_prefix = self.conflict_entry.get_text().strip()
        if not in_paths:
            self._append_log(
                "[GXFCat] Error: add at least one input GXF file."
            )
            return
        missing = [path for path in in_paths if not os.path.isfile(path)]
        if missing:
            self._append_log(
                f"[GXFCat] Error: input file(s) not found: "
                f"{', '.join(missing[:3])}"
            )
            return
        if not out_path:
            first = os.path.basename(in_paths[0])
            out_path = os.path.join(
                os.path.dirname(in_paths[0]) or ".",
                os.path.splitext(first)[0] + ".merged.gff3",
            )
        elif os.path.isdir(out_path):
            first = os.path.basename(in_paths[0])
            out_path = os.path.join(
                out_path, os.path.splitext(first)[0] + ".merged.gff3"
            )
        if not conflict_prefix:
            conflict_prefix = re.sub(
                r"\.(gff3|gtf|gff)$", "", out_path
            ) + ".conflict"

        self._append_log(
            f"[GXFCat] Starting: {len(in_paths)} file(s) -> {out_path}"
        )
        self._append_log(f"[GXFCat] Conflict prefix: {conflict_prefix}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFCat] Error: {error}")
                self._set_result(f"# GXF Cat\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFCat] Finished: {stats['records']} merged record(s), "
                f"{len(stats['conflict_files'])} conflict file(s) with "
                f"{stats['conflict_records']} record(s)."
            )
            self._append_log(f"[GXFCat] Merged output: {out_path}")
            lines = [
                "# GXF Cat",
                f"Input files: {stats['inputs']}",
                f"Merged output: {out_path}",
                f"Merged records: {stats['records']}",
                f"Conflict files: {len(stats['conflict_files'])}",
                f"Conflict records: {stats['conflict_records']}",
            ]
            if stats["conflict_files"]:
                lines.append("")
                lines.append("Conflict region files:")
                lines.extend(f"  {path}" for path in stats["conflict_files"])
            self._set_result("\n".join(lines) + "\n")

        self.run_in_background(
            lambda: cat_gxf(
                in_paths, out_path, conflict_prefix,
                log=self._append_log,
            ),
            done,
        )
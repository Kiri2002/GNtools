# mcscanx_text_merge.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Text Merge for MCScanX: concatenate text/GXF inputs or merge collinear
# blocks into the pair table used by TBtools synteny views.

import os
import re
import tempfile

MERGE_MODES = ["PlainText", "GtfGff2SimGxf", "Collinear"]
BLANK = re.compile(r"\s*")


def read_file_list(path, text=""):
    raw = ""
    if path:
        if not os.path.isfile(path):
            raise ValueError(f"File list not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    files = []
    for line in raw.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        files.append(line)
    return files


def merge_plain_text(files, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    for path in files:
        if not os.path.isfile(path):
            raise ValueError(f"Input file not found: {path}")
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        for path in files:
            with open(path, "r", encoding="utf-8",
                      errors="replace") as reader:
                for line in reader:
                    line = line.rstrip("\r\n")
                    if line.startswith("^#") or BLANK.fullmatch(line):
                        continue
                    writer.write(line)
                    writer.write("\n")
    log(f"[MCScanXMerge] Merged {len(files)} file(s) as plain text")
    log(f"[MCScanXMerge] Wrote {out_path}")
    return out_path


def merge_gxf(files, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    from gntools.tools.gxf_gene_position_info_extract import (
        extract_gene_position,
    )

    temporary = []
    try:
        for index, path in enumerate(files):
            if not os.path.isfile(path):
                raise ValueError(f"Input GXF not found: {path}")
            handle, temp_path = tempfile.mkstemp(
                suffix=".pos", prefix="gntools-mcscanx-"
            )
            os.close(handle)
            temporary.append(temp_path)
            extract_gene_position(path, "cds", gene_output_path=temp_path,
                                  chr_output_path=None, display_limit=1)
        return merge_plain_text(temporary, out_path, log=log)
    finally:
        for path in temporary:
            try:
                os.unlink(path)
            except OSError:
                pass


def merge_collinear(files, out_path, min_block_size=5, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    blocks = {}
    kept_blocks = 0
    written = 0
    for path in files:
        if not os.path.isfile(path):
            raise ValueError(f"Collinear file not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as reader:
            for line in reader:
                line = line.rstrip("\r\n")
                if line.startswith("#"):
                    continue
                columns = re.sub(r"^\s+", "", line).split("\t")
                if len(columns) < 3:
                    continue
                try:
                    block = int(columns[0].split("-")[0])
                except ValueError:
                    continue
                blocks.setdefault(block, []).append(
                    (columns[1], columns[2])
                )
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        for block in sorted(blocks):
            pairs = blocks[block]
            if len(pairs) < min_block_size:
                continue
            kept_blocks += 1
            for first, second in pairs:
                writer.write(f"{first}\t{second}\n")
                written += 1
    log(f"[MCScanXMerge] Kept {kept_blocks} block(s), {written} pair(s)")
    log(f"[MCScanXMerge] Wrote {out_path}")
    return out_path


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class McscanxTextMergeController(GxfPageController):
    def setup(self):
        self.list_entry = self.builder.get_object("list_entry")
        self.list_btn = self.builder.get_object("list_btn")
        self.files_textview = self.builder.get_object("files_textview")
        self.mode_combo = self.builder.get_object("mode_combo")
        self.block_spin = self.builder.get_object("block_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.list_btn, self.list_entry, self.window,
                          mode="open", title="Select File List")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Merged File")
        for name in MERGE_MODES:
            self.mode_combo.append_text(name)
        self.mode_combo.set_active(0)
        for entry in (self.list_entry, self.output_entry):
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
        list_path = self.list_entry.get_text().strip()
        if list_path and not os.path.isfile(list_path):
            self._append_log("[MCScanXMerge] Error: file list not found.")
            return
        buffer = self.files_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        try:
            files = read_file_list(list_path, text if not list_path else "")
        except ValueError as error:
            self._append_log(f"[MCScanXMerge] Error: {error}")
            return
        if not files:
            self._append_log(
                "[MCScanXMerge] Error: provide a file list or paste paths."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or (
                os.path.dirname(files[0]) if files else "."
            ) or "."
            output = os.path.join(directory, "MergedMCScanX.txt")
        mode = self.mode_combo.get_active_text() or "PlainText"
        self._append_log(f"[MCScanXMerge] Merging {len(files)} file(s) "
                         f"({mode}) ...")

        def work():
            if mode == "GtfGff2SimGxf":
                merge_gxf(files, output, log=self._append_log)
            elif mode == "Collinear":
                merge_collinear(
                    files, output,
                    min_block_size=int(self.block_spin.get_value()),
                    log=self._append_log,
                )
            else:
                merge_plain_text(files, output, log=self._append_log)
            return {"out_path": output, "files": len(files), "mode": mode}

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MCScanXMerge] Error: {error}")
                self._set_result(
                    f"# Text Merge for MCScanX\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MCScanXMerge] Done.")
            self._set_result(
                "# Text Merge for MCScanX\n"
                f"Files: {stats['files']}\n"
                f"Mode: {stats['mode']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(work, done)

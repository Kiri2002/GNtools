# gxf_rename.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Rename: rename IDs/Parents (or GTF gene_id/transcript_id) with an
# OldName<TAB>NewName map. Mirrors TBtools GXFRenamer.

import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.tools.gxf_io import detect_gxf_type, iter_gxf, write_records  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

RENAME_KEYS = ["ID", "Parent", "gene_id", "transcript_id", "name"]


def parse_rename_map(text):
    mapping = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        columns = line.split("\t")
        if len(columns) < 2:
            raise ValueError(
                f"Invalid rename map line (expected OldName<TAB>NewName): "
                f"{line!r}"
            )
        mapping[columns[0].strip()] = columns[1].strip()
    return mapping


def rename_gxf(in_path, out_path, map_text):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    mapping = parse_rename_map(map_text)
    records = []
    renamed = 0
    for record in iter_gxf(in_path, gxf_type):
        for key in RENAME_KEYS:
            values = record.attributes.get(key)
            if not values:
                continue
            new_values = []
            for value in values:
                if value in mapping:
                    new_values.append(mapping[value])
                    renamed += 1
                else:
                    new_values.append(value)
            record.attributes[key] = new_values
        records.append(record)
    write_records(out_path, records, gxf_type, header=False)
    return {
        "type": gxf_type,
        "records": len(records),
        "renamed": renamed,
        "map_size": len(mapping),
    }


class GxfRenameController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_entry = builder.get_object("input_gxf_entry")
        self.input_btn = builder.get_object("input_gxf_btn")
        self.map_notebook = builder.get_object("map_notebook")
        self.map_entry = builder.get_object("map_file_entry")
        self.map_btn = builder.get_object("map_file_btn")
        self.map_textview = builder.get_object("map_textview")
        self.output_entry = builder.get_object("output_gxf_entry")
        self.output_btn = builder.get_object("output_gxf_btn")
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._busy = False
        self._connect_signals()
        self._setup_dnd()

    def _connect_signals(self):
        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.map_btn, self.map_entry, self.window,
            mode="open", title="Select Rename Map File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Output GXF File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _setup_dnd(self):
        for entry, is_output in (
            (self.input_entry, False),
            (self.output_entry, True),
            (self.map_entry, False),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_entry_drop, entry, is_output)
            entry.add_controller(target)

    def _on_entry_drop(self, target, value, x, y, entry, is_output):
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

    def _append_log(self, text):
        def update():
            buf = self.log_textview.get_buffer()
            buf.insert(buf.get_end_iter(), text + "\n")
            mark = buf.create_mark(None, buf.get_end_iter(), False)
            self.log_textview.scroll_mark_onscreen(mark)

        GLib.idle_add(update)

    def _set_result(self, text):
        def update():
            self.result_textview.get_buffer().set_text(text)

        GLib.idle_add(update)

    def _start_pulse(self):
        self.progress_bar.set_fraction(0.0)

        def pulse():
            self.progress_bar.pulse()
            return True

        self._pulse_id = GLib.timeout_add(100, pulse)

    def _stop_pulse(self):
        if self._pulse_id is not None:
            GLib.source_remove(self._pulse_id)
            self._pulse_id = None
        self.progress_bar.set_fraction(0.0)

    def _map_text(self):
        text = self.map_textview.get_buffer()
        return text.get_text(text.get_start_iter(), text.get_end_iter(), True)

    def _on_run_clicked(self, btn):
        if self._busy:
            return
        in_path = self.input_entry.get_text().strip()
        out_path = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFRename] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        pasted = self._map_text()
        if pasted.strip():
            map_text = pasted
            map_source = "paste"
        else:
            map_path = self.map_entry.get_text().strip()
            if not map_path or not os.path.isfile(map_path):
                self._append_log(
                    f"[GXFRename] Error: rename map neither pasted nor found: "
                    f"{map_path or '(not set)'}"
                )
                return
            try:
                with open(map_path, "r", encoding="utf-8", errors="replace") as handle:
                    map_text = handle.read()
            except OSError as exc:
                self._append_log(f"[GXFRename] Error: {exc}")
                return
            map_source = map_path
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0] + ".renamed.gxf",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0] + ".renamed.gxf",
            )

        self._busy = True
        btn.set_sensitive(False)
        self._start_pulse()
        self._append_log(f"[GXFRename] Starting: {in_path} -> {out_path}")
        self._append_log(f"[GXFRename] Rename map: {map_source}")

        def on_done(stats, error):
            self._stop_pulse()
            btn.set_sensitive(True)
            self._busy = False
            if error is not None:
                self._append_log(f"[GXFRename] Error: {error}")
                self._set_result(f"# GXF Rename\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFRename] Finished: {stats['records']} record(s), "
                f"{stats['renamed']} attribute value(s) renamed, "
                f"{stats['map_size']} map entr(ies)."
            )
            self._append_log(f"[GXFRename] Output: {out_path}")
            self._set_result(
                "# GXF Rename\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Format: {stats['type']}\n"
                f"Records: {stats['records']}\n"
                f"Renamed values: {stats['renamed']}\n"
                f"Map entries: {stats['map_size']}\n"
            )

        def worker():
            try:
                stats = rename_gxf(in_path, out_path, map_text)
            except Exception as exc:  # noqa: BLE001 - reported in the UI
                GLib.idle_add(on_done, None, str(exc))
                return
            GLib.idle_add(on_done, stats, None)

        threading.Thread(target=worker, daemon=True).start()
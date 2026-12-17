# gxf_select.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Select: keep only GFF3/GTF records whose ID/Parent (or
# transcript_id/gene_id) appears in an ID list. Mirrors TBtools GXFfilter.

import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.tools.gxf_io import (  # noqa: E402
    GFF3,
    detect_gxf_type,
    iter_gxf,
    write_records,
)
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


def parse_id_list(text):
    """TBtools FileTools.fileToHashSet keeps whole lines as IDs."""
    return {line for line in text.splitlines() if line != ""}


def select_gxf(in_path, out_path, id_text):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    id_set = parse_id_list(id_text)
    keys = ["ID", "Parent"] if gxf_type == GFF3 else ["transcript_id", "gene_id"]
    kept = 0
    records = []
    for record in iter_gxf(in_path, gxf_type):
        retained = False
        for key in keys:
            values = record.attributes.get(key)
            if values and any(value in id_set for value in values):
                retained = True
                break
        if not retained:
            continue
        records.append(record)
        kept += 1
    # TBtools uses Gff3Writer (with header) for GFF3 and GtfWriter (no header,
    # unquoted values) for GTF.
    write_records(
        out_path, records, gxf_type,
        header=(gxf_type == GFF3), quoted=False,
    )
    return {
        "type": gxf_type,
        "records": kept,
        "ids": len(id_set),
    }


class GxfSelectController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_entry = builder.get_object("input_gxf_entry")
        self.input_btn = builder.get_object("input_gxf_btn")
        self.id_entry = builder.get_object("id_list_entry")
        self.id_btn = builder.get_object("id_list_btn")
        self.id_textview = builder.get_object("id_textview")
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
            self.id_btn, self.id_entry, self.window,
            mode="open", title="Select ID List File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Selected GXF File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _setup_dnd(self):
        for entry, is_output in (
            (self.input_entry, False),
            (self.id_entry, False),
            (self.output_entry, True),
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

    def _on_run_clicked(self, btn):
        if self._busy:
            return
        in_path = self.input_entry.get_text().strip()
        out_path = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFSelect] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        buffer = self.id_textview.get_buffer()
        pasted = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        if pasted.strip():
            id_text = pasted
            id_source = "paste"
        else:
            id_path = self.id_entry.get_text().strip()
            if not id_path or not os.path.isfile(id_path):
                self._append_log(
                    f"[GXFSelect] Error: ID list neither pasted nor found: "
                    f"{id_path or '(not set)'}"
                )
                return
            try:
                with open(id_path, "r", encoding="utf-8", errors="replace") as handle:
                    id_text = handle.read()
            except OSError as exc:
                self._append_log(f"[GXFSelect] Error: {exc}")
                return
            id_source = id_path
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0] + ".selected.gxf",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0] + ".selected.gxf",
            )

        self._busy = True
        btn.set_sensitive(False)
        self._start_pulse()
        self._append_log(f"[GXFSelect] Starting: {in_path} -> {out_path}")
        self._append_log(f"[GXFSelect] ID list: {id_source}")

        def on_done(stats, error):
            self._stop_pulse()
            btn.set_sensitive(True)
            self._busy = False
            if error is not None:
                self._append_log(f"[GXFSelect] Error: {error}")
                self._set_result(f"# GXF Select\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFSelect] Finished: {stats['records']} record(s) kept "
                f"from a {stats['ids']}-ID list ({stats['type']})."
            )
            self._append_log(f"[GXFSelect] Output: {out_path}")
            self._set_result(
                "# GXF Select\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Format: {stats['type']}\n"
                f"ID list entries: {stats['ids']}\n"
                f"Records kept: {stats['records']}\n"
            )

        def worker():
            try:
                stats = select_gxf(in_path, out_path, id_text)
            except Exception as exc:  # noqa: BLE001 - reported in the UI
                GLib.idle_add(on_done, None, str(exc))
                return
            GLib.idle_add(on_done, stats, None)

        threading.Thread(target=worker, daemon=True).start()
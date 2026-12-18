# meme_mast_xml_to_tab.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# MEME/MAST Xml to Tab: convert a MEME or MAST result XML into the
# SeqID/SeqLength/MotifId/Start/Length table used by TBtools.

import os

from gntools.tools.motif_pattern import parse_motif_hits


def meme_mast_xml_to_tab(xml_path, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(xml_path):
        raise ValueError(f"XML not found: {xml_path}")
    hits_by_sequence, _max_motif = parse_motif_hits(xml_path)
    rows = 0
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("SeqID\tSeqLength\tMotifId\tStart\tLength\n")
        for name, length, hits in hits_by_sequence:
            for start, hit_length, index, _rc in hits:
                handle.write(
                    f"{name}\t{length}\t{index}\t{start}\t{hit_length}\n"
                )
                rows += 1
    log(f"[MEMEXml2Tab] {len(hits_by_sequence)} sequence(s), {rows} hit(s)")
    log(f"[MEMEXml2Tab] Wrote {out_path}")
    return {
        "out_path": out_path,
        "sequences": len(hits_by_sequence),
        "hits": rows,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MemeMastXmlToTabController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select MEME or MAST XML",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Tab-delimited Table",
        )
        for entry in (self.input_entry, self.output_entry):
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
        path = self.input_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log(
                "[MEMEXml2Tab] Error: select a MEME or MAST XML file."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "MemeMastXml.tab")
        self._append_log(f"[MEMEXml2Tab] Parsing {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MEMEXml2Tab] Error: {error}")
                self._set_result(
                    f"# MEME/MAST Xml to Tab\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MEMEXml2Tab] Done.")
            self._set_result(
                "# MEME/MAST Xml to Tab\n"
                f"Sequences: {stats['sequences']}\n"
                f"Motif hits: {stats['hits']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: meme_mast_xml_to_tab(
                path, output, log=self._append_log
            ),
            done,
        )

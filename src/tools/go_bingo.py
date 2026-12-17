# go_bingo.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Prepare GO Annotation for BiNGO in Cytoscape: converts a query2GO table
# into BiNGO's `gene = 0000001` annotation file (TBtools
# FormatGOannotation2BinGO port).

import os
import re

_HEADER = (
    "(species=Non-model)(type=All)"
    "(curator=TBtools-Feaure request from www.OmicShare.com-)\n"
)


def format_go_annotation_for_bingo(query2go_path, out_path, log=None):
    """Writes the BiNGO annotation file and returns simple statistics."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(query2go_path):
        raise ValueError(f"query2GO file not found: {query2go_path}")
    rows = 0
    genes = 0
    skipped = 0
    with open(query2go_path, "r", encoding="utf-8", errors="replace") as reader:
        lines = [line.rstrip("\n") for line in reader]
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(_HEADER)
        for line in lines:
            info = line.split("\t")
            if len(info) < 2 or not info[1]:
                continue
            gene_ids = info[0].split(",")
            if len(info) > 2:
                go_ids = [value for value in info[1:] if value]
            else:
                go_ids = [value for value in info[1].split(",") if value]
            for gene_id in gene_ids:
                for go_id in go_ids:
                    cleaned = re.sub(r"[^GO:0-9]", "", go_id)
                    if not cleaned:
                        log(f"[BiNGO] Malformed annotation line: {line}")
                        skipped += 1
                        continue
                    if cleaned.startswith("GO:"):
                        goid = cleaned.split(":")[1]
                    elif len(cleaned) == 7:
                        goid = cleaned
                    elif len(cleaned) < 7:
                        goid = "0" * (7 - len(cleaned)) + cleaned
                    else:
                        goid = ""
                    if not goid:
                        skipped += 1
                    writer.write(f"{gene_id} = {goid}\n")
                    rows += 1
                genes += 1
    log(
        f"[BiNGO] Wrote {rows} annotation row(s) for {genes} gene record(s) "
        f"to {out_path}"
    )
    return {
        "out_path": out_path,
        "rows": rows,
        "genes": genes,
        "skipped": skipped,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GoBingoController(GxfPageController):
    def setup(self):
        self.query2go_entry = self.builder.get_object("query2go_entry")
        self.query2go_btn = self.builder.get_object("query2go_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.query2go_btn, self.query2go_entry, self.window,
            mode="open", title="Select query2GO File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save BiNGO Annotation File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        query2go = self.query2go_entry.get_text().strip()
        if not query2go or not os.path.isfile(query2go):
            self._append_log("[BiNGO] Error: set a valid query2GO file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(query2go) or "."
            output = os.path.join(directory, "GOanotationForBinGO.txt")
        self._append_log(f"[BiNGO] Starting -> {output}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BiNGO] Error: {error}")
                self._set_result(f"# Prepare GO Annotation for BiNGO\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[BiNGO] Done: {stats['rows']} rows, {stats['genes']} genes."
            )
            preview = ""
            try:
                with open(stats["out_path"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(200000)
            except OSError:
                pass
            self._set_result(
                "# Prepare GO Annotation for BiNGO in Cytoscape\n"
                f"Rows: {stats['rows']}\n"
                f"Gene records: {stats['genes']}\n"
                f"Skipped entries: {stats['skipped']}\n"
                f"Output: {stats['out_path']}\n"
                "\n" + preview
            )

        self.run_in_background(
            lambda: format_go_annotation_for_bingo(
                query2go, output, log=self._append_log
            ),
            done,
        )

# eggnog_helper.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# eggNOG-mapper Helper: splits an emapper annotations file into description,
# GO, KEGG (EC / Knum / pathway) and Pfam tables (TBtools eggnogMapperHelper).

import os

_COLUMNS = 21


def eggnog_helper(annotation_path, out_dir, log=None):
    """Writes the six TBtools helper tables and returns their paths."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(annotation_path):
        raise ValueError(f"emapper annotation file not found: {annotation_path}")
    os.makedirs(out_dir, exist_ok=True)
    name = os.path.basename(annotation_path)
    targets = {
        "description": os.path.join(out_dir, name + ".description.txt"),
        "go": os.path.join(out_dir, name + ".GO.txt"),
        "ec": os.path.join(out_dir, name + ".KEGG_EC.txt"),
        "knum": os.path.join(out_dir, name + ".KEGG_Knum.txt"),
        "pathway": os.path.join(out_dir, name + ".KEGG_Pathway.txt"),
        "pfam": os.path.join(out_dir, name + ".pfam.domain.txt"),
    }
    handles = {
        key: open(path, "w", encoding="utf-8", newline="\n")
        for key, path in targets.items()
    }
    records = 0
    skipped = 0
    try:
        with open(annotation_path, "r", encoding="utf-8",
                  errors="replace") as reader:
            for line in reader:
                line = line.rstrip("\n")
                if not line.strip() or line.startswith("#"):
                    continue
                columns = line.split("\t")
                if len(columns) < _COLUMNS:
                    skipped += 1
                    log(
                        f"[EggNOGHelper] Skip a line with {len(columns)} "
                        f"columns (expected {_COLUMNS})."
                    )
                    continue
                query = columns[0]
                description = columns[7]
                preferred = columns[8]
                if preferred == "-":
                    handles["description"].write(query + "\t" + description)
                else:
                    handles["description"].write(
                        query + "\t" + description + "(" + preferred + ")"
                    )
                handles["description"].write("\n")
                _write_items(handles["go"], query, columns[9])
                _write_items(handles["ec"], query, columns[10])
                if columns[11] != "-":
                    for item in columns[11].split(","):
                        handles["knum"].write(
                            query + "\t" + item.replace("ko:", "", 1) + "\n"
                        )
                _write_items(handles["pathway"], query, columns[12])
                _write_items(handles["pfam"], query, columns[20])
                records += 1
    finally:
        for handle in handles.values():
            handle.close()
    log(
        f"[EggNOGHelper] Wrote {records} record(s) to six tables in {out_dir}"
    )
    return {
        "out_dir": out_dir,
        "files": targets,
        "records": records,
        "skipped": skipped,
    }


def _write_items(handle, query, field):
    if field == "-":
        return
    for item in field.split(","):
        handle.write(query + "\t" + item + "\n")


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class EggnogHelperController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_dir_entry = self.builder.get_object("output_dir_entry")
        self.output_dir_btn = self.builder.get_object("output_dir_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select emapper.annotations File",
        )
        bind_file_chooser(
            self.output_dir_btn, self.output_dir_entry, self.window,
            mode="folder", title="Select Output Directory",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        annotation = self.input_entry.get_text().strip()
        if not annotation or not os.path.isfile(annotation):
            self._append_log(
                "[EggNOGHelper] Error: set a valid emapper annotations file."
            )
            return
        out_dir = self.output_dir_entry.get_text().strip()
        if not out_dir:
            out_dir = os.path.dirname(annotation) or "."
        self._append_log(f"[EggNOGHelper] Starting -> {out_dir}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[EggNOGHelper] Error: {error}")
                self._set_result(f"# eggNOG-mapper Helper\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[EggNOGHelper] Done: {stats['records']} record(s)."
            )
            lines = [
                "# eggNOG-mapper Helper",
                f"Records: {stats['records']}",
                f"Skipped rows: {stats['skipped']}",
                "",
                "Output files:",
            ]
            for key, path in stats["files"].items():
                lines.append(f"  {key}: {path}")
            self._set_result("\n".join(lines) + "\n")

        self.run_in_background(
            lambda: eggnog_helper(annotation, out_dir, log=self._append_log),
            done,
        )

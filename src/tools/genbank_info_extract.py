# genbank_info_extract.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Genbank Info. Extract: turn a GenBank flat file into a one-row-per-record
# metadata table, a port of TBtools' genbank2InfoTab.

import gzip
import os
import re

HEADERS = [
    "locus", "definition", "accession", "version", "keyword", "source",
    "source_organism", "feature_source_organism", "feature_source_mol_type",
    "feature_source_strain", "feature_source_isolate",
    "feature_source_isolation_source", "feature_source_db_xerf",
    "feature_source_lab_host", "feature_source_country",
    "feature_source_collection_date", "feature_source_collected_by",
    "feature_source_identified_by",
]

_FEATURE_FIELDS = [
    ("/organism=", "feature_source_organism"),
    ("/mol_type=", "feature_source_mol_type"),
    ("/strain=", "feature_source_strain"),
    ("/isolate=", "feature_source_isolate"),
    ("/isolation_source=", "feature_source_isolation_source"),
    ("/db_xref=", "feature_source_db_xerf"),
    ("/lab_host=", "feature_source_lab_host"),
    ("/country=", "feature_source_country"),
    ("/collection_date=", "feature_source_collection_date"),
    ("/collected_by=", "feature_source_collected_by"),
    ("/identified_by=", "feature_source_identified_by"),
]

_BLANK = re.compile(r"\s*", re.ASCII)


def read_entries(lines):
    """Groups lines into GenBank entries the way GBFFreader does."""
    entries = []
    index = 0
    total = len(lines)
    while index < total and (
        _BLANK.fullmatch(lines[index]) or lines[index].startswith(" ")
    ):
        index += 1
    while index < total:
        entry = [lines[index]]
        index += 1
        while index < total:
            line = lines[index]
            if _BLANK.fullmatch(line):
                index += 1
                continue
            if not line.startswith(" "):
                break
            entry.append(line)
            index += 1
        entries.append(entry)
    return entries


def _java_list_to_string(values):
    return "[" + ", ".join(values) + "]"


def extract_record(entry):
    """Builds the metadata dict for one entry (empty dict if no LOCUS)."""
    record = {}
    tag = re.split(r"\s+", entry[0], maxsplit=1)
    part = tag[0]
    rest = tag[1] if len(tag) > 1 else ""
    if part.startswith("LOCUS"):
        record["locus"] = re.split(r"\s+", rest, maxsplit=1)[0]
    elif part.startswith("DEFINITION"):
        value = rest + " "
        for line in entry[1:]:
            value += _java_list_to_string(entry) + " "
        record["definition"] = value[:-1]
    elif part.startswith("ACCESSION"):
        value = rest + " "
        for line in entry[1:]:
            value += _java_list_to_string(entry) + " "
        record["accession"] = value[:-1]
    elif part.startswith("VERSION"):
        value = rest + " "
        for line in entry[1:]:
            value += _java_list_to_string(entry) + " "
        record["version"] = value[:-1]
    elif part.startswith("KEYWORDS"):
        value = rest + " "
        for line in entry[1:]:
            value += _java_list_to_string(entry) + " "
        record["keyword"] = value[:-1]
    elif part.startswith("SOURCE"):
        record["source"] = rest
        organism = " "
        for line in entry[1:]:
            if "ORGANISM" in line:
                organism += re.split(r"\s+", line, maxsplit=1)[1] + " "
            else:
                organism += line + " "
        record["source_organism"] = organism[:-1]
    elif part.startswith("FEATURES"):
        for line in entry[1:]:
            for marker, field in _FEATURE_FIELDS:
                if marker in line:
                    record[field] = line.split("=", 1)[1].replace('"', "")
                    break
    return record


def genbank_info_table(text, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    lines = text.splitlines()
    entries = read_entries(lines)
    rows = []
    current = {}
    for entry in entries:
        part = re.split(r"\s+", entry[0], maxsplit=1)[0]
        update = extract_record(entry)
        if part.startswith("LOCUS"):
            current = update
        elif part != "//":
            current.update(update)
        else:
            if not current:
                log("[GenbankInfo] Skip terminator without a record.")
                continue
            rows.append(
                [str(current.get(name, "")) for name in HEADERS]
            )
            log(f"[GenbankInfo] {current.get('locus', '')}")
            current = {}
    return "\t".join(HEADERS) + "\n" + "".join(
        "\t".join(row) + "\t\n" for row in rows
    )


def _open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace",
                         newline=None)
    return open(path, "r", encoding="utf-8", errors="replace", newline=None)


def genbank_info_extract(in_path, out_path=None, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input file not found: {in_path}")
    with _open_text(in_path) as handle:
        text = handle.read()
    result = genbank_info_table(text, log=log)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[GenbankInfo] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GenbankInfoExtractController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select GenBank File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Info Table",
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
        in_path = self.input_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                "[GenbankInfo] Error: select an existing GenBank file."
            )
            return
        out_path = self.output_entry.get_text().strip()
        self._append_log(f"[GenbankInfo] Parsing {in_path} ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[GenbankInfo] Error: {error}")
                self._set_result(
                    f"# Genbank Info. Extract\n\nError:\n{error}\n"
                )
                return
            self._append_log("[GenbankInfo] Done.")
            heading = "# Genbank Info. Extract\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: genbank_info_extract(
                in_path, out_path or None, log=self._append_log
            ),
            done,
        )

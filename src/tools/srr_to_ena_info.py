# srr_to_ena_info.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# SRR Number to ENA Info.: fetch ENA read_run metadata for a list of SRA
# accessions.

import os
import time
import urllib.parse
import urllib.request

FIELDS = (
    "study_accession,sample_accession,secondary_sample_accession,"
    "experiment_accession,run_accession,tax_id,scientific_name,"
    "instrument_model,library_layout,fastq_ftp,fastq_galaxy,submitted_ftp,"
    "submitted_galaxy,sra_ftp,sra_galaxy,sra_aspera,fastq_aspera"
)
BASE_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
HEADER = (
    "study_accession\tsample_accession\tsecondary_sample_accession\t"
    "experiment_accession\trun_accession\ttax_id\tscientific_name\t"
    "instrument_model\tlibrary_layout\tfastq_ftp\tfastq_galaxy\t"
    "submitted_ftp\tsubmitted_galaxy\tsra_ftp\tsra_galaxy  sra_aspera  "
    "fastq_aspera"
)


def read_accessions(path, text=""):
    raw = ""
    if path:
        if not os.path.isfile(path):
            raise ValueError(f"Accession list not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    accessions = []
    for line in raw.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        for token in line.replace(",", " ").split():
            if token not in accessions:
                accessions.append(token)
    return accessions


def fetch_ena_info(accession):
    query = urllib.parse.urlencode(
        {"accession": accession, "result": "read_run", "fields": FIELDS,
         "limit": "0"}
    )
    request = urllib.request.Request(
        f"{BASE_URL}?{query}",
        headers={"User-Agent": "GNtools/0.1 (ENA read_run info)"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        payload = response.read().decode("utf-8", "replace")
    lines = payload.split("\n")
    return lines[1] if len(lines) > 1 else ""


def srr_to_ena_info(accessions, out_path, delay=0.3, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not accessions:
        raise ValueError("No SRA accessions were provided.")
    rows = []
    failed = []
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(HEADER)
        writer.write("\n")
        for index, accession in enumerate(accessions):
            try:
                row = fetch_ena_info(accession)
            except Exception as error:  # noqa: BLE001
                failed.append(accession)
                log(f"[SRR2ENA] {accession}: {error}")
                row = ""
            writer.write(row)
            writer.write("\n")
            if row:
                rows.append(row)
            log(f"[SRR2ENA] {index + 1}/{len(accessions)} {accession}")
            if delay and index + 1 < len(accessions):
                time.sleep(delay)
    log(f"[SRR2ENA] {len(rows)} row(s) written for "
        f"{len(accessions)} accession(s)")
    log(f"[SRR2ENA] Wrote {out_path}")
    if failed:
        log("[SRR2ENA] Failed: " + ", ".join(failed[:10]))
    return {"out_path": out_path, "rows": len(rows),
            "accessions": len(accessions), "failed": failed}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class SrrToEnaInfoController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.accession_textview = self.builder.get_object("accession_textview")
        self.delay_spin = self.builder.get_object("delay_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Accession List",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save ENA Info Table",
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
        if path and not os.path.isfile(path):
            self._append_log("[SRR2ENA] Error: accession list not found.")
            return
        buffer = self.accession_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        try:
            accessions = read_accessions(path, text if not path else "")
        except ValueError as error:
            self._append_log(f"[SRR2ENA] Error: {error}")
            return
        if not accessions:
            self._append_log(
                "[SRR2ENA] Error: provide a file or paste accessions."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or (os.path.dirname(path) if path else ".") or "."
            output = os.path.join(directory, "EnaInfo.tab")
        self._append_log(f"[SRR2ENA] Fetching {len(accessions)} accession(s) ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[SRR2ENA] Error: {error}")
                self._set_result(
                    f"# SRR Number to ENA Info.\n\nError:\n{error}\n"
                )
                return
            self._append_log("[SRR2ENA] Done.")
            with open(stats["out_path"], "r", encoding="utf-8") as handle:
                preview = handle.read(100000)
            self._set_result(
                "# SRR Number to ENA Info.\n"
                f"Accessions: {stats['accessions']}\n"
                f"Rows: {stats['rows']}\n"
                f"Failed: {len(stats['failed'])}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: srr_to_ena_info(
                accessions, output,
                delay=self.delay_spin.get_value(),
                log=self._append_log,
            ),
            done,
        )

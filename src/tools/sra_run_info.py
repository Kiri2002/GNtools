# sra_run_info.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# SRA Run to Info. Tab: query E-utilities for SRA accession lists and merge
# the run tables produced by the SRA XML parser.

import os
import time
import urllib.parse
import urllib.request

from gntools.tools.sra_xml_to_table import parse_sra_xml

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def read_accessions(path, text):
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
            if token and token not in accessions:
                accessions.append(token)
    return accessions


def _download(url, dest):
    request = urllib.request.Request(
        url, headers={"User-Agent": "GNtools/0.1 (SRA batch fetch)"}
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        payload = response.read()
    with open(dest, "wb") as handle:
        handle.write(payload)


def sra_run_info(accessions, out_path, batch_size=10, delay=1.0, log=None,
                 opener=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not accessions:
        raise ValueError("No SRA accessions were provided.")
    import tempfile

    rows = []
    header = None
    failed = []
    for start in range(0, len(accessions), batch_size):
        batch = accessions[start:start + batch_size]
        log(f"[SRARun] Fetching {', '.join(batch)}")
        query = urllib.parse.urlencode({"db": "sra", "id": ",".join(batch)})
        handle, xml_path = tempfile.mkstemp(suffix=".xml", prefix="gntools-sra-")
        os.close(handle)
        handle, tab_path = tempfile.mkstemp(suffix=".tab", prefix="gntools-sra-")
        os.close(handle)
        try:
            _download(f"{EFETCH}?{query}", xml_path)
        except Exception as error:  # noqa: BLE001
            failed.extend(batch)
            log(f"[SRARun] Error fetching batch: {error}")
            _cleanup(xml_path, tab_path)
            continue
        try:
            parse_sra_xml(xml_path, tab_path, log=None)
        except Exception as error:  # noqa: BLE001
            failed.extend(batch)
            log(f"[SRARun] Cannot parse batch: {error}")
            _cleanup(xml_path, tab_path)
            continue
        with open(tab_path, "r", encoding="utf-8") as tab:
            for line in tab:
                line = line.rstrip("\r\n")
                if line.startswith("runNum"):
                    if header is None:
                        header = line
                    continue
                if line:
                    rows.append(line)
        _cleanup(xml_path, tab_path)
        if start + batch_size < len(accessions):
            time.sleep(delay)
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        if header is not None:
            writer.write(header + "\n")
        for row in rows:
            writer.write(row + "\n")
    log(f"[SRARun] {len(rows)} run row(s) for {len(accessions)} accession(s)")
    log(f"[SRARun] Wrote {out_path}")
    if failed:
        log(f"[SRARun] {len(failed)} accession(s) could not be fetched: "
            + ", ".join(failed[:10]))
    return {"out_path": out_path, "rows": len(rows),
            "accessions": len(accessions), "failed": failed}


def _cleanup(*paths):
    for path in paths:
        try:
            os.unlink(path)
        except OSError:
            pass


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class SraRunInfoController(GxfPageController):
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
            mode="save", title="Save Run Info Table",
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
            self._append_log("[SRARun] Error: accession list not found.")
            return
        buffer = self.accession_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        try:
            accessions = read_accessions(path, text if not path else "")
        except ValueError as error:
            self._append_log(f"[SRARun] Error: {error}")
            return
        if not accessions:
            self._append_log(
                "[SRARun] Error: provide a file or paste accessions."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or (os.path.dirname(path) if path else ".") or "."
            output = os.path.join(directory, "SraRunInfo.tab")
        self._append_log(f"[SRARun] Fetching {len(accessions)} accession(s) ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[SRARun] Error: {error}")
                self._set_result(
                    f"# SRA Run to Info. Tab\n\nError:\n{error}\n"
                )
                return
            self._append_log("[SRARun] Done.")
            with open(stats["out_path"], "r", encoding="utf-8") as handle:
                preview = handle.read(100000)
            self._set_result(
                "# SRA Run to Info. Tab\n"
                f"Run rows: {stats['rows']}\n"
                f"Accessions: {stats['accessions']}\n"
                f"Failed: {len(stats['failed'])}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: sra_run_info(
                accessions, output,
                delay=self.delay_spin.get_value(),
                log=self._append_log,
            ),
            done,
        )

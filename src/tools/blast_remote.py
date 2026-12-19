# blast_remote.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Remote BLAST (via Web): submits FASTA records to the NCBI BLAST URL API,
# polls the search status and downloads the alignment result. Mirrors
# TBtools ConductWebBlast / RemoteBlastGUIPanel.

import os
import re
import threading
import time
import urllib.error
import urllib.parse
import urllib.request

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

BASE_URL = "https://www.ncbi.nlm.nih.gov/blast/Blast.cgi"
_USER_AGENT = "GNtools/0.1 (remote BLAST; +https://github.com/Kiri2002/GNtools)"

_BLAST_PROGRAMS = ("blastn", "blastp", "blastx", "tblastn", "tblastx")
_OUT_FORMATS = {
    "HTML": "HTML",
    "Text": "Text",
    "XML": "XML",
    "XML2": "XML2",
    "JSON2": "JSON2",
    "Tabular": "Tabular",
}


def parse_fasta_text(text):
    """Parses FASTA text into (id, sequence) records."""
    records = []
    current_id = None
    chunks = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id is not None:
                records.append((current_id, "".join(chunks)))
            current_id = line[1:].split()[0] if line[1:].strip() else "Query"
            chunks = []
        else:
            chunks.append(line)
    if current_id is not None:
        records.append((current_id, "".join(chunks)))
    return records


def _http_get(url, timeout=120):
    request = urllib.request.Request(url, headers={"User-Agent": _USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read().decode("utf-8", "replace")


def _send(record_id, sequence, program, database, evalue, hits,
          descriptions, alignments):
    sequence = re.sub(r"\s+", "", sequence)
    query = urllib.parse.quote(">" + record_id + "\n" + sequence, safe="")
    url = (
        f"{BASE_URL}?CMD=Put&QUERY={query}"
        f"&PROGRAM={urllib.parse.quote(program)}"
        f"&FILTER=L&DATABASE={urllib.parse.quote(database)}"
        f"&EXPECT={urllib.parse.quote(str(evalue))}"
        f"&HITLIST_SIZE={urllib.parse.quote(str(hits))}"
        f"&DESCRIPTIONS={urllib.parse.quote(str(descriptions))}"
        f"&ALIGNMENTS={urllib.parse.quote(str(alignments))}"
    )
    text = _http_get(url)
    match = re.search(r"RID\s*=\s*(\S+)", text)
    return match.group(1) if match else ""


def _check(rid):
    text = _http_get(f"{BASE_URL}?CMD=Get&RID={rid}&FORMAT_OBJECT=SearchInfo")
    match = re.search(r"Status=(\S+)", text)
    return match.group(1) if match else ""


RID_STATUS_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID={rid}"


def _rid_status_url(rid):
    """Browser URL for checking the status of a submitted BLAST job."""
    return RID_STATUS_URL.format(rid=urllib.parse.quote(str(rid)))


def _fetch(rid, out_fmt, hits, descriptions, alignments):
    url = (
        f"{BASE_URL}?CMD=Get&RID={rid}&FORMAT_OBJECT=Alignment"
        f"&FORMAT_TYPE={out_fmt}&HITLIST_SIZE={hits}"
        f"&DESCRIPTIONS={descriptions}&ALIGNMENTS={alignments}"
    )
    return _http_get(url)


def remote_blast(records, out_path, program="blastn", database="nt",
                 evalue="1e-5", hits="50", descriptions="10",
                 alignments="10", out_fmt="XML2", retries=5, log=None,
                 should_stop=None):
    """Port of RemoteBlastGUIPanel's per-record web BLAST loop.

    ``records`` is a list of ``(id, sequence)`` pairs (e.g. from
    :func:`parse_fasta_text`). Results are concatenated into ``out_path``;
    failures are written to ``<out_path>.log`` like TBtools.
    """
    if log is None:
        log = lambda message: None  # noqa: E731
    if should_stop is None:
        should_stop = lambda: False  # noqa: E731
    if not records:
        raise ValueError("No FASTA records were provided.")
    out_fmt = _OUT_FORMATS.get(out_fmt, out_fmt)
    if program not in _BLAST_PROGRAMS:
        raise ValueError(f"Unsupported BLAST program: {program}")
    retries = max(1, int(retries))
    log_path = out_path + ".log"
    succeeded = 0
    failed = 0
    cancelled = False
    with open(out_path, "w", encoding="utf-8") as writer, \
            open(log_path, "w", encoding="utf-8") as log_writer:
        for index, (record_id, sequence) in enumerate(records, 1):
            if should_stop():
                cancelled = True
                break
            log(
                f"[RemoteBlast] {index}/{len(records)} {record_id} "
                f"({len(sequence)} bp) -> {program}/{database}"
            )
            rid = ""
            for _attempt in range(retries):
                if should_stop():
                    cancelled = True
                    break
                try:
                    rid = _send(
                        record_id, sequence, program, database, evalue,
                        hits, descriptions, alignments,
                    )
                except (urllib.error.URLError, TimeoutError, OSError) as error:
                    log(f"[RemoteBlast] Submit error: {error}")
                    rid = ""
                if rid:
                    break
                time.sleep(2)
            if cancelled:
                break
            if not rid:
                message = f"Warning, Blast Failed for {record_id}"
                log_writer.write(message + "\n")
                log(f"[RemoteBlast] {message}")
                failed += 1
                continue
            log(f"[RemoteBlast] RID {rid}")
            log(f"[RemoteBlast] Check status: {_rid_status_url(rid)}")
            log("[RemoteBlast] Waiting for results...")
            wait_count = 0
            while True:
                if should_stop():
                    cancelled = True
                    break
                try:
                    status = _check(rid)
                except (urllib.error.URLError, TimeoutError, OSError) as error:
                    log(f"[RemoteBlast] Status error: {error}")
                    status = "UNKNOWN"
                if status == "READY":
                    break
                if status in ("FAILED", "UNKNOWN", "ERROR"):
                    log(f"[RemoteBlast] Search status {status} for {record_id}")
                    break
                wait_count += 1
                if wait_count % 10 == 0:
                    log(f"[RemoteBlast] Still {status or 'WAITING'} "
                        f"({wait_count}s)")
                time.sleep(1)
            if cancelled:
                break
            try:
                result = _fetch(
                    rid, out_fmt, hits, descriptions, alignments
                )
            except (urllib.error.URLError, TimeoutError, OSError) as error:
                log(f"[RemoteBlast] Download error: {error}")
                failed += 1
                continue
            if result.startswith("Warning"):
                log_writer.write(result + "\n")
                failed += 1
                continue
            writer.write(result + "\n")
            succeeded += 1
    if cancelled:
        log("[RemoteBlast] Stopped by user.")
    log(f"[RemoteBlast] Finished: {succeeded} result(s), {failed} failure(s).")
    return {
        "out_path": out_path,
        "log_path": log_path,
        "records": len(records),
        "succeeded": succeeded,
        "failed": failed,
        "program": program,
        "database": database,
        "out_fmt": out_fmt,
        "cancelled": cancelled,
    }


class RemoteBlastController(GxfPageController):
    def setup(self):
        self.input_view = self.builder.get_object("input_textview")
        self.load_btn = self.builder.get_object("load_fasta_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.program_combo = self.builder.get_object("program_combo")
        self.database_combo = self.builder.get_object("database_combo")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        self.hits_entry = self.builder.get_object("hits_entry")
        self.descriptions_entry = self.builder.get_object("descriptions_entry")
        self.alignments_entry = self.builder.get_object("alignments_entry")
        self.format_combo = self.builder.get_object("format_combo")
        self.retries_spin = self.builder.get_object("retries_spin")
        self.stop_btn = self.builder.get_object("stop_button")
        self._stop_event = None

        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save BLAST Result",
        )
        self.load_btn.connect("clicked", self._on_load_clicked)
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_drop)
        self.output_entry.add_controller(target)
        drop = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        drop.connect("drop", self._on_text_drop)
        self.input_view.add_controller(drop)
        if self.stop_btn is not None:
            self.stop_btn.set_sensitive(False)
            self.stop_btn.connect("clicked", self._on_stop_clicked)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, target, value, x, y):
        files = value.get_files()
        if not files or not files[0].get_path():
            return False
        self.output_entry.set_text(files[0].get_path())
        return True

    def _on_text_drop(self, target, value, x, y):
        files = value.get_files()
        if not files or not files[0].get_path():
            return False
        try:
            with open(files[0].get_path(), "r", encoding="utf-8",
                      errors="replace") as reader:
                text = reader.read()
        except OSError:
            return False
        buffer = self.input_view.get_buffer()
        buffer.set_text(text)
        return True

    def _on_load_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Load FASTA File")
        dialog.open(self.window, None, self._on_file_selected)

    def _on_file_selected(self, dialog, result):
        try:
            file = dialog.open_finish(result)
        except Exception:
            return
        path = file.get_path() if file else None
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as reader:
                text = reader.read()
        except OSError as error:
            self._append_log(f"[RemoteBlast] Error: {error}")
            return
        buffer = self.input_view.get_buffer()
        buffer.set_text(text)
        self._append_log(f"[RemoteBlast] Loaded {path}")

    def _on_stop_clicked(self, _button):
        if self._stop_event is None:
            return
        self._stop_event.set()
        if self.stop_btn is not None:
            self.stop_btn.set_sensitive(False)
        self._append_log(
            "[RemoteBlast] Stop requested; stopping after the current request."
        )

    def _on_run_clicked(self, btn):
        buffer = self.input_view.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        records = parse_fasta_text(text)
        if not records:
            self._append_log("[RemoteBlast] Error: paste or load FASTA first.")
            return
        out_path = self.output_entry.get_text().strip()
        if not out_path or os.path.isdir(out_path):
            out_path = os.path.join(
                os.path.expanduser("~"), "remote_blast_result.txt"
            )
        program = self.program_combo.get_active_id() or "blastn"
        database = self.database_combo.get_active_id() or "nt"
        out_fmt = self.format_combo.get_active_id() or "Tabular"
        self._append_log(
            f"[RemoteBlast] Starting: {len(records)} record(s), {program}/"
            f"{database}, format {out_fmt} -> {out_path}"
        )

        self._stop_event = threading.Event()
        if self.stop_btn is not None:
            self.stop_btn.set_sensitive(True)

        def done(stats, error):
            if self.stop_btn is not None:
                self.stop_btn.set_sensitive(False)
            self._stop_event = None
            if error is not None:
                self._append_log(f"[RemoteBlast] Error: {error}")
                self._set_result(f"# Remote BLAST (via Web)\n\nError:\n{error}\n")
                return
            if stats.get("cancelled"):
                self._append_log("[RemoteBlast] Run stopped by user.")
            self._append_log(
                f"[RemoteBlast] Finished: {stats['succeeded']} succeeded, "
                f"{stats['failed']} failed."
            )
            self._append_log(f"[RemoteBlast] Output: {stats['out_path']}")
            self._append_log(f"[RemoteBlast] Log: {stats['log_path']}")
            preview = ""
            try:
                with open(stats["out_path"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(100000)
            except OSError:
                pass
            self._set_result(
                "# Remote BLAST (via Web)\n"
                f"Records: {stats['records']}\n"
                f"Program: {stats['program']}\n"
                f"Database: {stats['database']}\n"
                f"Format: {stats['out_fmt']}\n"
                f"Succeeded: {stats['succeeded']}\n"
                f"Failed: {stats['failed']}\n"
                + ("Stopped: yes\n" if stats.get("cancelled") else "")
                + f"Output: {stats['out_path']}\n"
                f"Log: {stats['log_path']}\n"
                "\n" + preview
            )

        self.run_in_background(
            lambda: remote_blast(
                records, out_path, program=program, database=database,
                evalue=self.evalue_entry.get_text().strip() or "1e-5",
                hits=self.hits_entry.get_text().strip() or "50",
                descriptions=self.descriptions_entry.get_text().strip() or "10",
                alignments=self.alignments_entry.get_text().strip() or "10",
                out_fmt=out_fmt, retries=int(self.retries_spin.get_value()),
                log=self._append_log,
                should_stop=self._stop_event.is_set,
            ),
            done,
        )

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
from datetime import datetime
from pathlib import Path

from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.tools.blast_defaults import (  # noqa: E402
    DEFAULT_ALIGNMENTS_TEXT, DEFAULT_EVALUE, DEFAULT_HITS_TEXT,
    apply_blast_defaults, evalue_text,
)
from gntools.tools.fasta_stats import detect_seq_type  # noqa: E402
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


def _result_error(content, out_fmt):
    """Return a reason when the NCBI response is an error page, not results."""
    text = (content or "").strip()
    if not text:
        return "empty response from NCBI"
    lowered = text.lower()
    if "an error has occurred on the server" in lowered:
        for line in text.splitlines():
            if "an error has occurred on the server" in line.lower():
                clean = re.sub(r"<[^>]+>", " ", line)
                return re.sub(r"\s+", " ", clean).strip()[:300]
        return "NCBI reported an error"
    if out_fmt != "HTML" and (lowered.startswith("<!doctype")
                              or lowered.startswith("<html")):
        return "NCBI returned an HTML error page"
        first_line = text.splitlines()[0] if text.splitlines() else text
        return first_line[:300]
    if lowered.startswith(("error:", "warning:")):
        first_line = text.splitlines()[0] if text.splitlines() else text
        return first_line[:300]
    if out_fmt in ("XML", "XML2"):
        if "<BlastOutput" not in text and not text.startswith("<?xml"):
            return "response is not BLAST XML"
    if out_fmt == "JSON2":
        if not text.startswith(("{", "[")):
            return "response is not JSON"
    return ""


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
            bad_status = ""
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
                    bad_status = status
                    log(f"[RemoteBlast] Search status {status} for {record_id}")
                    break
                wait_count += 1
                if wait_count % 10 == 0:
                    log(f"[RemoteBlast] Still {status or 'WAITING'} "
                        f"({wait_count}s)")
                time.sleep(1)
            if cancelled:
                break
            if bad_status:
                message = (
                    f"Warning, Blast Failed for {record_id}: "
                    f"search status {bad_status}"
                )
                log_writer.write(message + "\n")
                log(f"[RemoteBlast] {message}")
                failed += 1
                continue
            try:
                result = _fetch(
                    rid, out_fmt, hits, descriptions, alignments
                )
            except (urllib.error.URLError, TimeoutError, OSError) as error:
                log(f"[RemoteBlast] Download error: {error}")
                failed += 1
                continue
            reason = _result_error(result, out_fmt)
            if reason:
                message = f"Warning, Blast Failed for {record_id}: {reason}"
                log_writer.write(message + "\n")
                log(f"[RemoteBlast] {message}")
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


class RemoteBlastTask:
    """One submitted Remote BLAST job shown in the task list."""

    def __init__(self, number, records, program, database, evalue, hits,
                 descriptions, alignments, out_fmt, retries, output):
        self.number = number
        self.records = records
        self.program = program
        self.database = database
        self.evalue = evalue
        self.hits = hits
        self.descriptions = descriptions
        self.alignments = alignments
        self.out_fmt = out_fmt
        self.retries = retries
        self.output = output
        self.status = "queued"
        self.log = []
        self.stats = None
        self.error = ""
        self.started_at = None
        self.finished_at = None

    @property
    def title(self):
        ids = [record_id for record_id, _sequence in self.records]
        if len(ids) == 1:
            return ids[0]
        return f"{ids[0]} +{len(ids) - 1} more"

    @property
    def short_output(self):
        return os.path.basename(self.output) or self.output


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
        self.mode_query_label = self.builder.get_object("mode_query_label")
        self.mode_program_label = self.builder.get_object(
            "mode_program_label"
        )
        self.mode_database_label = self.builder.get_object(
            "mode_database_label"
        )
        self.mode_warning_label = self.builder.get_object("mode_warning_label")
        self.task_list = self.builder.get_object("task_list")
        self.task_count_label = self.builder.get_object("task_count_label")
        self.remove_finished_btn = self.builder.get_object("remove_finished_btn")
        self.remove_queued_btn = self.builder.get_object("remove_queued_btn")
        self.notebook = self.builder.get_object("output_notebook")
        apply_blast_defaults(self.evalue_entry, self.hits_entry,
                             self.alignments_entry)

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
        self.run_btn.connect("clicked", self._on_run_clicked)
        self.task_list.connect("row-activated", self._on_task_activated)
        if self.remove_finished_btn is not None:
            self.remove_finished_btn.connect(
                "clicked", self._on_remove_finished_clicked
            )
        if self.remove_queued_btn is not None:
            self.remove_queued_btn.connect(
                "clicked", self._on_remove_queued_clicked
            )
        self._detect_timeout = None
        self._detected_type = "No sequence"
        self._auto_fixing = False
        self.input_view.get_buffer().connect("changed",
                                             self._on_input_changed)
        self.program_combo.connect("changed", self._on_choice_changed)
        self.database_combo.connect("changed", self._on_choice_changed)
        self._validate_mode()
        self.tasks = []
        self._next_number = 1
        self._active_task = None
        self._selected_task = None
        self._popover = None
        self._global_log = []
        self._log_mode = "global"
        self._rebuild_tasks()

    # ---------- logging ----------
    def _append_log(self, text):
        """Append one line to the global log (shown when no task is selected)."""
        line = str(text)
        self._global_log.append(line)
        if self._log_mode == "global":
            GLib.idle_add(self._insert_log_line, line)

    def _insert_log_line(self, line):
        buf = self.log_textview.get_buffer()
        buf.insert(buf.get_end_iter(), line + "\n")
        mark = buf.create_mark(None, buf.get_end_iter(), False)
        self.log_textview.scroll_mark_onscreen(mark)

    def _render_log(self, lines, header=""):
        text = ""
        if header:
            text += header.rstrip("\n") + "\n"
        if lines:
            text += "\n".join(str(line) for line in lines) + "\n"

        def update():
            buf = self.log_textview.get_buffer()
            buf.set_text(text)
            mark = buf.create_mark(None, buf.get_end_iter(), False)
            self.log_textview.scroll_mark_onscreen(mark)

        GLib.idle_add(update)

    def _log_error(self, text):
        self._global_log.append(str(text))
        self._selected_task = None
        self._log_mode = "global"
        self._render_log(self._global_log)
        if self.notebook is not None:
            self.notebook.set_current_page(1)

    def _task_log(self, task, text):
        line = str(text)
        task.log.append(line)
        if self._selected_task is task and self._log_mode == "task":
            GLib.idle_add(self._insert_log_line, line)

    # ---------- sequence detection / mode panel ----------
    def _on_input_changed(self, _buffer):
        if self._detect_timeout is not None:
            GLib.source_remove(self._detect_timeout)
        self._detect_timeout = GLib.timeout_add(300, self._detect_after_delay)

    def _detect_after_delay(self):
        self._detect_timeout = None
        self._refresh_detection(auto_fix=True)
        return False

    def _current_records(self):
        buffer = self.input_view.get_buffer()
        text = buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)
        return parse_fasta_text(text)

    @staticmethod
    def _records_type(records):
        types = []
        for _record_id, sequence in records:
            if not sequence:
                continue
            types.append(detect_seq_type(sequence))
        if not types:
            return "No sequence"
        unique = set(types)
        if unique <= {"DNA", "RNA"}:
            if len(unique) == 1:
                return types[0]
            return "Nucleic"
        if len(unique) == 1:
            return types[0]
        return "Mixed"

    @staticmethod
    def _nucleic_type(sequence_type):
        return sequence_type in ("DNA", "RNA", "Nucleic")

    def _mode_issue(self, sequence_type, program, database):
        if sequence_type == "No sequence":
            return "Paste or load a FASTA sequence."
        if sequence_type == "Mixed":
            return ("Mixed protein/nucleotide records detected; submit the "
                    "protein records and the nucleotide records as separate "
                    "tasks.")
        if sequence_type == "Unknown":
            return "The sequence type could not be detected."
        if sequence_type == "Protein":
            if program == "blastp" and database == "nr":
                return ""
            if program == "tblastn" and database == "nt":
                return ""
            return ("Protein query: use blastp with nr, or tblastn with nt.")
        if program == "blastn" and database == "nt":
            return ""
        if program == "blastx" and database == "nr":
            return ""
        if program == "tblastx" and database == "nt":
            return ""
        return ("Nucleotide query: use blastn/nt, blastx/nr, or tblastx/nt.")

    def _mode_program(self):
        return self.program_combo.get_active_id() or "blastn"

    def _mode_database(self):
        return self.database_combo.get_active_id() or "nt"

    def _apply_choices(self, program, database):
        self._auto_fixing = True
        try:
            self.program_combo.set_active_id(program)
            self.database_combo.set_active_id(database)
        finally:
            self._auto_fixing = False

    def _on_choice_changed(self, _combo):
        if self._auto_fixing:
            return
        self._validate_mode()

    def _refresh_detection(self, auto_fix=False):
        sequence_type = self._records_type(self._current_records())
        self._detected_type = sequence_type
        if auto_fix and sequence_type in ("Protein", "DNA", "RNA", "Nucleic"):
            issue = self._mode_issue(sequence_type, self._mode_program(),
                                     self._mode_database())
            if issue:
                if sequence_type == "Protein":
                    self._apply_choices("blastp", "nr")
                else:
                    self._apply_choices("blastn", "nt")
        self._validate_mode()

    def _validate_mode(self):
        sequence_type = self._detected_type
        program = self._mode_program()
        database = self._mode_database()
        if self.mode_query_label is not None:
            self.mode_query_label.set_text(
                "—" if sequence_type == "No sequence" else sequence_type
            )
            self.mode_program_label.set_text(program)
            database_text = {"nt": "Nucleotide (nt)",
                             "nr": "Protein (nr)"}.get(database, database)
            self.mode_database_label.set_text(database_text)
        issue = self._mode_issue(sequence_type, program, database)
        if self.mode_warning_label is not None:
            self.mode_warning_label.set_text(
                issue or "Sequence type and BLAST settings are compatible."
            )
            self.mode_warning_label.set_visible(bool(issue))
        self.run_btn.set_sensitive(not issue)
        self._mode_issue_text = issue
        return issue

    # ---------- task list helpers ----------
    def _rebuild_tasks(self):
        if self.task_list is None:
            return
        if self._popover is not None:
            self._popover.popdown()
            self._popover = None
        row = self.task_list.get_first_child()
        while row is not None:
            self.task_list.remove(row)
            row = self.task_list.get_first_child()
        for task in self.tasks:
            self.task_list.append(self._build_task_row(task))
        running = sum(1 for task in self.tasks if task.status == "running")
        queued = sum(1 for task in self.tasks if task.status == "queued")
        if self.tasks:
            text = (f"{len(self.tasks)} task(s) · {running} running · "
                    f"{queued} queued")
        else:
            text = "No submitted tasks"
        self.task_count_label.set_text(text)
        if self.remove_finished_btn is not None:
            self.remove_finished_btn.set_sensitive(any(
                task.status in ("finished", "failed") for task in self.tasks
            ))
        if self.remove_queued_btn is not None:
            self.remove_queued_btn.set_sensitive(queued > 0)
        self._update_busy()

    def _build_task_row(self, task):
        row = Gtk.ListBoxRow()
        row.task = task
        box = Gtk.Box(orientation=Gtk.Orientation.HORIZONTAL, spacing=8)
        box.set_margin_top(6)
        box.set_margin_bottom(6)
        box.set_margin_start(6)
        box.set_margin_end(6)
        text_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=2)
        text_box.set_hexpand(True)
        title = Gtk.Label(label=f"#{task.number}  {task.title}", xalign=0)
        title.set_ellipsize(3)  # Pango.EllipsizeMode.END
        title.set_width_chars(22)
        subtitle = Gtk.Label(
            label=(f"{task.program}/{task.database} · {task.out_fmt} · "
                   f"{task.short_output}"),
            xalign=0,
        )
        subtitle.set_ellipsize(3)
        subtitle.set_width_chars(22)
        subtitle.add_css_class("dim-label")
        text_box.append(title)
        text_box.append(subtitle)
        status_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=2)
        status_box.set_valign(Gtk.Align.CENTER)
        icon_name, status_text, css_class = self._status_visual(task)
        if icon_name is None:
            icon = Gtk.Spinner()
            icon.set_size_request(16, 16)
            icon.start()
        else:
            icon = Gtk.Image.new_from_icon_name(icon_name)
            icon.set_pixel_size(16)
        if css_class:
            icon.add_css_class(css_class)
        status_label = Gtk.Label(label=status_text)
        status_label.add_css_class("dim-label")
        if css_class:
            status_label.add_css_class(css_class)
        status_box.append(icon)
        status_box.append(status_label)
        box.append(text_box)
        box.append(status_box)
        row.set_child(box)
        tooltip = task.log[-1] if task.log else status_text
        row.set_tooltip_text(f"{status_text}: {tooltip}")
        gesture = Gtk.GestureClick.new()
        gesture.set_button(3)
        gesture.connect("pressed", self._on_task_right_click, task)
        row.add_controller(gesture)
        return row

    @staticmethod
    def _status_visual(task):
        if task.status == "running":
            return (None, "Running", None)
        if task.status == "queued":
            return ("content-loading-symbolic", "Queued", None)
        if task.status == "finished":
            return ("object-select-symbolic", "Finished", "success")
        return ("dialog-error-symbolic", "Failed", "error")

    def _update_busy(self):
        running = any(task.status == "running" for task in self.tasks)
        if running:
            if self._pulse_id is None:
                self._start_pulse()
        else:
            self._stop_pulse()

    # ---------- submitting ----------
    def _unique_default_output(self):
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        base = os.path.join(os.path.expanduser("~"),
                            f"remote_blast_result_{stamp}")
        path = base + ".txt"
        counter = 2
        used = {task.output for task in self.tasks}
        while path in used or os.path.exists(path):
            path = f"{base}_{counter}.txt"
            counter += 1
        return path

    def _used_output_owner(self, path):
        for task in self.tasks:
            if task.output == path:
                return task
        return None

    def _on_run_clicked(self, btn):
        if self._detect_timeout is not None:
            GLib.source_remove(self._detect_timeout)
            self._detect_timeout = None
        self._refresh_detection()
        issue = self._mode_issue(self._detected_type, self._mode_program(),
                                 self._mode_database())
        if issue:
            self._log_error(f"[RemoteBlast] {issue}")
            return
        buffer = self.input_view.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        records = parse_fasta_text(text)
        if not records:
            self._log_error("[RemoteBlast] Error: paste or load FASTA first.")
            return
        raw_output = self.output_entry.get_text().strip()
        if not raw_output or os.path.isdir(raw_output):
            out_path = self._unique_default_output()
        else:
            out_path = os.path.abspath(os.path.expanduser(raw_output))
        owner = self._used_output_owner(out_path)
        if owner is not None:
            self._log_error(
                f"[RemoteBlast] Output file is already used by task "
                f"#{owner.number}: {out_path} — choose another file name."
            )
            return
        parent = os.path.dirname(out_path) or "."
        if not os.path.isdir(parent):
            self._log_error(
                f"[RemoteBlast] Output directory does not exist: {parent}"
            )
            return
        existed = os.path.exists(out_path)
        try:
            with open(out_path, "a", encoding="utf-8"):
                pass
        except OSError as error:
            self._log_error(f"[RemoteBlast] Cannot create output file: {error}")
            return
        if existed:
            self._append_log(
                f"[RemoteBlast] Note: {out_path} already exists and will be "
                "overwritten when the task runs."
            )
        task = RemoteBlastTask(
            self._next_number,
            records,
            self.program_combo.get_active_id() or "blastn",
            self.database_combo.get_active_id() or "nt",
            evalue_text(self.evalue_entry),
            self.hits_entry.get_text().strip() or "50",
            self.descriptions_entry.get_text().strip() or "10",
            self.alignments_entry.get_text().strip() or "10",
            self.format_combo.get_active_id() or "Tabular",
            int(self.retries_spin.get_value()),
            out_path,
        )
        self._next_number += 1
        self.tasks.append(task)
        message = (
            f"[RemoteBlast] Task #{task.number} queued: {len(records)} "
            f"record(s), {task.program}/{task.database}, {task.out_fmt} -> "
            f"{out_path}"
        )
        self._global_log.append(message)
        task.log.append(message)
        self._select_task(task)
        self._rebuild_tasks()
        self._pump_queue()

    def _pump_queue(self):
        if self._active_task is not None:
            return
        queued = [task for task in self.tasks if task.status == "queued"]
        if not queued:
            self._update_busy()
            return
        task = queued[0]
        task.status = "running"
        task.started_at = datetime.now()
        self._active_task = task
        self._rebuild_tasks()
        if self._selected_task is task:
            self._render_task_log(task)
        threading.Thread(target=self._run_task, args=(task,),
                         daemon=True).start()

    def _run_task(self, task):
        try:
            stats = remote_blast(
                task.records, task.output,
                program=task.program, database=task.database,
                evalue=task.evalue, hits=task.hits,
                descriptions=task.descriptions, alignments=task.alignments,
                out_fmt=task.out_fmt, retries=task.retries,
                log=lambda message: self._task_log(task, message),
            )
            task.stats = stats
            if stats["succeeded"] == 0 and stats["failed"] > 0:
                task.status = "failed"
                task.error = "All submitted records failed."
            else:
                task.status = "finished"
        except Exception as error:  # noqa: BLE001 - surfaced in the task list
            task.status = "failed"
            task.error = str(error)
            self._task_log(task, f"[RemoteBlast] Error: {error}")
        task.finished_at = datetime.now()
        GLib.idle_add(self._task_finished, task)

    def _task_finished(self, task):
        if self._active_task is task:
            self._active_task = None
        if self._selected_task is task:
            if task.status in ("finished", "failed"):
                self._show_task_result(task)
            else:
                self._render_task_log(task)
        self._rebuild_tasks()
        self._pump_queue()

    # ---------- task selection ----------
    def _select_task(self, task):
        self._selected_task = task
        if task.status in ("finished", "failed"):
            self._show_task_result(task)
        else:
            self._log_mode = "task"
            self._render_task_log(task)
            if self.notebook is not None:
                self.notebook.set_current_page(1)

    def _render_task_log(self, task):
        header = (f"# Task {task.number}: {task.title} — {task.status}\n"
                  f"Output: {Path(task.output).as_uri()}\n")
        self._render_log(task.log, header)

    def _show_task_result(self, task):
        self._selected_task = task
        uri = Path(task.output).as_uri()
        lines = [
            f"# Task {task.number}: {task.title}",
            f"Status: {task.status}",
            f"Output file: {uri}",
            f"Local path: {task.output}",
        ]
        if task.stats:
            lines.append(f"Records: {task.stats['records']}")
            lines.append(f"Succeeded: {task.stats['succeeded']}")
            lines.append(f"Failed: {task.stats['failed']}")
        if task.error:
            lines.append(f"Error: {task.error}")
        lines.append("")
        if task.status == "finished":
            try:
                with open(task.output, "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(100000)
            except OSError as error:
                preview = f"(could not read output: {error})"
            lines.append(preview)
        else:
            lines.append("Task log:")
            lines.extend(task.log[-80:])
        self._set_result("\n".join(lines) + "\n")
        if self.notebook is not None:
            self.notebook.set_current_page(0)

    def _on_task_activated(self, _listbox, row):
        task = getattr(row, "task", None)
        if task is not None:
            self._select_task(task)

    # ---------- context menu / removal ----------
    def _on_task_right_click(self, gesture, _n_press, _x, _y, task):
        row = gesture.get_widget()
        if row is None:
            return
        if self._popover is not None:
            self._popover.popdown()
        popover = Gtk.Popover()
        popover.set_parent(row)
        popover.set_has_arrow(True)
        popover.connect("closed", lambda p: p.unparent())
        content = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4)
        content.set_margin_top(6)
        content.set_margin_bottom(6)
        content.set_margin_start(6)
        content.set_margin_end(6)
        if task.status == "queued":
            button = Gtk.Button(label="Cancel queued task")
            button.add_css_class("destructive-action")
            button.connect("clicked", lambda _b: self._cancel_queued_task(
                task, popover
            ))
            content.append(button)
        elif task.status in ("finished", "failed"):
            button = Gtk.Button(label="Remove task")
            button.connect("clicked", lambda _b: self._remove_task(
                task, popover
            ))
            content.append(button)
        else:
            label = Gtk.Label(label="Running — wait until it finishes")
            label.add_css_class("dim-label")
            content.append(label)
        log_button = Gtk.Button(label="Show log")
        log_button.connect("clicked", lambda _b: self._show_task_log(task,
                                                                   popover))
        content.append(log_button)
        if task.status in ("finished", "failed"):
            result_button = Gtk.Button(label="Show result")
            result_button.connect(
                "clicked",
                lambda _b: (popover.popdown(), self._show_task_result(task)),
            )
            content.append(result_button)
        popover.set_child(content)
        self._popover = popover
        popover.popup()

    def _show_task_log(self, task, popover=None):
        if popover is not None:
            popover.popdown()
        self._selected_task = task
        self._log_mode = "task"
        self._render_task_log(task)
        if self.notebook is not None:
            self.notebook.set_current_page(1)

    def _cancel_queued_task(self, task, popover=None):
        if popover is not None:
            popover.popdown()
        if task.status != "queued":
            return
        if task in self.tasks:
            self.tasks.remove(task)
        try:
            if os.path.exists(task.output) and os.path.getsize(task.output) == 0:
                os.unlink(task.output)
        except OSError:
            pass
        if self._selected_task is task:
            self._selected_task = None
            self._log_mode = "global"
            self._render_log(self._global_log)
        self._rebuild_tasks()

    def _remove_task(self, task, popover=None):
        if popover is not None:
            popover.popdown()
        if task.status not in ("finished", "failed"):
            return
        if task in self.tasks:
            self.tasks.remove(task)
        if self._selected_task is task:
            self._selected_task = None
            self._log_mode = "global"
            self._render_log(self._global_log)
        self._rebuild_tasks()

    def _on_remove_finished_clicked(self, _button):
        self.tasks = [
            task for task in self.tasks
            if task.status not in ("finished", "failed")
        ]
        if self._selected_task not in self.tasks:
            self._selected_task = None
            self._log_mode = "global"
            self._render_log(self._global_log)
        self._rebuild_tasks()

    def _on_remove_queued_clicked(self, _button):
        self.tasks = [task for task in self.tasks if task.status != "queued"]
        if self._selected_task not in self.tasks:
            self._selected_task = None
            self._log_mode = "global"
            self._render_log(self._global_log)
        self._rebuild_tasks()

    # ---------- input helpers ----------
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

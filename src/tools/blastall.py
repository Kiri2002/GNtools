# blastall.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# BLASTall (Remote Version): client for XiaLab's remote BLAST service
# (https://119.23.52.73:5000/api), the backend used by TBtools' BLASTall leaf.

import json
import os
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request

DEFAULT_BASE_URL = "https://119.23.52.73:5000/api"
DEFAULT_API_KEY = "XIALAB912913914916XIALAB912913914916eT5V"
DATABASE_TYPES = ("Protein", "CDS", "Genome", "Transcript")
BLAST_TYPES = ("auto", "blastn", "blastp", "tblastn", "blastx")
RESULT_FORMATS = ("tabular", "xml")
SPECIES_RE = re.compile(r"^[A-Za-z0-9_\-\s.]+$")


class BlastAllError(Exception):
    pass


def clean_sequence(text):
    lines = [line.strip() for line in str(text).splitlines()]
    if lines and lines[0].startswith(">"):
        lines = lines[1:]
    sequence = re.sub(r"\s+", "", "".join(lines)).upper()
    if not sequence:
        raise BlastAllError("Sequence contains no valid characters.")
    if len(sequence) < 5:
        raise BlastAllError("Sequence is too short (minimum 5 characters).")
    if len(sequence) > 100000:
        raise BlastAllError("Sequence is too long (maximum 100,000 characters).")
    return sequence


def validate_request(species, database_type, sequence, evalue, max_targets,
                     blast_type):
    species = (species or "").strip()
    if len(species) < 2 or len(species) > 100 or not SPECIES_RE.match(species):
        raise BlastAllError(
            "Invalid species name (letters, digits, spaces, '_', '-', '.')."
        )
    if database_type not in DATABASE_TYPES:
        raise BlastAllError(f"Invalid database type: {database_type}")
    if blast_type not in BLAST_TYPES:
        raise BlastAllError(f"Invalid BLAST type: {blast_type}")
    sequence = clean_sequence(sequence)
    try:
        evalue_value = float(evalue)
    except (TypeError, ValueError):
        raise BlastAllError("Invalid E-value.") from None
    if evalue_value <= 0 or evalue_value > 1000:
        raise BlastAllError("E-value must be between 0 and 1000.")
    try:
        max_targets = int(max_targets)
    except (TypeError, ValueError):
        raise BlastAllError("Max target sequences must be an integer.") from None
    if max_targets < 1:
        raise BlastAllError("Max target sequences must be positive.")
    return {
        "species": species,
        "database_type": database_type,
        "sequence": sequence,
        "evalue": str(evalue).strip(),
        "max_target_seqs": max_targets,
        "blast_type": blast_type,
    }


class XiaLabBlastClient:
    def __init__(self, base_url="", api_key="", timeout=60,
                 verify_tls=False, retries=2):
        self.base_url = (base_url or DEFAULT_BASE_URL).rstrip("/")
        self.api_key = (api_key or DEFAULT_API_KEY).strip()
        self.timeout = int(timeout)
        self.verify_tls = bool(verify_tls)
        self.retries = max(0, int(retries))

    def _context(self):
        if self.verify_tls:
            return ssl.create_default_context()
        return ssl._create_unverified_context()

    def _request(self, method, path, body=None, params=None):
        url = self.base_url + path
        if params:
            url += "?" + urllib.parse.urlencode(params)
        data = None
        headers = {
            "Accept": "application/json",
            "User-Agent": "GNtools-BLASTall/1.0",
            "X-API-Key": self.api_key,
        }
        if body is not None:
            if isinstance(body, dict):
                data = json.dumps(body).encode("utf-8")
                headers["Content-Type"] = "application/json"
            else:
                data = str(body).encode("utf-8")
                headers["Content-Type"] = "application/json"
        last_error = None
        for attempt in range(self.retries + 1):
            if attempt:
                time.sleep(min(2 ** attempt, 8))
            request = urllib.request.Request(url, data=data, method=method,
                                             headers=headers)
            try:
                with urllib.request.urlopen(
                    request, timeout=self.timeout, context=self._context()
                ) as response:
                    return response.read().decode("utf-8", "replace")
            except urllib.error.HTTPError as error:
                detail = error.read().decode("utf-8", "replace")[:500]
                last_error = BlastAllError(
                    f"HTTP {error.code} for {path}: {detail.strip()}"
                )
                if error.code < 500:
                    break
            except urllib.error.URLError as error:
                last_error = BlastAllError(
                    f"Network error for {path}: {error.reason}"
                )
            except ssl.SSLError as error:
                last_error = BlastAllError(f"TLS error for {path}: {error}")
                break
        raise last_error or BlastAllError(f"Request failed: {path}")

    def available_species(self):
        payload = json.loads(self._request("GET", "/species/available"))
        if not payload.get("success", False):
            raise BlastAllError(payload.get("message") or "Species API failed.")
        data = payload.get("data") or {}
        species = []
        for key in ("Protein", "CDS", "Genome", "Transcript"):
            for name in data.get(key, []) or []:
                if name not in species:
                    species.append(name)
        return species

    def submit(self, request):
        payload = json.loads(self._request("POST", "/blast/submit", body=request))
        if not payload.get("success", False):
            raise BlastAllError(payload.get("message") or "BLAST submit failed.")
        job_id = payload.get("job_id")
        if not job_id:
            raise BlastAllError("BLAST submitted but no job_id was returned.")
        return job_id, payload.get("summary") or {}

    def status(self, job_id):
        payload = json.loads(
            self._request("GET", "/blast/status/" + urllib.parse.quote(job_id))
        )
        return payload

    def results(self, job_id, fmt="tabular"):
        payload = json.loads(
            self._request(
                "GET", "/blast/results/" + urllib.parse.quote(job_id),
                params={"format": fmt},
            )
        )
        if not payload.get("success", True):
            raise BlastAllError(payload.get("message") or "BLAST results failed.")
        content = payload.get("content")
        if content:
            return content
        rows = payload.get("results") or []
        if rows:
            header = list(rows[0].keys())
            lines = ["\t".join(header)]
            for row in rows:
                lines.append("\t".join(str(row.get(key, "")) for key in header))
            return "\n".join(lines) + "\n"
        raise BlastAllError("BLAST returned no result content.")


def run_blastall(base_url, api_key, species, database_type, sequence, evalue,
                 max_targets, blast_type, fmt="tabular", verify_tls=False,
                 poll_interval=3, timeout=600, log=None, should_stop=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    request = validate_request(species, database_type, sequence, evalue,
                               max_targets, blast_type)
    client = XiaLabBlastClient(base_url=base_url, api_key=api_key,
                               verify_tls=verify_tls)
    log(f"[BLASTall] Submitting to {client.base_url}")
    job_id, summary = client.submit(request)
    log(f"[BLASTall] Job {job_id} submitted")
    if summary:
        details = ", ".join(
            f"{key}={value}" for key, value in summary.items()
            if not isinstance(value, (dict, list))
        )
        if details:
            log(f"[BLASTall] {details}")
    deadline = time.time() + max(10, int(timeout))
    state = "pending"
    while time.time() < deadline:
        if should_stop is not None and should_stop():
            raise BlastAllError("Stopped while waiting for BLASTall.")
        payload = client.status(job_id)
        state = str(payload.get("status", "")).lower()
        if state in ("completed", "success", "finished"):
            break
        if state in ("failed", "error", "cancelled"):
            raise BlastAllError(
                payload.get("message") or f"BLAST job {state}."
            )
        log(f"[BLASTall] Status: {state or 'unknown'} ...")
        time.sleep(max(1, int(poll_interval)))
    else:
        raise BlastAllError(f"Timed out waiting for BLAST job {job_id}.")
    log(f"[BLASTall] Fetching {fmt} results")
    content = client.results(job_id, fmt)
    log(f"[BLASTall] {len(content)} characters")
    return {"job_id": job_id, "content": content, "format": fmt,
            "status": state}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class BlastAllController(GxfPageController):
    def setup(self):
        self.base_entry = self.builder.get_object("base_entry")
        self.key_entry = self.builder.get_object("key_entry")
        self.verify_check = self.builder.get_object("verify_check")
        self.species_entry = self.builder.get_object("species_entry")
        self.species_btn = self.builder.get_object("species_btn")
        self.db_combo = self.builder.get_object("db_combo")
        self.type_combo = self.builder.get_object("type_combo")
        self.seq_textview = self.builder.get_object("seq_textview")
        self.seq_btn = self.builder.get_object("seq_btn")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        self.targets_spin = self.builder.get_object("targets_spin")
        self.format_combo = self.builder.get_object("format_combo")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        self.species_btn.connect("clicked", self._on_species_clicked)
        self.seq_btn.connect("clicked", self._on_load_sequence)
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save BLASTall Result")
        for entry in (self.output_entry,):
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

    def _selected(self, combo, values, default=0):
        index = combo.get_selected()
        return values[index if 0 <= index < len(values) else default]

    def _on_species_clicked(self, _button):
        base = self.base_entry.get_text().strip()
        key = self.key_entry.get_text().strip()
        verify = self.verify_check.get_active()
        self._append_log("[BLASTall] Fetching species list ...")

        def done(species, error):
            if error is not None:
                self._append_log(f"[BLASTall] Error: {error}")
                return
            self._append_log(f"[BLASTall] {len(species)} species available")
            self._set_result(
                "# BLASTall available species\n\n" + "\n".join(species) + "\n"
            )

        def worker():
            client = XiaLabBlastClient(base, key, verify_tls=verify)
            return client.available_species()

        self.run_in_background(worker, done)

    def _on_load_sequence(self, _button):
        dialog = Gtk.FileDialog.new()
        dialog.set_title("Load Sequence")
        dialog.open(self.window, None, self._on_sequence_loaded)

    def _on_sequence_loaded(self, dialog, result):
        try:
            file = dialog.open_finish(result)
        except GLib.Error:
            return
        if file is None:
            return
        try:
            with open(file.get_path(), "r", encoding="utf-8",
                      errors="replace") as reader:
                text = reader.read()
        except OSError as error:
            self._append_log(f"[BLASTall] Error: {error}")
            return
        buffer = self.seq_textview.get_buffer()
        buffer.set_text(text)

    def _on_run_clicked(self, _button):
        buffer = self.seq_textview.get_buffer()
        sequence = buffer.get_text(buffer.get_start_iter(),
                                   buffer.get_end_iter(), True)
        base = self.base_entry.get_text().strip()
        key = self.key_entry.get_text().strip()
        verify = self.verify_check.get_active()
        species = self.species_entry.get_text().strip()
        database = self._selected(self.db_combo, DATABASE_TYPES)
        blast_type = self._selected(self.type_combo, BLAST_TYPES)
        fmt = self._selected(self.format_combo, RESULT_FORMATS)
        evalue = self.evalue_entry.get_text().strip() or "1e-3"
        targets = int(self.targets_spin.get_value())
        output = self.output_entry.get_text().strip()
        self._append_log("[BLASTall] Submitting job ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BLASTall] Error: {error}")
                self._set_result(f"# BLASTall (Remote Version)\n\nError:\n{error}\n")
                return
            self._append_log("[BLASTall] Done.")
            if output:
                try:
                    with open(output, "w", encoding="utf-8",
                              newline="\n") as writer:
                        writer.write(stats["content"])
                    self._append_log(f"[BLASTall] Wrote {output}")
                except OSError as write_error:
                    self._append_log(f"[BLASTall] Error writing output: "
                                     f"{write_error}")
            preview = stats["content"]
            if len(preview) > 200000:
                preview = preview[:200000] + "\n... (preview truncated)"
            self._set_result(
                "# BLASTall (Remote Version)\n"
                f"Job: {stats['job_id']}\n"
                f"Format: {stats['format']}\n"
                f"Status: {stats['status']}\n\n"
                + preview
            )

        self.run_in_background(
            lambda: run_blastall(
                base, key, species, database, sequence, evalue, targets,
                blast_type, fmt=fmt, verify_tls=verify,
                log=self._append_log,
            ),
            done,
        )

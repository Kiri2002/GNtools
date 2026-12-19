# fetch_timetree.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Fetch a TimeTree: submit a species list to timetree.org, download the pruned
# Newick tree and optionally draw it.

import http.cookiejar
import mimetypes
import os
import re
import tempfile
import urllib.error
import urllib.parse
import urllib.request
import uuid

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

BASE_URL = "https://timetree.org"
UPLOAD_URL = BASE_URL + "/ajax/prune/load_names/"
DOWNLOAD_URL = BASE_URL + "/ajax/newick/prunetree/download"
USER_AGENT = (
    "Mozilla/5.0 (Windows NT 10.0; Win64; x64; rv:109.0) "
    "Gecko/20100101 Firefox/115.0"
)
TIMEOUT = 120
HYBRID_NAME = re.compile(r"^([A-Za-z]+)\s+(?:[\u00d7xX*])\s+([A-Za-z][A-Za-z\-.!]*)$")
BINOMIAL = re.compile(r"^([A-Za-z]+)\s+([A-Za-z][A-Za-z\-.!]*)$")
ERROR_H4 = re.compile(r"<h4[^>]*>(.*?)</h4>", re.IGNORECASE | re.DOTALL)


def normalize_name(line):
    text = str(line).strip()
    hybrid = HYBRID_NAME.match(text)
    if hybrid:
        return f"{hybrid.group(1)} x {hybrid.group(2)}"
    binomial = BINOMIAL.match(text)
    if binomial:
        return f"{binomial.group(1)} {binomial.group(2)}"
    raise ValueError(
        "Invalid scientific name (expected 'Genus species' or "
        f"'Genus x species'): {text}"
    )


def normalize_names(names):
    seen = set()
    ordered = []
    for raw in names:
        if raw is None or not str(raw).strip():
            continue
        canonical = normalize_name(raw)
        if canonical in seen:
            continue
        seen.add(canonical)
        ordered.append(canonical)
    if len(ordered) < 2:
        raise ValueError("At least two distinct species names are required.")
    return ordered


def _strip_tags(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html or "")).strip()


def _multipart_body(field_name, filename, content, boundary):
    lines = []
    lines.append(f"--{boundary}")
    lines.append(
        f'Content-Disposition: form-data; name="{field_name}"; '
        f'filename="{filename}"'
    )
    content_type = mimetypes.guess_type(filename)[0] or "text/plain"
    lines.append(f"Content-Type: {content_type}")
    lines.append("")
    lines.append(content)
    lines.append(f"--{boundary}--")
    lines.append("")
    return "\r\n".join(lines).encode("utf-8")


def _request(opener, url, data=None, headers=None, method=None):
    request = urllib.request.Request(url, data=data, method=method)
    request.add_header("User-Agent", USER_AGENT)
    for key, value in (headers or {}).items():
        request.add_header(key, value)
    try:
        with opener.open(request, timeout=TIMEOUT) as response:
            return response.status, response.read().decode("utf-8",
                                                          "replace")
    except urllib.error.HTTPError as error:
        body = error.read().decode("utf-8", "replace")
        return error.code, body


def fetch_timetree(names, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    normalized = normalize_names(names)
    cookies = http.cookiejar.CookieJar()
    opener = urllib.request.build_opener(
        urllib.request.HTTPCookieProcessor(cookies)
    )
    boundary = "----GNtools" + uuid.uuid4().hex
    payload = "\r\n".join(normalized) + "\r\n"
    body = _multipart_body("file", "species.txt", payload, boundary)
    log(f"[TimeTree] Uploading {len(normalized)} species name(s)")
    status, html = _request(
        opener, UPLOAD_URL, data=body, method="POST",
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    if status != 200:
        raise ValueError(f"TimeTree upload failed (HTTP {status})")
    if "search-error-msg" in html or "No Results for the Prune Tree Search" in html:
        match = ERROR_H4.search(html)
        reason = _strip_tags(match.group(1)) if match else "search failed"
        raise ValueError(f"TimeTree prune tree search failed: {reason}")
    warnings = []
    if "unresolved-names" in html or "Unresolved Names" in html:
        warnings.append(
            "TimeTree reported unresolved or substituted taxon names; check "
            "the website for details."
        )
    if "prunetree-msg-box" in html:
        for match in ERROR_H4.finditer(html):
            text = _strip_tags(match.group(1))
            if text and not text.startswith("ERROR:"):
                warnings.append(text)

    log("[TimeTree] Downloading Newick tree")
    data = urllib.parse.urlencode({"export": "newick"}).encode("utf-8")
    status, tree = _request(
        opener, DOWNLOAD_URL, data=data, method="POST",
        headers={"Content-Type": "application/x-www-form-urlencoded"},
    )
    if status != 200:
        raise ValueError(f"TimeTree download failed (HTTP {status})")
    newick = (tree or "").strip()
    if not (newick.startswith("(") and newick.rstrip().endswith(";")):
        raise ValueError(
            "TimeTree did not return a valid Newick tree. Response snippet: "
            f"{newick[:300] or '(empty response)'}"
        )
    log(f"[TimeTree] {len(normalized)} name(s), {len(newick)} characters")
    return {"names": normalized, "newick": newick, "warnings": warnings}


def fetch_and_save(names, out_nwk="", out_png="", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    result = fetch_timetree(names, log=log)
    if out_nwk:
        directory = os.path.dirname(os.path.abspath(out_nwk)) or "."
        os.makedirs(directory, exist_ok=True)
        with open(out_nwk, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result["newick"] + "\n")
        log(f"[TimeTree] Wrote {out_nwk}")
        result["out_nwk"] = out_nwk
    else:
        result["out_nwk"] = ""
    if out_png:
        from gntools.tools.simple_tree_view import simple_tree_view

        handle, temp_path = tempfile.mkstemp(prefix="gntools-timetree-",
                                             suffix=".nwk")
        try:
            with os.fdopen(handle, "w", encoding="utf-8") as writer:
                writer.write(result["newick"] + "\n")
            simple_tree_view(temp_path, out_png, use_branch_lengths=True)
        finally:
            os.unlink(temp_path)
        log(f"[TimeTree] Wrote {out_png}")
        result["out_png"] = out_png
    else:
        result["out_png"] = ""
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class FetchTimeTreeController(GxfPageController):
    def setup(self):
        self.names_textview = self.builder.get_object("names_textview")
        self.load_btn = self.builder.get_object("load_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.png_entry = self.builder.get_object("png_entry")
        self.png_btn = self.builder.get_object("png_btn")

        self.load_btn.connect("clicked", self._on_load_clicked)
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Newick Tree")
        bind_file_chooser(self.png_btn, self.png_entry, self.window,
                          mode="save", title="Save Tree Image")
        for entry in (self.output_entry, self.png_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_load_clicked(self, _button):
        dialog = Gtk.FileDialog.new()
        dialog.set_title("Load Species List")
        dialog.open(self.window, None, self._on_list_loaded)

    def _on_list_loaded(self, dialog, result):
        try:
            file = dialog.open_finish(result)
        except GLib.Error:
            return
        if file is None:
            return
        path = file.get_path()
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as reader:
                text = reader.read()
        except OSError as error:
            self._append_log(f"[TimeTree] Error: {error}")
            return
        buffer = self.names_textview.get_buffer()
        buffer.set_text(text)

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
        buffer = self.names_textview.get_buffer()
        text = buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)
        names = [line.strip() for line in text.splitlines()
                 if line.strip() and not line.lstrip().startswith("#")]
        if len(names) < 2:
            self._append_log("[TimeTree] Error: enter at least two species.")
            return
        output = self.output_entry.get_text().strip()
        if not output:
            directory = os.getcwd()
            output = os.path.join(directory, "TimeTree.nwk")
        if not output.lower().endswith((".nwk", ".newick")):
            output += ".nwk"
        png = self.png_entry.get_text().strip()
        if png and not png.lower().endswith(".png"):
            png += ".png"
        self._append_log("[TimeTree] Contacting timetree.org ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[TimeTree] Error: {error}")
                self._set_result(
                    f"# Fetch a TimeTree\n\nError:\n{error}\n"
                )
                return
            self._append_log("[TimeTree] Done.")
            lines = ["# Fetch a TimeTree",
                     f"Species: {len(stats['names'])}",
                     f"Newick: {stats['out_nwk'] or '(not saved)'}"]
            if stats["out_png"]:
                lines.append(f"Image: {stats['out_png']}")
            if stats["warnings"]:
                lines.append("")
                lines.append("Warnings:")
                lines.extend(f"- {warning}" for warning in stats["warnings"])
            lines.append("")
            lines.append(stats["newick"])
            self._set_result("\n".join(lines) + "\n")

        self.run_in_background(
            lambda: fetch_and_save(
                names, out_nwk=output, out_png=png, log=self._append_log,
            ),
            done,
        )

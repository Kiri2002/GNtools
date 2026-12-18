# file_md5sum.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# File MD5Sum: checksum a list of files the way TBtools' FileMD5Sum does.
#
# TBtools formats the digest as ``new BigInteger(1, digest).toString(16)``,
# which drops leading zero nibbles.  The classic ``md5sum`` tool pads to 32
# characters, so a checksum beginning with zero looks shorter here; this is
# reproduced on purpose for byte compatibility.

import hashlib
import os

_CHUNK = 8192


def md5_hex(path):
    """Returns the lowercase hex MD5 of a file, without leading zeros."""
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(_CHUNK)
            if not chunk:
                break
            digest.update(chunk)
    return format(int.from_bytes(digest.digest(), "big"), "x")


def parse_path_list(text):
    """Splits a path list on newlines and drops blank entries."""
    import re

    return [line for line in re.split(r"[\r\n]+", text or "") if line.strip()]


def md5sum_paths(paths, log=None):
    """Checksums every existing regular file; missing paths are skipped."""
    if log is None:
        log = lambda message: None  # noqa: E731
    rows = []
    for path in paths:
        path = path.strip()
        if not path:
            continue
        if not os.path.isfile(path):
            log(f"[MD5] Skip (not a file): {path}")
            continue
        rows.append((path, md5_hex(path)))
        log(f"[MD5] {path}")
    return rows


def format_md5_table(rows):
    return "".join(f"{path}\t{checksum}\n" for path, checksum in rows)


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402


class FileMd5SumController(GxfPageController):
    def setup(self):
        self.input_textview = self.builder.get_object("input_textview")
        self.input_btn = self.builder.get_object("input_btn")
        self.input_btn.connect("clicked", self._on_add_files)
        self._setup_dnd()
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _setup_dnd(self):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_drop)
        self.input_textview.add_controller(target)

    def _append_paths(self, paths):
        buffer = self.input_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        if text and not text.endswith("\n"):
            text += "\n"
        text += "".join(f"{path}\n" for path in paths)
        buffer.set_text(text)

    def _on_drop(self, _target, value, _x, _y):
        try:
            files = value.get_files()
        except Exception:
            return False
        paths = [item.get_path() for item in files if item.get_path()]
        if not paths:
            return False
        self._append_paths(paths)
        return True

    def _on_add_files(self, _button):
        dialog = Gtk.FileDialog()
        dialog.set_title("Add Files")

        def done(source, result):
            try:
                files = source.open_multiple_finish(result)
            except Exception:
                return
            if files is None:
                return
            paths = []
            for index in range(files.get_n_items()):
                path = files.get_item(index).get_path()
                if path:
                    paths.append(path)
            if paths:
                self._append_paths(paths)

        dialog.open_multiple(self.window, None, done)

    def _paths(self):
        buffer = self.input_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return parse_path_list(text)

    def _on_run_clicked(self, _button):
        paths = self._paths()
        if not paths:
            self._append_log("[MD5] Error: add at least one file.")
            return
        self._append_log(f"[MD5] Checksumming {len(paths)} file(s) ...")

        def done(rows, error):
            if error is not None:
                self._append_log(f"[MD5] Error: {error}")
                self._set_result(f"# File MD5Sum\n\nError:\n{error}\n")
                return
            table = format_md5_table(rows)
            self._append_log(f"[MD5] Done: {len(rows)} file(s).")
            self._set_result("# File MD5Sum\n" + table)

        self.run_in_background(
            lambda: md5sum_paths(paths, log=self._append_log), done
        )

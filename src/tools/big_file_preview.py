# big_file_preview.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Big File Previewer: head preview and paged preview of large text files and
# tables (plain or gzip), replacing TBtools' Swing-based viewers.

import gzip
import os
import re

MAX_TABLE_COLUMNS = 40


def _open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace",
                         newline=None)
    return open(path, "r", encoding="utf-8", errors="replace", newline=None)


def text_head(path, max_chars=2000000):
    """Returns the first max_chars of a file and whether it was truncated."""
    with _open_text(path) as handle:
        text = handle.read(max_chars + 1)
    truncated = len(text) > max_chars
    return text[:max_chars], truncated


def text_page(path, page, rows_per_page=50, max_chars=100000):
    """Returns (text, has_next) for a 0-based page of a text file."""
    page = max(0, page)
    skip = page * rows_per_page
    collected = []
    collected_chars = 0
    has_next = False
    with _open_text(path) as handle:
        for _ in range(skip):
            if not handle.readline():
                return "", False
        while True:
            line = handle.readline()
            if not line:
                break
            if len(collected) >= rows_per_page:
                has_next = True
                break
            if collected and collected_chars + len(line) > max_chars:
                has_next = True
                break
            collected.append(line)
            collected_chars += len(line)
    return "".join(collected), has_next


def table_page(path, page, separator="\\t", skip_prefix="#",
               rows_per_page=50):
    """Returns (text, has_next) for a 0-based page of an aligned table."""
    page = max(0, page)
    header = None
    rows = []
    has_next = False
    skipped = 0
    per_page = max(1, rows_per_page)
    with _open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if skip_prefix and line.startswith(skip_prefix):
                continue
            if header is None:
                header = line
                continue
            if skipped < page * per_page:
                skipped += 1
                continue
            if len(rows) < per_page:
                rows.append(line)
            else:
                has_next = True
                break
    if header is None:
        return "", False
    all_rows = [header] + rows
    split_rows = [re.split(separator, row) for row in all_rows]
    column_count = min(
        max(len(row) for row in split_rows), MAX_TABLE_COLUMNS
    )
    widths = [0] * column_count
    for row in split_rows:
        for index in range(min(len(row), column_count)):
            widths[index] = max(widths[index], len(row[index]))
    lines = []
    for row in split_rows:
        cells = [
            (row[index] if index < len(row) else "").ljust(widths[index])
            for index in range(column_count)
        ]
        lines.append("  ".join(cells).rstrip())
    return "".join(line + "\n" for line in lines), has_next


# ==================== GTK page controllers ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class _PreviewerBase(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select a File to Preview",
        )
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_drop)
        self.input_entry.add_controller(target)
        self.prev_button = self.builder.get_object("prev_button")
        self.next_button = self.builder.get_object("next_button")
        self._setup_options()

    def setup_paging(self, *, has_chars=False):
        self._page = 0
        self._has_next = False
        if self.prev_button is not None:
            self.prev_button.connect("clicked", self._on_prev)
            self.next_button.connect("clicked", self._on_next)

    def _setup_options(self):
        pass

    def _on_drop(self, _target, value, _x, _y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if path:
            self.input_entry.set_text(path)
            return True
        return False

    def _on_prev(self, _button):
        if self._page > 0:
            self._page -= 1
            self._load_page()

    def _on_next(self, _button):
        if self._has_next:
            self._page += 1
            self._load_page()

    def _load_page(self):
        raise NotImplementedError

    def _input_path(self):
        path = self.input_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log("Error: select an existing file.")
            return None
        return path


class BigTextViewerController(_PreviewerBase):
    def _setup_options(self):
        self.cap_spin = self.builder.get_object("cap_spin")
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, _button):
        path = self._input_path()
        if path is None:
            return
        cap = int(self.cap_spin.get_value())
        self._append_log(f"[BigTextView] Reading the first {cap} characters ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[BigTextView] Error: {error}")
                self._set_result(f"# Big Text View\n\nError:\n{error}\n")
                return
            text, truncated = result
            self._append_log(
                "[BigTextView] Done"
                + (" (preview truncated)." if truncated else ".")
            )
            note = (
                f"# Big Text View\n(truncated to {cap} characters)\n\n"
                if truncated else "# Big Text View\n\n"
            )
            self._set_result(note + text)

        self.run_in_background(lambda: text_head(path, cap), done)


class BigTextPreviewController(_PreviewerBase):
    def setup(self):
        super().setup()
        self.setup_paging()

    def _setup_options(self):
        self.rows_spin = self.builder.get_object("rows_spin")
        self.chars_spin = self.builder.get_object("chars_spin")
        self.run_btn.connect("clicked", self._on_run_clicked)
        self.prev_button.set_sensitive(False)
        self.next_button.set_sensitive(False)

    def _on_run_clicked(self, _button):
        self._page = 0
        self._load_page()

    def _load_page(self):
        path = self._input_path()
        if path is None:
            return
        rows = int(self.rows_spin.get_value())
        chars = int(self.chars_spin.get_value())
        page = self._page
        self._append_log(f"[BigTextPreview] Page {page + 1} ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[BigTextPreview] Error: {error}")
                self._set_result(
                    f"# Big Text Preview\n\nError:\n{error}\n"
                )
                return
            text, has_next = result
            self._has_next = has_next
            self.prev_button.set_sensitive(page > 0)
            self.next_button.set_sensitive(has_next)
            self._append_log(
                f"[BigTextPreview] Page {page + 1} shown"
                + (" (more available)." if has_next else " (end of file).")
            )
            self._set_result(
                f"# Big Text Preview — page {page + 1}\n\n" + text
            )

        self.run_in_background(
            lambda: text_page(path, page, rows_per_page=rows,
                              max_chars=chars),
            done,
        )


class BigTablePreviewController(_PreviewerBase):
    def setup(self):
        super().setup()
        self.setup_paging()

    def _setup_options(self):
        self.sep_entry = self.builder.get_object("sep_entry")
        self.skip_entry = self.builder.get_object("skip_entry")
        self.rows_spin = self.builder.get_object("rows_spin")
        self.run_btn.connect("clicked", self._on_run_clicked)
        self.prev_button.set_sensitive(False)
        self.next_button.set_sensitive(False)

    def _on_run_clicked(self, _button):
        self._page = 0
        self._load_page()

    def _load_page(self):
        path = self._input_path()
        if path is None:
            return
        page = self._page
        self._append_log(f"[BigTablePreview] Page {page + 1} ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[BigTablePreview] Error: {error}")
                self._set_result(
                    f"# Big Table Preview\n\nError:\n{error}\n"
                )
                return
            text, has_next = result
            self._has_next = has_next
            self.prev_button.set_sensitive(page > 0)
            self.next_button.set_sensitive(has_next)
            self._append_log(
                f"[BigTablePreview] Page {page + 1} shown"
                + (" (more available)." if has_next else " (end of file).")
            )
            self._set_result(
                f"# Big Table Preview — page {page + 1}\n\n" + text
            )

        self.run_in_background(
            lambda: table_page(
                path, page,
                separator=self.sep_entry.get_text() or "\\t",
                skip_prefix=self.skip_entry.get_text(),
                rows_per_page=int(self.rows_spin.get_value()),
            ),
            done,
        )

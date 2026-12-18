# gxf_page_base.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Small shared base for the newer GXF tool pages: Result/Log accessors, the
# Run-button busy state, the progress pulse and a background worker helper.

import threading

import gi

gi.require_version("Gtk", "4.0")
from gi.repository import GLib, Gtk  # noqa: E402


class GxfPageController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")
        self._pulse_id = None
        self._busy = False
        self.setup()

    def setup(self):
        """Subclasses bind extra widgets and signals here."""

    # ---------- Log / Result ----------
    def _append_log(self, text):
        def update():
            buf = self.log_textview.get_buffer()
            buf.insert(buf.get_end_iter(), str(text) + "\n")
            mark = buf.create_mark(None, buf.get_end_iter(), False)
            self.log_textview.scroll_mark_onscreen(mark)

        GLib.idle_add(update)

    def _set_result(self, text):
        def update():
            self.result_textview.get_buffer().set_text(str(text))

        GLib.idle_add(update)

    # ---------- Progress ----------
    def _start_pulse(self):
        if self.progress_bar is None:
            return
        self.progress_bar.set_fraction(0.0)

        def pulse():
            self.progress_bar.pulse()
            return True

        self._pulse_id = GLib.timeout_add(100, pulse)

    def _stop_pulse(self):
        if self._pulse_id is not None:
            GLib.source_remove(self._pulse_id)
            self._pulse_id = None
        if self.progress_bar is not None:
            self.progress_bar.set_fraction(0.0)

    # ---------- Background work ----------
    def run_in_background(self, work, on_done):
        """Run work() in a daemon thread; call on_done(result, error) on GTK."""
        if self._busy:
            return
        self._busy = True
        if self.run_btn is not None:
            self.run_btn.set_sensitive(False)
        self._start_pulse()

        def finish(result, error):
            self._stop_pulse()
            if self.run_btn is not None:
                self.run_btn.set_sensitive(True)
            self._busy = False
            on_done(result, error)

        def worker():
            try:
                result = work()
            except Exception as exc:  # noqa: BLE001 - reported in the UI
                GLib.idle_add(finish, None, str(exc))
                return
            GLib.idle_add(finish, result, None)

        threading.Thread(target=worker, daemon=True).start()
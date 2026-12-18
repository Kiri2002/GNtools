# random_item_select.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Random Item/Figure Select: pick a random line from a list with a short
# animated draw.

import random

import gi

gi.require_version("Gtk", "4.0")
from gi.repository import GLib, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402


class RandomItemSelectController(GxfPageController):
    def setup(self):
        self.items_textview = self.builder.get_object("items_textview")
        self.result_label = self.builder.get_object("result_label")
        self.select_btn = self.builder.get_object("select_btn")
        self.clear_btn = self.builder.get_object("clear_btn")
        self.remove_check = self.builder.get_object("remove_check")
        self.status_label = self.builder.get_object("status_label")

        self._spinning = False
        self._spin_steps = 0
        self._spin_source = None
        self._items = []
        self.select_btn.connect("clicked", self._on_select)
        self.clear_btn.connect("clicked", self._on_clear)

    def _read_items(self):
        buffer = self.items_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_clear(self, _button):
        self.items_textview.get_buffer().set_text("")
        self.result_label.set_text("")
        self.status_label.set_text("")
        self._items = []

    def _on_select(self, _button):
        if self._spinning:
            return
        self._items = self._read_items()
        if not self._items:
            self._append_log("[Random] Error: the item list is empty.")
            self.status_label.set_text("Add at least one item.")
            return
        self._append_log(f"[Random] Drawing from {len(self._items)} item(s)")
        self._spinning = True
        self._spin_steps = 18
        self.select_btn.set_sensitive(False)
        self._spin_source = GLib.timeout_add(60, self._spin_tick)

    def _spin_tick(self):
        if self._spin_steps <= 0:
            self._finish_spin()
            return False
        self.result_label.set_text(random.choice(self._items))
        self._spin_steps -= 1
        return True

    def _finish_spin(self):
        choice = random.choice(self._items)
        self.result_label.set_text(choice)
        self.status_label.set_text(
            f"Selected from {len(self._items)} item(s)."
        )
        self._append_log(f"[Random] Selected: {choice}")
        self._set_result(f"# Random Item Select\n\n{choice}\n")
        if self.remove_check.get_active():
            remaining = [item for item in self._items if item != choice]
            self.items_textview.get_buffer().set_text(
                "\n".join(remaining)
            )
            self._items = remaining
        self._spinning = False
        self.select_btn.set_sensitive(True)
        self._spin_source = None

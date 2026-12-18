# zip_utils.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Zip Utils: pack a directory into a zip archive and unpack a zip archive,
# a GTK/Python replacement for TBtools' ZipUtils (java.util.zip based).

import os
import zipfile


def pack_directory(directory, out_path=None, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isdir(directory):
        raise ValueError(f"Directory not found: {directory}")
    directory = os.path.abspath(directory)
    base = os.path.dirname(directory)
    if not out_path:
        out_path = directory + ".zip"
    if os.path.abspath(out_path) == directory:
        raise ValueError("The archive cannot overwrite the directory.")
    count = 0
    with zipfile.ZipFile(out_path, "w", zipfile.ZIP_DEFLATED) as archive:
        for root, _dirs, files in os.walk(directory):
            for name in sorted(files):
                full = os.path.join(root, name)
                relative = os.path.relpath(full, base)
                archive.write(full, relative.replace(os.sep, "/"))
                count += 1
    log(f"[Zip] Packed {count} file(s) into {out_path}")
    return {"out_path": out_path, "files": count}


def unpack_archive(zip_path, out_dir=None, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(zip_path):
        raise ValueError(f"Archive not found: {zip_path}")
    if not out_dir:
        out_dir = os.path.dirname(os.path.abspath(zip_path))
    os.makedirs(out_dir, exist_ok=True)
    target_root = os.path.abspath(out_dir)
    count = 0
    with zipfile.ZipFile(zip_path, "r") as archive:
        for member in archive.infolist():
            if member.is_dir():
                continue
            destination = os.path.abspath(
                os.path.join(target_root, member.filename)
            )
            if not (destination == target_root
                    or destination.startswith(target_root + os.sep)):
                raise ValueError(
                    f"Refusing unsafe archive member: {member.filename}"
                )
            os.makedirs(os.path.dirname(destination), exist_ok=True)
            with archive.open(member) as source, open(destination, "wb") as sink:
                sink.write(source.read())
            count += 1
    log(f"[Zip] Unpacked {count} file(s) into {out_dir}")
    return {"out_path": out_dir, "files": count}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class ZipUtilsController(GxfPageController):
    def setup(self):
        self.pack_dir_entry = self.builder.get_object("pack_dir_entry")
        self.pack_dir_btn = self.builder.get_object("pack_dir_btn")
        self.pack_out_entry = self.builder.get_object("pack_out_entry")
        self.pack_out_btn = self.builder.get_object("pack_out_btn")
        self.pack_btn = self.builder.get_object("pack_btn")
        self.unpack_entry = self.builder.get_object("unpack_entry")
        self.unpack_btn = self.builder.get_object("unpack_open_btn")
        self.unpack_out_entry = self.builder.get_object("unpack_out_entry")
        self.unpack_out_btn = self.builder.get_object("unpack_out_btn")
        self.unpack_run_btn = self.builder.get_object("unpack_run_btn")

        bind_file_chooser(
            self.pack_dir_btn, self.pack_dir_entry, self.window,
            mode="folder", title="Select Directory to Pack",
        )
        bind_file_chooser(
            self.pack_out_btn, self.pack_out_entry, self.window,
            mode="save", title="Save Zip Archive",
        )
        bind_file_chooser(
            self.unpack_btn, self.unpack_entry, self.window,
            mode="open", title="Select Zip Archive",
        )
        bind_file_chooser(
            self.unpack_out_btn, self.unpack_out_entry, self.window,
            mode="folder", title="Select Unpack Directory",
        )
        for entry in (self.pack_dir_entry, self.pack_out_entry,
                      self.unpack_entry, self.unpack_out_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.pack_btn.connect("clicked", self._on_pack)
        self.unpack_run_btn.connect("clicked", self._on_unpack)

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

    def _on_pack(self, _button):
        directory = self.pack_dir_entry.get_text().strip()
        if not directory or not os.path.isdir(directory):
            self._append_log("[Zip] Error: select an existing directory.")
            return
        out_path = self.pack_out_entry.get_text().strip() or None
        self._append_log(f"[Zip] Packing {directory} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Zip] Error: {error}")
                self._set_result(f"# Zip Utils\n\nPack error:\n{error}\n")
                return
            self._append_log("[Zip] Pack done.")
            self._set_result(
                "# Zip Utils\n\n"
                f"Packed: {stats['files']} file(s)\n"
                f"Archive: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: pack_directory(directory, out_path,
                                   log=self._append_log),
            done,
        )

    def _on_unpack(self, _button):
        zip_path = self.unpack_entry.get_text().strip()
        if not zip_path or not os.path.isfile(zip_path):
            self._append_log("[Zip] Error: select an existing zip archive.")
            return
        out_dir = self.unpack_out_entry.get_text().strip() or None
        self._append_log(f"[Zip] Unpacking {zip_path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Zip] Error: {error}")
                self._set_result(
                    f"# Zip Utils\n\nUnpack error:\n{error}\n"
                )
                return
            self._append_log("[Zip] Unpack done.")
            self._set_result(
                "# Zip Utils\n\n"
                f"Unpacked: {stats['files']} file(s)\n"
                f"Directory: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: unpack_archive(zip_path, out_dir,
                                   log=self._append_log),
            done,
        )

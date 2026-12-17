import gi

gi.require_version("Gtk", "4.0")
from gi.repository import Gtk, GLib, Gio
from gntools.config import config

def bind_file_chooser(button: Gtk.Button, entry: Gtk.Entry, window: Gtk.Window, mode="open", title="Select File"):
    def on_click(btn):
        if mode == "folder":
            dialog = Gtk.FileDialog(title=title)
            if config.settings.get("last_dir"):
                dialog.set_initial_folder(Gio.File.new_for_path(config.settings["last_dir"]))
            dialog.select_folder(window, None, lambda d, res: _on_folder(d, res, entry))
        elif mode == "open":
            dialog = Gtk.FileDialog(title=title)
            # 如果存在上次路径，则设置为默认路径
            if config.settings.get("last_dir"):
                dialog.set_initial_folder(Gio.File.new_for_path(config.settings["last_dir"]))
            dialog.open(window, None, lambda d, res: _on_open(d, res, entry))
        else:
            dialog = Gtk.FileDialog(title=title)
            if config.settings.get("last_dir"):
                dialog.set_initial_folder(Gio.File.new_for_path(config.settings["last_dir"]))
            dialog.save(window, None, lambda d, res: _on_save(d, res, entry))

    button.connect("clicked", on_click)

def _on_open(dialog, result, entry):
    try:
        file = dialog.open_finish(result)
        if file:
            path = file.get_path()
            entry.set_text(path)
            # 保存当前目录
            import os
            config.set_last_dir(os.path.dirname(path))
    except GLib.Error:
        pass

def _on_folder(dialog, result, entry):
    try:
        folder = dialog.select_folder_finish(result)
        if folder:
            path = folder.get_path()
            entry.set_text(path)
            import os
            config.set_last_dir(path)
    except GLib.Error:
        pass

def _on_save(dialog, result, entry):
    try:
        file = dialog.save_finish(result)
        if file:
            path = file.get_path()
            entry.set_text(path)
            # 保存当前目录
            import os
            config.set_last_dir(os.path.dirname(path))
    except GLib.Error:
        pass

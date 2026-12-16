import gi

gi.require_version("Gtk", "4.0")
from gi.repository import Gtk, Gio, GLib


def setup_fasta_extract_page(page, builder):
    # 获取控件
    input_btn = builder.get_object("input_fasta_btn")
    input_entry = builder.get_object("input_fasta_entry")
    output_btn = builder.get_object("output_fasta_btn")
    output_entry = builder.get_object("output_fasta_entry")
    id_list_btn = builder.get_object("id_list_file_btn")
    id_textview = builder.get_object("id_list_textview")

    # 获取窗口 (用于 Dialog 的 transient_for)
    window = page.get_root()

    # === 3. 注入默认 ID 文本 ===
    default_text = """# One ID per line (lines starting with # are ignored), e.g.
# Unigene_1
# Unigene_2
# Or a chromosomal range:  ID, start, end
# Chr_1, 100000, 102000
"""
    id_buffer = id_textview.get_buffer()
    id_buffer.set_text(default_text)

    # === 1 & 2. 绑定文件选择器 ===
    def on_input_clicked(btn):
        dialog = Gtk.FileDialog(title="Select Input Fasta File")
        dialog.open(window, None, lambda d, res: _on_file_selected(d, res, input_entry))

    def on_output_clicked(btn):
        dialog = Gtk.FileDialog(title="Save Output Fasta File")
        dialog.save(window, None, lambda d, res: _on_file_saved(d, res, output_entry))

    def on_id_list_clicked(btn):
        dialog = Gtk.FileDialog(title="Select ID List File")
        dialog.open(window, None, lambda d, res: _on_id_file_opened(d, res, id_buffer))

    input_btn.connect("clicked", on_input_clicked)
    output_btn.connect("clicked", on_output_clicked)
    id_list_btn.connect("clicked", on_id_list_clicked)


def _on_file_selected(dialog, result, entry):
    try:
        file = dialog.open_finish(result)
        if file:
            entry.set_text(file.get_path())
    except GLib.Error:
        pass


def _on_file_saved(dialog, result, entry):
    try:
        file = dialog.save_finish(result)
        if file:
            entry.set_text(file.get_path())
    except GLib.Error:
        pass


def _on_id_file_opened(dialog, result, buffer):
    try:
        file = dialog.open_finish(result)
        if file:
            path = file.get_path()
            with open(path, "r", encoding="utf-8", errors="replace") as f:
                lines = []
                for i, line in enumerate(f):
                    if i >= 10000:
                        lines.append("\n# ... (Truncated to first 10000 lines) ...\n")
                        break
                    lines.append(line)
            buffer.set_text("".join(lines))
    except GLib.Error:
        pass

import os
import re
import subprocess
import tempfile
import threading
import gi

gi.require_version("Gtk", "4.0")
from gi.repository import Gtk, GLib

from gntools.tools.widgets import bind_file_chooser


class FastaExtractRecommendedController:
    def __init__(self, builder, page_root):
        self.builder = builder
        self.page_root = page_root
        self.window = page_root.get_root()

        self.input_entry = builder.get_object("input_fasta_entry")
        self.output_entry = builder.get_object("output_fasta_entry")
        self.input_btn = builder.get_object("input_fasta_btn")
        self.output_btn = builder.get_object("output_fasta_btn")

        self.id_textview = builder.get_object("id_list_textview")
        self.id_list_btn = builder.get_object("id_list_file_btn")

        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")

        self.opt_show_dialog = builder.get_object("opt_show_dialog")
        self.mode_extract = builder.get_object("mode_extract")
        self.mode_filter = builder.get_object("mode_filter")
        self.match_mode = builder.get_object("match_mode")
        self.contain_mode = builder.get_object("contain_mode")
        self.opt_full_word = builder.get_object("opt_full_word")
        self.opt_case_insensitive = builder.get_object("opt_case_insensitive")

        self._init_defaults()
        self._connect_signals()

    def _init_defaults(self):
        default_text = """# One ID per line (lines starting with # are ignored), e.g.
# Unigene_1
# Unigene_2
# Or a chromosomal range:  ID, start, end
# Chr_1, 100000, 102000
"""
        self.id_textview.get_buffer().set_text(default_text)
        self.mode_extract.set_active(True)
        self.match_mode.set_active(True)
        self.opt_full_word.set_active(True)

    def _connect_signals(self):
        bind_file_chooser(
            self.input_btn,
            self.input_entry,
            self.window,
            mode="open",
            title="Select Input Fasta",
        )
        bind_file_chooser(
            self.output_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save Output Fasta",
        )
        self.id_list_btn.connect("clicked", self._on_id_list_clicked)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_id_list_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Select ID List File")
        dialog.open(self.window, None, self._on_id_file_opened)

    def _on_id_file_opened(self, dialog, result):
        try:
            file = dialog.open_finish(result)
            if file:
                path = file.get_path()
                with open(path, "r", encoding="utf-8", errors="replace") as f:
                    lines = []
                    for i, line in enumerate(f):
                        if i >= 10000:
                            lines.append(
                                "\n# ... (Truncated to first 10000 lines) ...\n"
                            )
                            break
                        lines.append(line)
                self.id_textview.get_buffer().set_text("".join(lines))
        except GLib.Error:
            pass

    def _append_log(self, text):
        buf = self.log_textview.get_buffer()
        buf.set_text(text)

    def _sanitize_ids(self, raw_text):
        clean_ids = []
        for line in raw_text.splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            if "," in line:
                clean_ids.append(line)
                continue

            line = re.sub(r"^[><]+", "", line).strip()
            parts = line.split()
            if parts:
                seq_id = parts[0]
                if seq_id.startswith("sp|") or seq_id.startswith("tr|"):
                    id_parts = seq_id.split("|")
                    if len(id_parts) >= 2:
                        seq_id = id_parts[1]
                clean_ids.append(seq_id)
        return clean_ids

    def _on_run_clicked(self, btn):
        input_fa = self.input_entry.get_text().strip()
        output_fa = self.output_entry.get_text().strip()

        buf = self.id_textview.get_buffer()
        raw_id_text = buf.get_text(
            buf.get_start_iter(), buf.get_end_iter(), True
        ).strip()

        if not input_fa or not output_fa or not raw_id_text:
            self._append_log("Error: Input Fasta, Output Fasta, or ID list is missing.")
            return

        clean_ids = self._sanitize_ids(raw_id_text)

        if not clean_ids:
            self._append_log("Error: No valid IDs found after parsing.")
            return

        btn.set_sensitive(False)
        self.progress_bar.pulse()

        with tempfile.NamedTemporaryFile(
            mode="w", delete=False, suffix=".txt", encoding="utf-8"
        ) as tmp:
            tmp.write("\n".join(clean_ids))
            tmp_id_file = tmp.name

        is_filter = self.mode_filter.get_active()
        is_contain = self.contain_mode.get_active()
        is_case_insensitive = self.opt_case_insensitive.get_active()

        cmd = ["seqkit", "grep", "-f", tmp_id_file, input_fa, "-o", output_fa]
        if is_filter:
            cmd.append("-v")
        if is_contain:
            cmd.append("-r")
        if is_case_insensitive:
            cmd.append("-i")

        def run_task():
            try:
                result = subprocess.run(cmd, capture_output=True, text=True, check=True)
                return True, result.stdout + result.stderr
            except subprocess.CalledProcessError as e:
                return False, e.stderr
            finally:
                if os.path.exists(tmp_id_file):
                    os.remove(tmp_id_file)

        def on_task_done(success, output):
            btn.set_sensitive(True)
            self.progress_bar.set_fraction(0.0)
            if success:
                self._append_log(f"Extraction completed successfully.\n{output}")
                if self.opt_show_dialog.get_active():
                    self._show_result_dialog(output_fa)
            else:
                self._append_log(f"Error during extraction:\n{output}")

        def thread_target():
            success, output = run_task()
            GLib.idle_add(on_task_done, success, output)

        threading.Thread(target=thread_target, daemon=True).start()

    def _show_result_dialog(self, output_path):
        dialog = Gtk.Window(title="Extraction Results")
        dialog.set_transient_for(self.window)
        dialog.set_modal(True)
        dialog.set_default_size(600, 400)
        scrolled = Gtk.ScrolledWindow()
        textview = Gtk.TextView()
        textview.set_editable(False)
        textview.set_monospace(True)
        try:
            with open(output_path, "r", encoding="utf-8") as f:
                content = f.read(50000)
                if len(content) >= 50000:
                    content += "\n\n... (Preview truncated)"
            textview.get_buffer().set_text(content)
        except Exception as e:
            textview.get_buffer().set_text(f"Failed to read output: {e}")
        scrolled.set_child(textview)
        dialog.set_child(scrolled)
        dialog.present()

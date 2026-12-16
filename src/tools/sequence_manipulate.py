import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser
from gntools.tools.fasta_stats import iter_fasta_records

_COMPLEMENT = {
    "A": "T", "C": "G", "G": "C", "T": "A", "U": "A", "N": "N",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D",
}
_COMPLEMENT.update({k.lower(): v.lower() for k, v in list(_COMPLEMENT.items())})


def complement_sequence(seq: str) -> str:
    return "".join(_COMPLEMENT.get(base, base) for base in seq)


def transform_record(
    record_id,
    seq,
    reverse=False,
    complement=False,
    rna=False,
    uppercase=False,
    lowercase=False,
    only_ids=False,
    only_seqs=False,
    one_line=True,
    bases_per_line=60,
):
    """Apply the selected manipulations to one sequence record.

    Returns the formatted record text (without a trailing newline).
    """
    result = seq
    if reverse:
        result = result[::-1]
    if complement:
        result = complement_sequence(result)
    if rna:
        result = result.replace("T", "U").replace("t", "u")
    if uppercase:
        result = result.upper()
    elif lowercase:
        result = result.lower()

    if only_ids:
        return f">{record_id}"
    if one_line:
        body = result
    else:
        width = max(1, int(bases_per_line))
        body = "\n".join(result[i:i + width] for i in range(0, len(result), width))
    if only_seqs:
        return body
    return f">{record_id}\n{body}"


class SequenceManipulateController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_notebook = builder.get_object("input_notebook")
        self.input_entry = builder.get_object("input_entry")
        self.input_browse_btn = builder.get_object("input_browse_btn")
        self.input_textview = builder.get_object("input_textview")

        self.output_entry = builder.get_object("output_entry")
        self.output_browse_btn = builder.get_object("output_browse_btn")

        self.reverse_check = builder.get_object("reverse_check")
        self.complement_check = builder.get_object("complement_check")
        self.rna_check = builder.get_object("rna_check")
        self.only_ids_check = builder.get_object("only_ids_check")
        self.only_seqs_check = builder.get_object("only_seqs_check")
        self.uppercase_check = builder.get_object("uppercase_check")
        self.lowercase_check = builder.get_object("lowercase_check")
        self.one_line_check = builder.get_object("one_line_check")
        self.bases_per_line_entry = builder.get_object("bases_per_line_entry")

        self.run_btn = builder.get_object("run_button")
        self.clean_btn = builder.get_object("clean_button")
        self.progress_bar = builder.get_object("progress_bar")

        self.output_notebook = builder.get_object("output_notebook")
        self.result_textview = builder.get_object("result_textview")
        self.log_textview = builder.get_object("log_textview")

        self._pulse_id = None
        self._connect_signals()
        self._setup_dnd()
        self._setup_option_logic()

    def _connect_signals(self):
        bind_file_chooser(
            self.input_browse_btn,
            self.input_entry,
            self.window,
            mode="open",
            title="Select Input Fasta File",
        )
        bind_file_chooser(
            self.output_browse_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save Output Fasta File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)
        self.clean_btn.connect("clicked", self._on_clean_clicked)

    def _setup_option_logic(self):
        def exclusive(first, second):
            def on_first(btn):
                if btn.get_active():
                    second.set_active(False)

            def on_second(btn):
                if btn.get_active():
                    first.set_active(False)

            first.connect("toggled", on_first)
            second.connect("toggled", on_second)

        exclusive(self.only_ids_check, self.only_seqs_check)
        exclusive(self.uppercase_check, self.lowercase_check)

        def one_line_toggled(btn):
            self.bases_per_line_entry.set_sensitive(not btn.get_active())

        self.one_line_check.connect("toggled", one_line_toggled)
        self.bases_per_line_entry.set_sensitive(not self.one_line_check.get_active())

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        self._attach_drop_target(self.input_entry, is_output=False)
        self._attach_drop_target(self.output_entry, is_output=True)

    def _attach_drop_target(self, entry, is_output: bool):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_entry_drop, entry, is_output)
        entry.add_controller(target)

    def _on_entry_drop(self, target, value, x, y, entry, is_output):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        if os.path.isdir(path):
            if not is_output:
                return False
            base = "manipulated"
            input_fa = self.input_entry.get_text().strip()
            if input_fa:
                base = os.path.splitext(os.path.basename(input_fa))[0] + "_manipulated"
            entry.set_text(os.path.join(path, base + ".fasta"))
        else:
            entry.set_text(path)
        return True

    # ---------- Helpers ----------
    def _append_log(self, text):
        def update():
            buf = self.log_textview.get_buffer()
            buf.insert(buf.get_end_iter(), text + "\n")
            mark = buf.create_mark(None, buf.get_end_iter(), False)
            self.log_textview.scroll_mark_onscreen(mark)
        GLib.idle_add(update)

    def _set_result(self, text):
        def update():
            self.result_textview.get_buffer().set_text(text)
        GLib.idle_add(update)

    def _start_pulse(self):
        self._stop_pulse()
        self._pulse_id = GLib.timeout_add(100, self._pulse_progress)

    def _pulse_progress(self):
        self.progress_bar.pulse()
        return True

    def _stop_pulse(self):
        if self._pulse_id is not None:
            GLib.source_remove(self._pulse_id)
            self._pulse_id = None

    def _on_clean_clicked(self, btn):
        self.result_textview.get_buffer().set_text("")
        self.log_textview.get_buffer().set_text("")
        self.progress_bar.set_fraction(0.0)

    # ---------- Run ----------
    def _on_run_clicked(self, btn):
        tab_index = self.input_notebook.get_current_page()
        input_path = None
        seq_text = None

        if tab_index == 0:
            input_path = self.input_entry.get_text().strip()
            if not input_path or not os.path.isfile(input_path):
                self._append_log(
                    f"Error: Input FASTA file not found: {input_path or '(not set)'}"
                )
                return
        else:
            buf = self.input_textview.get_buffer()
            seq_text = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)
            if not seq_text.strip():
                self._append_log("Error: Paste Input is empty.")
                return

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            if input_path:
                base = os.path.splitext(os.path.basename(input_path))[0] + "_manipulated"
            else:
                base = "manipulated"
            output_path = os.path.join(output_path, base + ".fasta")
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(f"Error: Output directory does not exist: {out_dir}")
                return

        one_line = self.one_line_check.get_active()
        bases_per_line = 60
        if not one_line:
            raw_width = self.bases_per_line_entry.get_text().strip()
            try:
                bases_per_line = int(raw_width)
                if bases_per_line <= 0:
                    raise ValueError
            except ValueError:
                self._append_log(
                    f"Error: Bases per Line must be a positive integer, got {raw_width!r}."
                )
                return

        options = {
            "reverse": self.reverse_check.get_active(),
            "complement": self.complement_check.get_active(),
            "rna": self.rna_check.get_active(),
            "uppercase": self.uppercase_check.get_active(),
            "lowercase": self.lowercase_check.get_active(),
            "only_ids": self.only_ids_check.get_active(),
            "only_seqs": self.only_seqs_check.get_active(),
            "one_line": one_line,
            "bases_per_line": bases_per_line,
        }

        btn.set_sensitive(False)
        self.clean_btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        option_text = ", ".join(
            f"{name}={value}" for name, value in options.items()
        )
        self._append_log(
            f"[Manipulate] Starting: {input_path if input_path else 'Paste Input'}"
            + (f" -> {output_path}" if output_path else " (Text Output only)")
        )
        self._append_log(f"[Manipulate] Options: {option_text}")

        def run_task():
            out_handle = None
            try:
                if output_path:
                    out_handle = open(output_path, "w", encoding="utf-8")

                display_limit = 1_000_000
                pieces = []
                shown = 0
                truncated = False
                count = 0

                if input_path is not None:
                    records = iter_fasta_records(path=input_path)
                else:
                    records = iter_fasta_records(text=seq_text)

                for record_id, seq in records:
                    text = transform_record(
                        record_id,
                        seq,
                        reverse=options["reverse"],
                        complement=options["complement"],
                        rna=options["rna"],
                        uppercase=options["uppercase"],
                        lowercase=options["lowercase"],
                        only_ids=options["only_ids"],
                        only_seqs=options["only_seqs"],
                        one_line=options["one_line"],
                        bases_per_line=options["bases_per_line"],
                    )
                    count += 1
                    line = text + "\n"
                    if out_handle is not None:
                        out_handle.write(line)
                    if shown < display_limit:
                        take = line[: display_limit - shown]
                        if len(take) < len(line):
                            truncated = True
                        pieces.append(take)
                        shown += len(take)
                    else:
                        truncated = True

                if count == 0:
                    return False, "[Manipulate] Error: No FASTA records found in input.", None

                result_text = "".join(pieces)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save the full result. ...\n"
                    )
                message = f"[Manipulate] Finished: {count} sequence(s)."
                if output_path:
                    message += f"\n[Manipulate] Output written to: {output_path}"
                if truncated:
                    message += "\n[Manipulate] Warning: Text Output truncated at 1,000,000 characters."
                return True, message, result_text
            except Exception as exc:
                return False, f"[Manipulate] Error: {exc}", None
            finally:
                if out_handle is not None:
                    out_handle.close()

        def on_task_done(success, message, result_text):
            self._stop_pulse()
            btn.set_sensitive(True)
            self.clean_btn.set_sensitive(True)
            self.progress_bar.set_fraction(0.0)
            self._append_log(message)
            if result_text is not None:
                self._set_result(result_text)
                self.output_notebook.set_current_page(0)

        def worker():
            success, message, result_text = run_task()
            GLib.idle_add(on_task_done, success, message, result_text)

        threading.Thread(target=worker, daemon=True).start()

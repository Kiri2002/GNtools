import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser
from gntools.tools.fasta_id_utils import iter_fasta_headers, split_header


def parse_ssr_pattern(text):
    """Parse 'unit-min_repeats' pairs separated by ';' or ':'.

    Returns (specs, errors) where specs is a dict {unit_length: min_repeats}.
    """
    specs = {}
    errors = []
    raw = (text or "").strip()
    if not raw:
        return specs, ["SSR Pattern is empty."]
    tokens = re.split(r"[;:]", raw)
    for token in tokens:
        token = token.strip()
        if not token:
            continue
        match = re.fullmatch(r"(\d+)\s*-\s*(\d+)", token)
        if not match:
            errors.append(
                f"Malformed SSR pattern token {token!r}; expected unit_length-min_repeats."
            )
            continue
        unit = int(match.group(1))
        min_repeats = int(match.group(2))
        if unit <= 0 or min_repeats <= 0:
            errors.append(
                f"SSR pattern token {token!r} must use positive integers."
            )
            continue
        if unit in specs:
            errors.append(f"Duplicate SSR pattern unit length: {unit}.")
            continue
        specs[unit] = min_repeats
    if not specs and not errors:
        errors.append("No SSR pattern pairs found.")
    return specs, errors


def find_ssr_hits(sequence, specs, max_length):
    """Find SSR loci in a sequence.

    Returns (hits, skipped_long), where hits are
    (start0, end0, unit_length, motif, repeat_count), sorted by position.
    Longer-period motifs overlapping an already detected smaller-period locus
    are dropped so the same repeat run is reported once.
    """
    upper = sequence.upper()
    hits = []
    skipped_long = 0
    for unit, min_repeats in sorted(specs.items()):
        pattern = re.compile(r"([ACGT]{%d})\1{%d,}" % (unit, min_repeats - 1))
        for match in pattern.finditer(upper):
            length = match.end() - match.start()
            if length > max_length:
                skipped_long += 1
                continue
            motif = match.group(1)
            hits.append(
                (match.start(), match.end(), unit, motif, length // unit)
            )

    hits.sort(key=lambda hit: (hit[0], hit[2], -(hit[1] - hit[0])))
    kept = []
    for hit in hits:
        if kept and hit[0] < kept[-1][1]:
            continue
        kept.append(hit)
    kept.sort(key=lambda hit: (hit[0], hit[2]))
    return kept, skipped_long


class SSRMinerController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.ssr_pattern_entry = builder.get_object("ssr_pattern_entry")
        self.max_ssr_entry = builder.get_object("max_ssr_entry")
        self.input_notebook = builder.get_object("input_notebook")
        self.input_entry = builder.get_object("input_entry")
        self.input_browse_btn = builder.get_object("input_browse_btn")
        self.input_textview = builder.get_object("input_textview")
        self.output_entry = builder.get_object("output_entry")
        self.output_browse_btn = builder.get_object("output_browse_btn")

        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._connect_signals()
        self._setup_dnd()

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
            title="Save SSR Result",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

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
            base = "SSR"
            input_fa = self.input_entry.get_text().strip()
            if input_fa:
                base = os.path.splitext(os.path.basename(input_fa))[0] + "_SSR"
            entry.set_text(os.path.join(path, base + ".txt"))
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

    # ---------- Run ----------
    def _on_run_clicked(self, btn):
        tab_index = self.input_notebook.get_current_page()
        input_path = None
        input_text = None
        if tab_index == 0:
            input_path = self.input_entry.get_text().strip()
            if not input_path or not os.path.isfile(input_path):
                self._append_log(
                    f"Error: Input FASTA file not found: {input_path or '(not set)'}"
                )
                return
        else:
            buf = self.input_textview.get_buffer()
            input_text = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)
            if not input_text.strip():
                self._append_log("Error: Paste Input is empty.")
                return

        specs, errors = parse_ssr_pattern(self.ssr_pattern_entry.get_text())
        if errors:
            for err in errors:
                self._append_log(f"[SSR] Error: {err}")
            return

        raw_max = self.max_ssr_entry.get_text().strip()
        try:
            max_kb = float(raw_max)
            if max_kb <= 0:
                raise ValueError
        except ValueError:
            self._append_log(
                f"Error: Max SSR Length(kb) must be a positive number, got {raw_max!r}."
            )
            return
        max_length = max(1, int(round(max_kb * 1024)))

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            base = "SSR"
            if input_path:
                base = os.path.splitext(os.path.basename(input_path))[0] + "_SSR"
            output_path = os.path.join(output_path, base + ".txt")
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(f"Error: Output directory does not exist: {out_dir}")
                return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[SSR] Starting: {input_path if input_path else 'Paste Input'} | "
            f"pattern={self.ssr_pattern_entry.get_text().strip()!r}, "
            f"max_length={max_kb} kb"
            + (f" -> {output_path}" if output_path else " (Text Output only)")
        )

        def run_task():
            out_handle = None
            try:
                if output_path:
                    out_handle = open(output_path, "w", encoding="utf-8")

                display_limit = 1_000_000
                pieces = []
                shown = 0
                truncated = False
                total_hits = 0
                skipped_long = 0
                seq_count = 0

                if input_path is not None:
                    records = iter_fasta_headers(path=input_path)
                else:
                    records = iter_fasta_headers(text=input_text)

                for header, sequence in records:
                    seq_count += 1
                    seq_id = split_header(header)[0]
                    hits, skipped = find_ssr_hits(sequence, specs, max_length)
                    skipped_long += skipped
                    for start0, end0, unit, motif, repeat_count in hits:
                        line = (
                            f"{seq_id}\t{start0 + 1}\t{end0}\t{motif}\t"
                            f"{unit}\t{repeat_count}\n"
                        )
                        total_hits += 1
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

                if seq_count == 0:
                    return False, "[SSR] Error: No FASTA records found in input.", None

                result_text = "".join(pieces)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save the full result. ...\n"
                    )
                message = (
                    f"[SSR] Finished: {total_hits} SSR(s) in {seq_count} sequence(s)."
                )
                if skipped_long:
                    message += f"\n[SSR] Warning: {skipped_long} SSR(s) exceeded the Max SSR Length and were skipped."
                if output_path:
                    message += f"\n[SSR] Output written to: {output_path}"
                if truncated:
                    message += "\n[SSR] Warning: Text Output truncated at 1,000,000 characters."
                return True, message, result_text
            except Exception as exc:
                return False, f"[SSR] Error: {exc}", None
            finally:
                if out_handle is not None:
                    out_handle.close()

        def on_task_done(success, message, result_text):
            self._stop_pulse()
            btn.set_sensitive(True)
            self.progress_bar.set_fraction(0.0)
            self._append_log(message)
            if result_text is not None:
                self._set_result(result_text)

        def worker():
            success, message, result_text = run_task()
            GLib.idle_add(on_task_done, success, message, result_text)

        threading.Thread(target=worker, daemon=True).start()

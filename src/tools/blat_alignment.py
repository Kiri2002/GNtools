# blat_alignment.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
"""GTK runner for UCSC BLAT (query vs reference FASTA/2bit)."""

import os
import shutil
import subprocess
import tempfile

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import (  # noqa: E402
    detect_sequence_file_type, fasta_from_text, head_lines, run_cancellable,
    run_process, sequence_file_format,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_FORMAT_EXTENSIONS = {
    "psl": ".psl",
    "pslx": ".pslx",
    "axt": ".axt",
    "maf": ".maf",
    "sim4": ".sim4",
    "wublast": ".wublast",
    "blast": ".blast",
    "blast8": ".blast8",
    "blast9": ".blast9",
}

_MODE_FLAGS = {
    "dna_dna": ["-t=dna", "-q=dna"],
    "rna_dna": ["-t=dna", "-q=rna"],
    "dna_rna": ["-t=rna", "-q=dna"],
    "dnax_dna": ["-t=dna", "-q=dnax"],
    "dna_dnax": ["-t=dnax", "-q=dna"],
    "prot_dna": ["-t=dnax", "-q=prot"],
    "prot_prot": ["-prot"],
}

_MODE_LABELS = {
    "auto": "Auto",
    "dna_dna": "DNA vs DNA",
    "rna_dna": "RNA vs DNA",
    "dna_rna": "DNA vs RNA",
    "dnax_dna": "DNAx vs DNA",
    "dna_dnax": "DNA vs DNAx",
    "prot_dna": "Protein vs DNA",
    "prot_prot": "Protein vs Protein",
}


class BlatAlignmentController(GxfPageController):
    tool_label = "BLAT"

    def setup(self):
        self.query_notebook = self.builder.get_object("query_notebook")
        self.query_entry = self.builder.get_object("query_entry")
        self.query_btn = self.builder.get_object("query_btn")
        self.query_view = self.builder.get_object("query_textview")
        self.db_notebook = self.builder.get_object("db_notebook")
        self.db_entry = self.builder.get_object("db_entry")
        self.db_btn = self.builder.get_object("db_btn")
        self.db_view = self.builder.get_object("db_textview")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.mode_combo = self.builder.get_object("mode_combo")
        self.min_score_entry = self.builder.get_object("min_score_entry")
        self.min_identity_entry = self.builder.get_object(
            "min_identity_entry"
        )
        self.outfmt_combo = self.builder.get_object("outfmt_combo")
        self.tile_size_entry = self.builder.get_object("tile_size_entry")
        self.step_size_entry = self.builder.get_object("step_size_entry")
        self.min_match_entry = self.builder.get_object("min_match_entry")
        self.max_gap_entry = self.builder.get_object("max_gap_entry")
        self.max_intron_entry = self.builder.get_object("max_intron_entry")
        self.no_head_check = self.builder.get_object("no_head_check")

        bind_file_chooser(
            self.query_btn, self.query_entry, self.window,
            mode="open", title="Select Query FASTA File",
        )
        bind_file_chooser(
            self.db_btn, self.db_entry, self.window,
            mode="open", title="Select Reference FASTA or 2bit File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save BLAT Result",
        )
        for entry in (self.query_entry, self.db_entry, self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_entry_drop, entry)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_entry_drop(self, _target, value, _x, _y, entry):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files or not files[0].get_path():
            return False
        entry.set_text(files[0].get_path())
        return True

    @staticmethod
    def _view_text(view):
        buffer = view.get_buffer()
        return buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )

    def _materialize(self, notebook, entry, view, default_id, temps,
                     allow_2bit=False):
        if notebook.get_current_page() == 1:
            text = self._view_text(view).strip()
            if not text:
                raise ValueError(f"{default_id} input is empty")
            handle, path = tempfile.mkstemp(
                prefix=f"gntools_blat_{default_id.lower()}_", suffix=".fa"
            )
            os.close(handle)
            temps.append(path)
            with open(path, "w", encoding="utf-8") as writer:
                writer.write(fasta_from_text(text, default_id))
            return path, f"{default_id} (paste)"
        path = entry.get_text().strip()
        if not path or not os.path.isfile(path):
            raise ValueError(
                f"{default_id} file not found: {path or '(not set)'}"
            )
        if allow_2bit and path.lower().endswith(".2bit"):
            return path, path
        if sequence_file_format(path) == "FastQ":
            raise ValueError(
                f"{default_id} input is FastQ; BLAT requires FASTA "
                "(or a 2bit reference)."
            )
        return path, path

    @staticmethod
    def _sequence_kind(path):
        if path.lower().endswith(".2bit"):
            return "dna"
        detected = detect_sequence_file_type(path)
        if detected == "Protein":
            return "prot"
        if detected == "RNA":
            return "rna"
        if detected in ("DNA", "Nucleic"):
            return "dna"
        if detected == "Mixed":
            raise ValueError(
                "Mixed protein/nucleotide sequences detected; split the "
                "input before running BLAT."
            )
        return "dna"

    def _auto_mode(self, db_path, query_path):
        db_kind = self._sequence_kind(db_path)
        query_kind = self._sequence_kind(query_path)
        if query_kind == "prot" and db_kind == "prot":
            return "prot_prot"
        if query_kind == "prot":
            return "prot_dna"
        if db_kind == "prot":
            return "dna_dnax"
        if query_kind == "rna":
            return "rna_dna"
        if db_kind == "rna":
            return "dna_rna"
        return "dna_dna"

    @staticmethod
    def _number(entry, label):
        text = entry.get_text().strip()
        if not text:
            return None
        try:
            return int(text)
        except ValueError:
            raise ValueError(f"{label} must be an integer: {text}") from None

    def _on_run_clicked(self, _button):
        if shutil.which("blat") is None:
            message = (
                "BLAT executable not found. Install UCSC blat and make sure "
                "`blat` is on PATH."
            )
            self._append_log(f"[BLAT] Error: {message}")
            self._set_result(f"# BLAT Sequence Alignment\n\nError:\n{message}\n")
            return
        temps = []
        try:
            query_path, query_source = self._materialize(
                self.query_notebook, self.query_entry, self.query_view,
                "Query", temps,
            )
            db_path, db_source = self._materialize(
                self.db_notebook, self.db_entry, self.db_view,
                "Database", temps, allow_2bit=True,
            )
            mode_id = self.mode_combo.get_active_id() or "auto"
            if mode_id == "auto":
                resolved = self._auto_mode(db_path, query_path)
            else:
                resolved = mode_id
            if resolved not in _MODE_LABELS:
                raise ValueError(f"Unsupported BLAT mode: {mode_id}")
            out_fmt = self.outfmt_combo.get_active_id() or "blast9"
            if out_fmt not in _FORMAT_EXTENSIONS:
                raise ValueError(f"Unsupported BLAT output format: {out_fmt}")
        except (ValueError, OSError) as error:
            for path in temps:
                try:
                    os.unlink(path)
                except OSError:
                    pass
            self._append_log(f"[BLAT] Error: {error}")
            return

        out_path = self.output_entry.get_text().strip()
        query_file = self.query_entry.get_text().strip()
        db_file = self.db_entry.get_text().strip()
        query_stem = ("query" if self.query_notebook.get_current_page() == 1
                      else os.path.splitext(os.path.basename(query_file))[0]
                      or "query")
        db_stem = ("database" if self.db_notebook.get_current_page() == 1
                   else os.path.splitext(os.path.basename(db_file))[0]
                   or "database")
        default_name = (
            f"{query_stem}.vs.{db_stem}.blat"
            f"{_FORMAT_EXTENSIONS[out_fmt]}"
        )
        fallback_dir = os.getcwd()
        if query_file and self.query_notebook.get_current_page() == 0:
            fallback_dir = os.path.dirname(query_file) or os.getcwd()
        if not out_path:
            out_path = os.path.join(fallback_dir, default_name)
        elif os.path.isdir(out_path):
            out_path = os.path.join(out_path, default_name)
        out_path = os.path.abspath(os.path.expanduser(out_path))

        def work():
            try:
                command = ["blat", db_path, query_path, out_path]
                min_score = self._number(self.min_score_entry, "Min score")
                min_identity = self.min_identity_entry.get_text().strip()
                if min_score is not None:
                    command.append(f"-minScore={min_score}")
                if min_identity:
                    command.append(f"-minIdentity={min_identity}")
                command.append(f"-out={out_fmt}")
                command.extend(_MODE_FLAGS.get(resolved, []))
                for entry, option, label in (
                    (self.tile_size_entry, "tileSize", "Tile size"),
                    (self.step_size_entry, "stepSize", "Step size"),
                    (self.min_match_entry, "minMatch", "Min match"),
                    (self.max_gap_entry, "maxGap", "Max gap"),
                    (self.max_intron_entry, "maxIntron", "Max intron"),
                ):
                    value = self._number(entry, label)
                    if value is not None:
                        command.append(f"-{option}={value}")
                if self.no_head_check.get_active():
                    command.append("-noHead")
                self._append_log(
                    f"[BLAT] Starting: {_MODE_LABELS[resolved]} -> {out_path}"
                )
                self._append_log("[BLAT] " + " ".join(command))
                result = run_process(
                    command, capture_output=True, text=True, check=True
                )
                if result.stdout.strip():
                    self._append_log(result.stdout.strip())
                if result.stderr.strip():
                    self._append_log(result.stderr.strip())
                count = 0
                if os.path.isfile(out_path):
                    with open(out_path, "r", encoding="utf-8",
                              errors="replace") as reader:
                        count = sum(1 for _ in reader)
                return {
                    "out_path": out_path,
                    "mode": _MODE_LABELS[resolved],
                    "out_fmt": out_fmt,
                    "rows": count,
                    "query": query_source,
                    "database": db_source,
                }
            except subprocess.CalledProcessError as error:
                detail = (error.stderr or error.stdout or "").strip()
                raise ValueError(
                    f"BLAT failed (exit {error.returncode})"
                    + (f":\n{detail}" if detail else "")
                ) from None
            finally:
                for path in temps:
                    try:
                        os.unlink(path)
                    except OSError:
                        pass

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BLAT] Error: {error}")
                self._set_result(f"# BLAT Sequence Alignment\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[BLAT] Finished: {stats['rows']} output line(s), "
                f"{stats['mode']}."
            )
            self._append_log(f"[BLAT] Output: {stats['out_path']}")
            lines = [
                "# BLAT Sequence Alignment",
                "Status: SUCCESS",
                f"Mode: {stats['mode']}",
                f"Output format: {stats['out_fmt']}",
                f"Query: {stats['query']}",
                f"Database: {stats['database']}",
                f"Output: {stats['out_path']}",
                f"Rows: {stats['rows']}",
                "",
                "Result preview (first 500 lines):",
                head_lines(stats["out_path"]),
            ]
            self._set_result("\n".join(lines) + "\n")

        run_cancellable(self, work, done)
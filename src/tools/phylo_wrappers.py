# phylo_wrappers.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Thin GUI wrappers around the external MUSCLE v3/v5, trimAL and IQ-TREE
# executables, mirroring TBtools' QuickRun* command construction.

import os
import shutil
import subprocess

MUSCLE_FORMATS = (
    ("Fasta", None),
    ("CLW", "-clw"),
    ("CLWStrict", "-clwstrict"),
    ("Html", "-html"),
)
TRIMAL_MODES = (
    ("ML_AUTOMATED1", "-automated1"),
    ("GAPPYOUT", "-gappyout"),
    ("STRICT", "-strict"),
    ("NJ_STRICTPLUS", "-strictplus"),
)
TRIMAL_FORMATS = (
    ("FASTA", "-fasta"),
    ("CLUSTAL", "-clustal"),
    ("NBRF", "-nbrf"),
    ("NEXUS", "-nexus"),
    ("MEGA", "-mega"),
    ("PHYLIP3_2", "-phylip3.2"),
    ("PHYLIP", "-phylip"),
)
MUSCLE5_METHODS = (("ALIGN", "-align"), ("SUPER5", "-super5"))


def resolve_executable(value, default):
    candidate = (value or "").strip() or default
    if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
        return candidate
    found = shutil.which(candidate)
    if not found:
        raise ValueError(
            f"Executable not found: {candidate}. Install it or set its path."
        )
    return found


def _require_input(path, label="input file"):
    if not os.path.isfile(path):
        raise ValueError(f"{label} not found: {path}")
    return os.fspath(path)


def _ensure_parent(path):
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)


def _run(command, log, label):
    log(f"[{label}] " + " ".join(command))
    result = subprocess.run(command, capture_output=True, text=True)
    output = (result.stdout or "") + (result.stderr or "")
    for line in output.splitlines()[-40:]:
        log(f"[{label}] {line}")
    if result.returncode != 0:
        raise ValueError(
            f"{label} exited with code {result.returncode}: "
            + (result.stderr or "").strip()[:500]
        )


def run_muscle(sequence, out_aln, executable="", out_format="Fasta",
               max_iterations=16, max_hours=0, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    sequence = _require_input(sequence, "sequence FASTA")
    _ensure_parent(out_aln)
    flags = dict(MUSCLE_FORMATS)
    if out_format not in flags:
        raise ValueError(f"Unknown MUSCLE output format: {out_format}")
    muscle = resolve_executable(executable, "muscle")
    command = [muscle, "-in", sequence, "-out", os.fspath(out_aln),
               "-maxiters", str(int(max_iterations))]
    if int(max_hours) > 0:
        command += ["-maxhours", str(int(max_hours))]
    if flags[out_format]:
        command.append(flags[out_format])
    _run(command, log, "MUSCLE")
    if not os.path.isfile(out_aln) or os.path.getsize(out_aln) == 0:
        raise ValueError("MUSCLE did not produce an output alignment.")
    log(f"[MUSCLE] Wrote {out_aln}")
    return {"out_path": os.fspath(out_aln), "command": command}


def run_muscle5(sequence, out_aln, executable="", method="ALIGN",
                consiters=2, refineiters=100, threads=0, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    sequence = _require_input(sequence, "sequence FASTA")
    _ensure_parent(out_aln)
    methods = dict(MUSCLE5_METHODS)
    if method not in methods:
        raise ValueError(f"Unknown MUSCLE v5 method: {method}")
    muscle = resolve_executable(executable, "muscle5")
    command = [muscle, methods[method], sequence,
               "-output", os.fspath(out_aln),
               "-consiters", str(int(consiters)),
               "-refineiters", str(int(refineiters))]
    if int(threads) > 0:
        command += ["-threads", str(int(threads))]
    _run(command, log, "MUSCLE5")
    if not os.path.isfile(out_aln) or os.path.getsize(out_aln) == 0:
        raise ValueError("MUSCLE v5 did not produce an output alignment.")
    log(f"[MUSCLE5] Wrote {out_aln}")
    return {"out_path": os.fspath(out_aln), "command": command}


def run_trimal(in_aln, out_aln, executable="", out_format="FASTA",
               trim_mode="ML_AUTOMATED1", keep_all_headers=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    in_aln = _require_input(in_aln, "aligned FASTA")
    _ensure_parent(out_aln)
    formats = dict(TRIMAL_FORMATS)
    modes = dict(TRIMAL_MODES)
    if out_format not in formats:
        raise ValueError(f"Unknown trimAL output format: {out_format}")
    if trim_mode not in modes:
        raise ValueError(f"Unknown trimAL trimming mode: {trim_mode}")
    trimal = resolve_executable(executable, "trimal")
    command = [trimal, "-in", in_aln, "-out", os.fspath(out_aln),
               formats[out_format], modes[trim_mode]]
    if keep_all_headers:
        command.append("-keepheader")
    _run(command, log, "trimAL")
    if not os.path.isfile(out_aln) or os.path.getsize(out_aln) == 0:
        raise ValueError("trimAL did not produce an output alignment.")
    log(f"[trimAL] Wrote {out_aln}")
    return {"out_path": os.fspath(out_aln), "command": command}


def run_iqtree(in_aln, out_prefix, executable="", model="Auto",
               free_rate=False, ascertainment_bias=False, ultra_fast=True,
               bootstrap=1000, threads=0, redo=False, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    in_aln = _require_input(in_aln, "alignment FASTA")
    prefix = os.fspath(out_prefix)
    _ensure_parent(prefix)
    iqtree = resolve_executable(executable, "iqtree")
    command = [iqtree, "-s", in_aln, "-pre", prefix]
    bootstrap = int(bootstrap)
    if bootstrap > 0:
        if ultra_fast:
            command += ["-bb", str(bootstrap), "-bnni"]
        else:
            command += ["-b", str(bootstrap)]
    model_name = "MFP" if model.strip().lower() == "auto" else model.strip()
    if free_rate:
        model_name += "+R"
    if ascertainment_bias:
        model_name += "+ASC"
    command += ["-m", model_name]
    if redo:
        command.append("-redo")
    command += ["-nt", "AUTO" if int(threads) < 1 else str(int(threads))]
    _run(command, log, "IQ-TREE")
    treefile = prefix + ".treefile"
    if not os.path.isfile(treefile):
        raise ValueError(
            f"IQ-TREE finished but no tree file was found: {treefile}"
        )
    log(f"[IQ-TREE] Wrote {treefile}")
    return {"out_path": treefile, "command": command, "prefix": prefix}


# ==================== GTK page controllers ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class _WrapperBase(GxfPageController):
    tool = "Tool"
    log_prefix = "[Wrapper]"

    def setup(self):
        self.exec_entry = self.builder.get_object("exec_entry")
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        bind_file_chooser(self.input_btn, self.input_entry, self.window,
                          mode="open", title=f"Select {self.tool} Input")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title=f"Save {self.tool} Output")
        for entry in (self.input_entry, self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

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

    def _output_path(self, source):
        raise NotImplementedError

    def _worker(self, source, output):
        raise NotImplementedError

    def _summary(self, stats):
        return f"Output: {stats['out_path']}\n"

    def _on_run_clicked(self, _button):
        source = self.input_entry.get_text().strip()
        if not source or not os.path.isfile(source):
            self._append_log(f"{self.log_prefix} Error: select the input file.")
            return
        output = self.output_entry.get_text().strip()
        if not output:
            output = self._output_path(source)
        self._append_log(
            f"{self.log_prefix} Running {self.tool} ..."
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"{self.log_prefix} Error: {error}")
                self._set_result(f"# {self.tool}\n\nError:\n{error}\n")
                return
            self._append_log(f"{self.log_prefix} Done.")
            self._set_result(f"# {self.tool}\n" + self._summary(stats))

        self.run_in_background(
            lambda: self._worker(source, output), done
        )


class MuscleWrapperController(_WrapperBase):
    tool = "MUSCLE Wrapper"
    log_prefix = "[MUSCLE]"

    def setup(self):
        super().setup()
        self.format_combo = self.builder.get_object("format_combo")
        self.iter_spin = self.builder.get_object("iter_spin")
        self.hours_spin = self.builder.get_object("hours_spin")

    def _output_path(self, source):
        stem = os.path.splitext(os.path.basename(source))[0]
        return os.path.join(os.path.dirname(source) or ".",
                            stem + ".muscle.aln")

    def _worker(self, source, output):
        index = self.format_combo.get_selected()
        out_format = MUSCLE_FORMATS[index if index >= 0 else 0][0]
        return run_muscle(
            source, output, executable=self.exec_entry.get_text(),
            out_format=out_format,
            max_iterations=int(self.iter_spin.get_value()),
            max_hours=int(self.hours_spin.get_value()),
            log=self._append_log,
        )


class MuscleV5Controller(_WrapperBase):
    tool = "MUSCLE Wrapper Version.5"
    log_prefix = "[MUSCLE5]"

    def setup(self):
        super().setup()
        self.method_combo = self.builder.get_object("method_combo")
        self.consiters_spin = self.builder.get_object("consiters_spin")
        self.refine_spin = self.builder.get_object("refine_spin")
        self.threads_spin = self.builder.get_object("threads_spin")

    def _output_path(self, source):
        stem = os.path.splitext(os.path.basename(source))[0]
        return os.path.join(os.path.dirname(source) or ".",
                            stem + ".muscle5.aln")

    def _worker(self, source, output):
        index = self.method_combo.get_selected()
        method = MUSCLE5_METHODS[index if index >= 0 else 0][0]
        return run_muscle5(
            source, output, executable=self.exec_entry.get_text(),
            method=method,
            consiters=int(self.consiters_spin.get_value()),
            refineiters=int(self.refine_spin.get_value()),
            threads=int(self.threads_spin.get_value()),
            log=self._append_log,
        )


class TrimalWrapperController(_WrapperBase):
    tool = "trimAL Wrapper"
    log_prefix = "[trimAL]"

    def setup(self):
        super().setup()
        self.format_combo = self.builder.get_object("format_combo")
        self.mode_combo = self.builder.get_object("mode_combo")
        self.keep_check = self.builder.get_object("keep_check")

    def _output_path(self, source):
        stem = os.path.splitext(os.path.basename(source))[0]
        return os.path.join(os.path.dirname(source) or ".",
                            stem + ".trimal.aln")

    def _worker(self, source, output):
        format_index = self.format_combo.get_selected()
        mode_index = self.mode_combo.get_selected()
        return run_trimal(
            source, output, executable=self.exec_entry.get_text(),
            out_format=TRIMAL_FORMATS[format_index if format_index >= 0
                                      else 0][0],
            trim_mode=TRIMAL_MODES[mode_index if mode_index >= 0 else 0][0],
            keep_all_headers=self.keep_check.get_active(),
            log=self._append_log,
        )


class IQTreeWrapperController(_WrapperBase):
    tool = "IQ-Tree Wrapper"
    log_prefix = "[IQ-TREE]"

    def setup(self):
        super().setup()
        self.model_entry = self.builder.get_object("model_entry")
        self.free_check = self.builder.get_object("free_check")
        self.asc_check = self.builder.get_object("asc_check")
        self.ultra_check = self.builder.get_object("ultra_check")
        self.bootstrap_spin = self.builder.get_object("bootstrap_spin")
        self.threads_spin = self.builder.get_object("threads_spin")
        self.redo_check = self.builder.get_object("redo_check")

    def _output_path(self, source):
        stem = os.path.splitext(os.path.basename(source))[0]
        return os.path.join(os.path.dirname(source) or ".", stem + ".iqtree")

    def _worker(self, source, output):
        prefix = output
        for suffix in (".treefile", ".iqtree", ".log", ".ckp.gz"):
            if prefix.endswith(suffix):
                prefix = prefix[:-len(suffix)]
                break
        return run_iqtree(
            source, prefix, executable=self.exec_entry.get_text(),
            model=self.model_entry.get_text().strip() or "Auto",
            free_rate=self.free_check.get_active(),
            ascertainment_bias=self.asc_check.get_active(),
            ultra_fast=self.ultra_check.get_active(),
            bootstrap=int(self.bootstrap_spin.get_value()),
            threads=int(self.threads_spin.get_value()),
            redo=self.redo_check.get_active(),
            log=self._append_log,
        )

    def _summary(self, stats):
        return (f"Prefix: {stats['prefix']}\n"
                f"Tree: {stats['out_path']}\n")

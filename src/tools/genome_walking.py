# genome_walking.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# e-Genome Walking / e-RACE: extends a seed sequence from its 3' end using
# reads aligned against a BLAST database, one hook at a time.
#
# TBtools' e-RACE panel lets the user pick the best supporting read from a
# Swing table on every step; that interactive selection cannot work headless.
# This module replaces it with a deterministic automatic rule (longest valid
# extension, then best bitscore, then read ID) while sharing TBtools' database
# building, BLAST parameters and filtering thresholds.

import os
import re
import subprocess
import tempfile

from gntools.tools.blast_extra import (
    initialize_fq_blast_db,
    make_fq_blast_db,
)

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(sequence):
    return sequence.translate(_COMPLEMENT)[::-1]


def _read_fastx_records(path):
    records = {}
    with open(path, "r", encoding="utf-8", errors="replace") as reader:
        lines = [line.rstrip("\n") for line in reader]
    if lines and lines[0].startswith("@"):
        for index in range(0, len(lines) - 3, 4):
            header = lines[index][1:].split()[0] if lines[index][1:].strip() else ""
            if header:
                records[header] = lines[index + 1].strip()
        return records
    name = None
    chunks = []
    for line in lines:
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(chunks)
            name = line[1:].split()[0] if line[1:].strip() else "Seq"
            chunks = []
        elif name is not None and line:
            chunks.append(line.strip())
    if name is not None:
        records[name] = "".join(chunks)
    return records


def _blast_hook(hook, db_prefix, threads, evalue, work_dir, log):
    query_path = os.path.join(work_dir, "hook.fa")
    out_path = os.path.join(work_dir, "hook.blast")
    with open(query_path, "w", encoding="utf-8") as writer:
        writer.write(">Hook Seq\n" + hook + "\n")
    argv = [
        "blastn",
        "-query", query_path,
        "-db", db_prefix,
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen "
                   "qstart qend sstart send evalue bitscore",
        "-num_threads", str(threads),
        "-evalue", str(evalue),
        "-max_target_seqs", "500",
        "-out", out_path,
    ]
    log("[Walking] " + " ".join(argv))
    run_process(
        argv, check=False, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, errors="replace",
    )
    hits = []
    if os.path.isfile(out_path):
        with open(out_path, "r", encoding="utf-8", errors="replace") as reader:
            for line in reader:
                columns = line.rstrip("\n").split("\t")
                if len(columns) < 12:
                    continue
                hits.append({
                    "read": columns[1],
                    "pident": float(columns[2]),
                    "length": int(columns[3]),
                    "mismatch": int(columns[4]),
                    "qstart": int(columns[6]),
                    "qend": int(columns[7]),
                    "sstart": int(columns[8]),
                    "send": int(columns[9]),
                    "bitscore": float(columns[11]),
                })
    return hits


def _extension_for(hit, hook_len, read_seq, max_query_start, min_extension,
                   min_identity, min_coverage):
    if hit["qend"] < hook_len - max_query_start:
        return None
    if hit["pident"] < min_identity:
        return None
    if hit["mismatch"] > 3:
        return None
    if hit["length"] < 0.8 * hook_len:
        return None
    if hook_len and (hit["length"] / float(hook_len)) < min_coverage:
        return None
    start = min(hit["sstart"], hit["send"]) - 1
    end = max(hit["sstart"], hit["send"])
    oriented = read_seq if hit["sstart"] <= hit["send"] else _revcomp(read_seq)
    extension = oriented[end:]
    extension = re.sub(r"[^ACGTNacgtn]", "", extension)
    if len(extension) < min_extension:
        return None
    return extension


def walk_genome(reads_path, db_dir, input_seq, out_fasta, hook_len=50,
                min_extension=5, max_query_start=5, threads=2,
                evalue="1000", min_identity=90.0, min_coverage=0.1,
                max_steps=1000, log=None):
    """Extends ``input_seq`` from its 3' end using reads.

    Returns a dict with the final sequence, extension length, step count and
    the per-step log. The final sequence is also written to ``out_fasta``.
    """
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(reads_path):
        raise ValueError(f"Reads file not found: {reads_path}")
    if not input_seq:
        raise ValueError("An input sequence is required.")
    if hook_len < 10:
        raise ValueError("Hook length must be at least 10 bases.")
    os.makedirs(db_dir, exist_ok=True)

    prefix = ""
    init = initialize_fq_blast_db(db_dir)
    if init.get("status") == "Success" and init.get("db_prefixes"):
        prefix = init["db_prefixes"][0]
    if not prefix:
        log("[Walking] Building BLAST database from reads...")
        built = make_fq_blast_db(reads_path, db_dir, log=log)
        if built.get("status") != "Success":
            raise ValueError(
                f"Database build failed: {built.get('status')} "
                f"{built.get('error', '')}"
            )
        init = initialize_fq_blast_db(db_dir)
        prefixes = init.get("db_prefixes") or []
        if not prefixes:
            raise ValueError("No BLAST database was created in " + db_dir)
        prefix = prefixes[0]

    reads = _read_fastx_records(reads_path)
    sequence = input_seq.strip()
    steps = []
    work_dir = tempfile.mkdtemp(prefix="gntools_walk_")
    try:
        for step in range(1, max_steps + 1):
            if len(sequence) <= hook_len:
                log("[Walking] Sequence shorter than the hook; stopping.")
                break
            hook = sequence[-hook_len:]
            hits = _blast_hook(hook, prefix, threads, evalue, work_dir, log)
            candidates = []
            for hit in hits:
                read_seq = reads.get(hit["read"])
                if read_seq is None:
                    continue
                extension = _extension_for(
                    hit, hook_len, read_seq, max_query_start,
                    min_extension, min_identity, min_coverage,
                )
                if extension is None:
                    continue
                candidates.append((len(extension), hit["bitscore"],
                                   hit["read"], extension))
            if not candidates:
                log(f"[Walking] Step {step}: no extension found; done.")
                break
            candidates.sort(key=lambda item: (-item[0], -item[1], item[2]))
            length, bitscore, read_id, extension = candidates[0]
            sequence += extension
            steps.append({
                "step": step,
                "read": read_id,
                "added": length,
                "bitscore": bitscore,
                "length": len(sequence),
            })
            log(
                f"[Walking] Step {step}: +{length} bp from {read_id} "
                f"(total {len(sequence)} bp)"
            )
    finally:
        import shutil
        shutil.rmtree(work_dir, ignore_errors=True)

    with open(out_fasta, "w", encoding="utf-8") as writer:
        writer.write(">Extended_Sequence\n")
        for index in range(0, len(sequence), 60):
            writer.write(sequence[index:index + 60] + "\n")
    return {
        "out_fasta": out_fasta,
        "sequence": sequence,
        "original_length": len(input_seq.strip()),
        "final_length": len(sequence),
        "extension_length": len(sequence) - len(input_seq.strip()),
        "steps": steps,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import (  # noqa: E402
    apply_blast_defaults, evalue_text, head_lines, max_threads,
    run_process, run_cancellable,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GenomeWalkingController(GxfPageController):
    def setup(self):
        self.reads_entry = self.builder.get_object("reads_entry")
        self.reads_btn = self.builder.get_object("reads_btn")
        self.db_entry = self.builder.get_object("db_dir_entry")
        self.db_btn = self.builder.get_object("db_dir_btn")
        self.input_view = self.builder.get_object("input_seq_textview")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.hook_spin = self.builder.get_object("hook_spin")
        self.min_ext_spin = self.builder.get_object("min_ext_spin")
        self.max_start_spin = self.builder.get_object("max_start_spin")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        apply_blast_defaults(self.evalue_entry)
        self.identity_entry = self.builder.get_object("identity_entry")
        self.coverage_entry = self.builder.get_object("coverage_entry")

        bind_file_chooser(
            self.reads_btn, self.reads_entry, self.window,
            mode="open", title="Select Reads FastQ/FASTA File",
        )
        bind_file_chooser(
            self.db_btn, self.db_entry, self.window,
            mode="folder", title="Select BLAST Database Directory",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Extended Sequence",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        reads = self.reads_entry.get_text().strip()
        if not reads or not os.path.isfile(reads):
            self._append_log(
                f"[Walking] Error: reads file not found: "
                f"{reads or '(not set)'}"
            )
            return
        buffer = self.input_view.get_buffer()
        input_seq = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        ).strip()
        input_seq = re.sub(r"^>.*$", "", input_seq, flags=re.MULTILINE).strip()
        input_seq = re.sub(r"\s+", "", input_seq)
        if not input_seq:
            self._append_log("[Walking] Error: the input sequence is empty.")
            return
        db_dir = self.db_entry.get_text().strip()
        if not db_dir:
            db_dir = os.path.join(
                os.path.dirname(reads) or ".",
                os.path.splitext(os.path.basename(reads))[0] + ".walkDB",
            )
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            output = os.path.join(
                os.path.dirname(reads) or ".", "extended_sequence.fa"
            )
        self._append_log(
            f"[Walking] Starting: seed {len(input_seq)} bp from {reads}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Walking] Error: {error}")
                self._set_result(f"# e-Genome Walking\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[Walking] Finished: {stats['steps'].__len__()} step(s), "
                f"+{stats['extension_length']} bp."
            )
            self._append_log(f"[Walking] Output: {stats['out_fasta']}")
            lines = [
                "# e-Genome Walking / e-RACE",
                f"Reads: {reads}",
                f"Seed length: {stats['original_length']}",
                f"Final length: {stats['final_length']}",
                f"Extension: +{stats['extension_length']} bp",
                f"Steps: {len(stats['steps'])}",
                f"Output: {stats['out_fasta']}",
                "",
                "Steps:",
            ]
            lines.extend(
                f"  {step['step']}: {step['read']} +{step['added']} bp "
                f"(bitscore {step['bitscore']:.1f})"
                for step in stats["steps"]
            )
            lines.append("")
            lines.append("Final sequence:")
            sequence = stats["sequence"]
            lines.extend(
                sequence[i:i + 60] for i in range(0, len(sequence), 60)
            )
            lines.append("")
            lines.append("Result preview (first 500 lines):")
            lines.append(head_lines(stats["out_fasta"]))
            self._set_result("\n".join(lines) + "\n")

        run_cancellable(self, 
            lambda: walk_genome(
                reads, db_dir, input_seq, output,
                hook_len=int(self.hook_spin.get_value()),
                min_extension=int(self.min_ext_spin.get_value()),
                max_query_start=int(self.max_start_spin.get_value()),
                threads=max_threads(),
                evalue=evalue_text(self.evalue_entry),
                min_identity=float(
                    self.identity_entry.get_text().strip() or "90"
                ),
                min_coverage=float(
                    self.coverage_entry.get_text().strip() or "0.1"
                ),
                log=self._append_log,
            ),
            done,
        )

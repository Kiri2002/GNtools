import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser

_FASTA_EXTENSIONS = {
    ".fa", ".fasta", ".fna", ".faa", ".fas", ".fsa", ".ffn", ".frn",
}
_GXF_EXTENSIONS = {".gff", ".gff2", ".gff3", ".gtf"}


def _normalize_id(value):
    normalized = (value or "").strip().lower()
    normalized = re.sub(
        r"^(?:chromosome|chrom|chr)[_\-\s]*", "", normalized
    )
    if normalized.isdigit():
        normalized = str(int(normalized))
    return normalized


def _iter_source_lines(source):
    if source["kind"] == "file":
        with open(source["path"], "r", encoding="utf-8", errors="replace") as handle:
            yield from handle
    else:
        yield from source["text"].splitlines()


def _detect_source_kind(source):
    for line in _iter_source_lines(source):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if stripped.startswith(">"):
            return "fasta"
        if len(line.rstrip("\r\n").split("\t")) >= 8:
            return "gxf"
        break
    if source["kind"] == "file":
        extension = os.path.splitext(source["path"])[1].lower()
        if extension in _FASTA_EXTENSIONS:
            return "fasta"
        if extension in _GXF_EXTENSIONS:
            return "gxf"
    return "unknown"


def _parse_genome(source):
    lengths = {}
    order = []
    duplicates = 0
    sequence_count = 0
    current_id = None
    current_length = 0

    def finalize():
        nonlocal duplicates
        if current_id is None:
            return
        if current_id in lengths:
            duplicates += 1
        else:
            lengths[current_id] = current_length
            order.append(current_id)

    for raw in _iter_source_lines(source):
        line = raw.rstrip("\r\n")
        if line.startswith(">"):
            finalize()
            header = line[1:].strip()
            tokens = header.split()
            current_id = tokens[0] if tokens else ""
            current_length = 0
            sequence_count += 1
        elif current_id is not None:
            current_length += len(re.sub(r"\s+", "", line))
    finalize()
    if not lengths:
        raise ValueError("No FASTA sequences found in the genome input.")
    return {
        "lengths": lengths,
        "order": order,
        "duplicates": duplicates,
        "sequence_count": sequence_count,
        "total_length": sum(lengths.values()),
    }


def _parse_gxf(source, genome_lengths, normalized_genome_lengths):
    seqids = set()
    record_count = 0
    malformed_lines = 0
    invalid_coordinates = 0
    out_of_range_count = 0
    out_of_range_examples = []
    max_overrun = 0

    for raw in _iter_source_lines(source):
        line = raw.rstrip("\r\n")
        if not line.strip() or line.startswith("#"):
            continue
        columns = line.split("\t")
        if len(columns) < 8:
            malformed_lines += 1
            continue
        seqid = columns[0].strip()
        try:
            start = int(columns[3])
            end = int(columns[4])
        except ValueError:
            malformed_lines += 1
            continue
        if start > end:
            start, end = end, start
        record_count += 1
        seqids.add(seqid)
        if start < 1 or end < 1:
            invalid_coordinates += 1
            continue
        length = genome_lengths.get(seqid)
        if length is None:
            length = normalized_genome_lengths.get(_normalize_id(seqid))
        if length is not None and end > length:
            out_of_range_count += 1
            overrun = end - length
            if overrun > max_overrun:
                max_overrun = overrun
            if len(out_of_range_examples) < 10:
                out_of_range_examples.append(
                    (seqid, start, end, length, overrun)
                )
    if record_count == 0:
        raise ValueError("No GFF3/GTF feature records found in the GXF input.")
    return {
        "seqids": seqids,
        "record_count": record_count,
        "malformed_lines": malformed_lines,
        "invalid_coordinates": invalid_coordinates,
        "out_of_range_count": out_of_range_count,
        "out_of_range_examples": out_of_range_examples,
        "max_overrun": max_overrun,
    }


def _analyze_match(genome, gxf):
    genome_lengths = genome["lengths"]
    genome_ids = set(genome_lengths)
    gxf_ids = gxf["seqids"]

    normalized_genome = {}
    normalized_genome_lengths = {}
    for genome_id in genome["order"]:
        normalized = _normalize_id(genome_id)
        normalized_genome.setdefault(normalized, []).append(genome_id)
        normalized_genome_lengths.setdefault(
            normalized, genome_lengths[genome_id]
        )

    normalized_gxf = {}
    for gxf_id in sorted(gxf_ids):
        normalized_gxf.setdefault(_normalize_id(gxf_id), []).append(gxf_id)

    exact_matches = gxf_ids & genome_ids
    exact_missing = set(gxf_ids) - genome_ids
    genome_only_ids = [
        genome_id for genome_id in genome["order"] if genome_id not in gxf_ids
    ]
    normalized_missing = set(normalized_gxf) - set(normalized_genome)
    normalized_match_count = sum(
        1 for gxf_id in gxf_ids
        if _normalize_id(gxf_id) in normalized_genome
    )
    normalized_examples = []
    normalized_missing_ids = []
    for gxf_id in sorted(gxf_ids):
        normalized = _normalize_id(gxf_id)
        if gxf_id not in genome_ids and normalized in normalized_genome:
            normalized_examples.append(
                (gxf_id, normalized_genome[normalized][0])
            )
        if normalized not in normalized_genome:
            normalized_missing_ids.append(gxf_id)

    # TBtools' GxfGenomeMatch rule: every GXF chromosome ID must be present
    # in the genome and the intersection must not be empty.
    is_match = (len(exact_missing) == 0 and len(exact_matches) > 0)
    verdict = "MATCH" if is_match else "MISMATCH"
    match_message = (
        "Congratulation!\nThe input files are matched."
        if is_match
        else "Sorry.\nIt seems that these two files are NOT matched."
    )
    coordinate_ok = gxf["out_of_range_count"] == 0

    return {
        "verdict": verdict,
        "is_match": is_match,
        "match_message": match_message,
        "exact_match_count": len(exact_matches),
        "gxf_difference_size": len(exact_missing),
        "fasta_difference_size": len(genome_only_ids),
        "gxf_difference_ids": sorted(exact_missing),
        "fasta_difference_ids": genome_only_ids,
        "normalized_match_count": normalized_match_count,
        "normalized_only_match_count": (
            normalized_match_count - len(exact_matches)
        ),
        "exact_missing": exact_missing,
        "normalized_missing": normalized_missing,
        "normalized_missing_ids": normalized_missing_ids,
        "normalized_examples": normalized_examples,
        "extra_genome_ids": genome_only_ids,
        "normalized_genome": normalized_genome,
        "normalized_genome_lengths": normalized_genome_lengths,
        "coordinate_ok": coordinate_ok,
    }


def _format_examples(items, limit=10):
    items = list(items)
    if not items:
        return "(none)"
    shown = items[:limit]
    text = ", ".join(str(item) for item in shown)
    if len(items) > limit:
        text += f", ... ({len(items) - limit} more)"
    return text


def _build_report(
    genome,
    gxf,
    genome_source,
    gxf_source,
    field_map,
    analysis,
):
    lines = [
        "# GXF Genome Match Test",
        f"Result: {analysis['verdict']}",
        analysis["match_message"],
        "",
        "Rule: all GXF chromosome IDs must be present in the genome, with at "
        "least one shared ID.",
        "",
        f"GXF input: {gxf_source['label']} ({field_map['gxf']})",
        f"Genome input: {genome_source['label']} ({field_map['genome']})",
        f"Intersection Size: {analysis['exact_match_count']}",
        f"Difference (GXF - Fasta) Size: {analysis['gxf_difference_size']}",
        f"Difference (Fasta - GXF) Size: {analysis['fasta_difference_size']}",
        "",
        f"Genome sequences: {genome['sequence_count']} "
        f"({len(genome['lengths'])} unique ID(s), {genome['total_length']} bp)",
        f"GXF feature records: {gxf['record_count']} "
        f"({len(gxf['seqids'])} unique sequence ID(s))",
    ]
    if analysis["gxf_difference_ids"]:
        lines.extend(
            [
                "",
                f"GXF IDs not found in the genome: "
                f"{_format_examples(analysis['gxf_difference_ids'])}",
            ]
        )
    if analysis["fasta_difference_ids"]:
        lines.extend(
            [
                f"Genome IDs not used by the GXF: "
                f"{_format_examples(analysis['fasta_difference_ids'])}",
            ]
        )

    diagnostics = []
    if analysis["normalized_only_match_count"]:
        diagnostics.append(
            f"GXF IDs matching only after normalizing chr prefixes, case and "
            f"leading zeros: {analysis['normalized_only_match_count']}"
        )
    if analysis["normalized_examples"]:
        diagnostics.append(
            "Normalized ID examples: "
            + _format_examples(
                [
                    f"{source} -> {target}"
                    for source, target in analysis["normalized_examples"]
                ]
            )
        )
    if analysis["normalized_missing_ids"]:
        diagnostics.append(
            f"GXF IDs still missing after normalization: "
            f"{len(analysis['normalized_missing_ids'])} "
            f"({_format_examples(sorted(analysis['normalized_missing_ids']))})"
        )
    if gxf["out_of_range_count"]:
        diagnostics.append(
            f"GXF features extending beyond genome sequence lengths: "
            f"{gxf['out_of_range_count']}"
        )
        if gxf["out_of_range_examples"]:
            diagnostics.append(
                "Out-of-range examples: "
                + _format_examples(
                    [
                        f"{seqid}:{start}-{end} > {length} "
                        f"(overrun {overrun})"
                        for seqid, start, end, length, overrun in gxf["out_of_range_examples"]
                    ]
                )
            )
        diagnostics.append(
            f"Maximum coordinate overrun: {gxf['max_overrun']} bp"
        )
    if gxf["malformed_lines"]:
        diagnostics.append(
            f"Malformed GXF lines skipped: {gxf['malformed_lines']}"
        )
    if gxf["invalid_coordinates"]:
        diagnostics.append(
            f"GXF features with invalid coordinates skipped: "
            f"{gxf['invalid_coordinates']}"
        )
    if genome["duplicates"]:
        diagnostics.append(
            f"Duplicate genome sequence IDs: {genome['duplicates']}"
        )
    if diagnostics:
        lines.extend(
            [
                "",
                "Additional diagnostics (informational; they do not change the "
                "TBtools match result above):",
            ]
        )
        lines.extend(diagnostics)
    return "\n".join(lines) + "\n"


class GxfGenomeMatchTestController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.gxf_notebook = builder.get_object("gxf_notebook")
        self.gxf_entry = builder.get_object("gxf_entry")
        self.gxf_browse_btn = builder.get_object("gxf_browse_btn")
        self.gxf_textview = builder.get_object("gxf_textview")
        self.genome_notebook = builder.get_object("genome_notebook")
        self.genome_entry = builder.get_object("genome_entry")
        self.genome_browse_btn = builder.get_object("genome_browse_btn")
        self.genome_textview = builder.get_object("genome_textview")
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._busy = False
        self._connect_signals()
        self._setup_dnd()

    def _connect_signals(self):
        bind_file_chooser(
            self.gxf_browse_btn,
            self.gxf_entry,
            self.window,
            mode="open",
            title="Select Input GXF File",
        )
        bind_file_chooser(
            self.genome_browse_btn,
            self.genome_entry,
            self.window,
            mode="open",
            title="Select Input Genome FASTA File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        for entry in (self.gxf_entry, self.genome_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_entry_drop, entry)
            entry.add_controller(target)

    def _on_entry_drop(self, target, value, x, y, entry):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path or os.path.isdir(path):
            return False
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

    def _read_input(self, notebook, entry, textview, label):
        if notebook.get_current_page() == 0:
            path = entry.get_text().strip()
            if not path or not os.path.isfile(path):
                raise ValueError(f"{label} file not found: {path or '(not set)'}")
            return {
                "kind": "file",
                "path": path,
                "label": f"file: {path}",
            }
        buffer = textview.get_buffer()
        text = buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(), True)
        if not text.strip():
            raise ValueError(f"{label} Paste Input is empty.")
        return {"kind": "paste", "text": text, "label": "pasted text"}

    # ---------- Run ----------
    def _on_run_clicked(self, btn):
        if self._busy:
            return
        try:
            first = self._read_input(
                self.gxf_notebook, self.gxf_entry, self.gxf_textview, "GXF input"
            )
            second = self._read_input(
                self.genome_notebook,
                self.genome_entry,
                self.genome_textview,
                "Genome input",
            )
        except ValueError as exc:
            self._append_log(f"[GXFMatch] Error: {exc}")
            return

        first_kind = _detect_source_kind(first)
        second_kind = _detect_source_kind(second)
        if first_kind == "gxf" and second_kind == "fasta":
            gxf_source = first
            genome_source = second
            field_map = {"gxf": "field 1", "genome": "field 2"}
            swapped = False
        elif first_kind == "fasta" and second_kind == "gxf":
            gxf_source = second
            genome_source = first
            field_map = {"gxf": "field 2", "genome": "field 1"}
            swapped = True
        else:
            self._append_log(
                "[GXFMatch] Error: could not detect one GXF and one genome FASTA input "
                f"(field 1={first_kind}, field 2={second_kind})."
            )
            return

        self._busy = True
        self.run_btn.set_sensitive(False)
        self._start_pulse()
        self._append_log(
            f"[GXFMatch] Starting: GXF={gxf_source['label']} ({field_map['gxf']}), "
            f"genome={genome_source['label']} ({field_map['genome']})"
            + (" [field order auto-detected/swapped]" if swapped else "")
        )

        def run_task():
            try:
                genome = _parse_genome(genome_source)
                genome_lengths = genome["lengths"]
                normalized_genome_lengths = {
                    _normalize_id(genome_id): length
                    for genome_id, length in genome_lengths.items()
                }
                # normalize the concatenated genome mapping after exact lengths
                for genome_id in genome["order"]:
                    normalized_genome_lengths.setdefault(
                        _normalize_id(genome_id), genome_lengths[genome_id]
                    )
                gxf = _parse_gxf(
                    gxf_source, genome_lengths, normalized_genome_lengths
                )
                analysis = _analyze_match(genome, gxf)
                report = _build_report(
                    genome,
                    gxf,
                    genome_source,
                    gxf_source,
                    field_map,
                    analysis,
                )
                message = (
                    f"[GXFMatch] Finished: {analysis['verdict']} "
                    f"(GXF records={gxf['record_count']}, "
                    f"GXF IDs={len(gxf['seqids'])}, "
                    f"genome sequences={len(genome['lengths'])}, "
                    f"intersection={analysis['exact_match_count']}, "
                    f"GXF-Fasta={analysis['gxf_difference_size']}, "
                    f"Fasta-GXF={analysis['fasta_difference_size']}, "
                    f"out-of-range features={gxf['out_of_range_count']})."
                )
                return True, message, report
            except Exception as exc:
                return False, f"[GXFMatch] Error: {exc}", None

        def on_task_done(success, message, result_text):
            self._stop_pulse()
            self._busy = False
            self.run_btn.set_sensitive(True)
            self._append_log(message)
            if result_text is not None:
                self._set_result(result_text)

        def runner():
            success, message, result_text = run_task()
            GLib.idle_add(on_task_done, success, message, result_text)

        threading.Thread(target=runner, daemon=True).start()

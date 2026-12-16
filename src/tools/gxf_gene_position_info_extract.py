import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.gxf_sequences_extract import GTF, detect_gxf_file_type, iter_gxf_records
from gntools.tools.widgets import bind_file_chooser

_MRNA_PATTERN = re.compile(r"(?:mRNA)|(?:transcript\b)", re.IGNORECASE)
_GENE_PATTERN = re.compile(r"gene", re.IGNORECASE)
_EXON_PATTERN = re.compile(r"exon", re.IGNORECASE)
_CDS_PATTERN = re.compile(r"CDS", re.IGNORECASE)
_UTR_PATTERN = re.compile(r"UTR", re.IGNORECASE)
_START_PATTERN = re.compile(r"start_codon", re.IGNORECASE)
_STOP_PATTERN = re.compile(r"stop_codon", re.IGNORECASE)


def _first_value(attrs, key):
    values = attrs.get(key)
    if values:
        return values[0]
    return None


def _merge_values(target, values):
    for value in values:
        if value not in target:
            target.append(value)


def _gtf_to_gff(record):
    attrs = {key: list(values) for key, values in record["attrs"].items()}
    feature = record["feature"]
    if _GENE_PATTERN.fullmatch(feature):
        if "gene_id" in attrs:
            gene_values = attrs.pop("gene_id")
            attrs["ID"] = gene_values
    elif _MRNA_PATTERN.search(feature):
        feature = "mRNA"
        if "gene_id" in attrs:
            parent_values = attrs.pop("gene_id")
            if "Parent" in attrs:
                _merge_values(attrs["Parent"], parent_values)
            else:
                attrs["Parent"] = parent_values
        elif "geneID" in attrs:
            parent_values = attrs.pop("geneID")
            if "Parent" in attrs:
                _merge_values(attrs["Parent"], parent_values)
            else:
                attrs["Parent"] = parent_values
        elif "gene_name" in attrs:
            parent_values = attrs.pop("gene_name")
            if "Parent" in attrs:
                _merge_values(attrs["Parent"], parent_values)
            else:
                attrs["Parent"] = parent_values
        if "transcript_id" in attrs:
            transcript_values = attrs.pop("transcript_id")
            attrs["ID"] = transcript_values
    elif (
        _EXON_PATTERN.search(feature)
        or _CDS_PATTERN.search(feature)
        or _UTR_PATTERN.search(feature)
        or _STOP_PATTERN.search(feature)
        or _START_PATTERN.search(feature)
    ):
        if "transcript_id" in attrs:
            attrs["Parent"] = attrs.pop("transcript_id")
        elif _EXON_PATTERN.search(feature):
            if "transcriptId" in attrs:
                attrs["Parent"] = attrs.pop("transcriptId")
        elif _CDS_PATTERN.search(feature):
            if "proteinId" in attrs:
                attrs["Parent"] = attrs.pop("proteinId")
        elif _START_PATTERN.search(feature) or _STOP_PATTERN.search(feature):
            if "transcriptId" in attrs:
                attrs["Parent"] = attrs.pop("transcriptId")
            elif "proteinId" in attrs:
                attrs["Parent"] = attrs.pop("proteinId")
            elif "name" in attrs:
                parent_values = attrs.pop("name")
                if "Parent" in attrs:
                    _merge_values(attrs["Parent"], parent_values)
                else:
                    attrs["Parent"] = parent_values
    return {
        "chrom": record["chrom"],
        "feature": feature,
        "start": record["start"],
        "end": record["end"],
        "strand": record["strand"],
        "attrs": attrs,
    }


class _PreviewBuffer:
    def __init__(self, limit):
        self.limit = max(0, limit)
        self.length = 0
        self.parts = []
        self.truncated = False

    def add_row(self, row):
        if self.truncated:
            return
        line = row + "\n"
        if self.length + len(line) > self.limit:
            self.truncated = True
            return
        self.parts.append(line)
        self.length += len(line)

    def text(self):
        return "".join(self.parts)


def _write_row(handle, preview, row):
    line = row + "\n"
    if handle is not None:
        handle.write(line)
    preview.add_row(row)


def _compose_preview(
    gene_preview,
    gene_count,
    gene_truncated,
    chr_preview,
    chr_count,
    chr_truncated,
):
    parts = ["# Gene Position\n"]
    if gene_count == 0:
        parts.append("(no rows)\n")
    elif gene_preview:
        parts.append(gene_preview)
    if gene_truncated:
        parts.append(
            "# ... Gene Position preview truncated. Set an output file for "
            "the complete table. ...\n"
        )
    parts.append("\n# Chr Length Info\n")
    if chr_count == 0:
        parts.append("(no rows)\n")
    elif chr_preview:
        parts.append(chr_preview)
    if chr_truncated:
        parts.append(
            "# ... Chr Length Info preview truncated. Set an output file for "
            "the complete table. ...\n"
        )
    return "".join(parts)


def extract_gene_position(
    input_path,
    target_feature,
    gene_output_path=None,
    chr_output_path=None,
    display_limit=1_000_000,
):
    target_pattern = re.compile(target_feature, re.IGNORECASE)
    file_type = detect_gxf_file_type(input_path)

    mrna_attr_order = []
    seen_mrna_attrs = set()
    for record in iter_gxf_records(input_path, file_type):
        if not _MRNA_PATTERN.fullmatch(record["feature"]):
            continue
        converted = _gtf_to_gff(record) if file_type == GTF else record
        for key in converted["attrs"]:
            if key not in seen_mrna_attrs:
                seen_mrna_attrs.add(key)
                mrna_attr_order.append(key)

    gene_handle = None
    chr_handle = None
    try:
        if gene_output_path:
            gene_handle = open(gene_output_path, "w", encoding="utf-8")
        if chr_output_path:
            chr_handle = open(chr_output_path, "w", encoding="utf-8")
    except Exception:
        if gene_handle is not None:
            gene_handle.close()
        if chr_handle is not None:
            chr_handle.close()
        raise

    gene_limit = max(0, display_limit - 100_000)
    gene_preview_buffer = _PreviewBuffer(gene_limit)
    primary_count = 0
    fallback_count = 0
    target_match_count = 0
    missing_parent = 0
    missing_id = 0
    target_parent_regions = {}
    process_gene_ids = set()
    chrom_lengths = {}

    try:
        for record in iter_gxf_records(input_path, file_type):
            chrom = record["chrom"]
            start = record["start"]
            end = record["end"]
            current_max = chrom_lengths.get(chrom)
            record_max = max(start, end)
            if current_max is None or record_max > current_max:
                chrom_lengths[chrom] = record_max

            if target_pattern.fullmatch(record["feature"]):
                target_match_count += 1
                converted = _gtf_to_gff(record) if file_type == GTF else record
                parent = _first_value(converted["attrs"], "Parent")
                if parent is None:
                    missing_parent += 1
                else:
                    region = target_parent_regions.get(parent)
                    if region is None:
                        target_parent_regions[parent] = {
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                        }
                    else:
                        if start < region["start"]:
                            region["start"] = start
                        if end > region["end"]:
                            region["end"] = end

            if _MRNA_PATTERN.fullmatch(record["feature"]):
                converted = _gtf_to_gff(record) if file_type == GTF else record
                attrs = converted["attrs"]
                feature_id = _first_value(attrs, "ID")
                if feature_id is None:
                    missing_id += 1
                    continue
                process_gene_ids.add(feature_id)
                row_fields = [
                    chrom,
                    feature_id,
                    str(start),
                    str(end),
                    record["strand"],
                ]
                for key in mrna_attr_order:
                    if key in attrs:
                        value_text = ";;;".join(attrs[key])
                    else:
                        value_text = f"{feature_id}-NA"
                    row_fields.extend((key, value_text))
                _write_row(
                    gene_handle,
                    gene_preview_buffer,
                    "\t".join(row_fields),
                )
                primary_count += 1

        for parent_id, region in target_parent_regions.items():
            if parent_id in process_gene_ids:
                continue
            fallback_count += 1
            _write_row(
                gene_handle,
                gene_preview_buffer,
                "\t".join(
                    [
                        region["chrom"],
                        parent_id,
                        str(region["end"]),
                        str(region["start"]),
                    ]
                ),
            )
    finally:
        if gene_handle is not None:
            gene_handle.close()

    gene_count = primary_count + fallback_count
    gene_preview_text = gene_preview_buffer.text()

    chr_preview_limit = max(
        0, display_limit - len(gene_preview_text)
    )
    chr_preview_buffer = _PreviewBuffer(chr_preview_limit)
    chr_count = 0
    try:
        for chrom, max_end in chrom_lengths.items():
            row = f"{chrom}\t{max_end}"
            if chr_handle is not None:
                chr_handle.write(row + "\n")
            chr_preview_buffer.add_row(row)
            chr_count += 1
    finally:
        if chr_handle is not None:
            chr_handle.close()

    chr_preview_text = chr_preview_buffer.text()
    preview = _compose_preview(
        gene_preview_text,
        gene_count,
        gene_preview_buffer.truncated,
        chr_preview_text,
        chr_count,
        chr_preview_buffer.truncated,
    )
    return {
        "primary_count": primary_count,
        "fallback_count": fallback_count,
        "gene_count": gene_count,
        "chr_count": chr_count,
        "target_match_count": target_match_count,
        "missing_parent": missing_parent,
        "missing_id": missing_id,
        "gene_preview_truncated": gene_preview_buffer.truncated,
        "chr_preview_truncated": chr_preview_buffer.truncated,
        "preview": preview,
    }


class GxfGenePositionInfoExtractController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_gxf_entry = builder.get_object("input_gxf_entry")
        self.input_gxf_browse_btn = builder.get_object("input_gxf_browse_btn")
        self.output_gene_pos_entry = builder.get_object("output_gene_pos_entry")
        self.output_gene_pos_browse_btn = builder.get_object(
            "output_gene_pos_browse_btn"
        )
        self.output_chr_len_entry = builder.get_object("output_chr_len_entry")
        self.output_chr_len_browse_btn = builder.get_object(
            "output_chr_len_browse_btn"
        )
        self.target_feature_entry = builder.get_object("target_feature_entry")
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
            self.input_gxf_browse_btn,
            self.input_gxf_entry,
            self.window,
            mode="open",
            title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.output_gene_pos_browse_btn,
            self.output_gene_pos_entry,
            self.window,
            mode="save",
            title="Save Gene Position File",
        )
        bind_file_chooser(
            self.output_chr_len_browse_btn,
            self.output_chr_len_entry,
            self.window,
            mode="save",
            title="Save Optional Chr Length Info File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        input_target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        input_target.connect(
            "drop", self._on_input_drop, self.input_gxf_entry
        )
        self.input_gxf_entry.add_controller(input_target)

        for entry, suffix in (
            (self.output_gene_pos_entry, ".genePos.txt"),
            (self.output_chr_len_entry, ".chrLenInfo.txt"),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect(
                "drop", self._on_output_drop, entry, suffix
            )
            entry.add_controller(target)

    def _on_input_drop(self, target, value, x, y, entry):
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

    def _on_output_drop(self, target, value, x, y, entry, suffix):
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
            entry.set_text(self._derived_output_path(path, suffix))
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

    def _derived_output_path(self, directory, suffix):
        input_path = self.input_gxf_entry.get_text().strip()
        if input_path:
            stem = os.path.splitext(os.path.basename(input_path))[0]
        else:
            stem = "gxf"
        return os.path.join(directory, stem + suffix)

    def _prepare_output_path(self, entry, suffix, label):
        raw = entry.get_text().strip()
        if not raw:
            return None
        path = raw
        if os.path.isdir(path):
            path = self._derived_output_path(path, suffix)
            entry.set_text(path)
        parent = os.path.dirname(os.path.abspath(path))
        if not os.path.isdir(parent):
            raise ValueError(
                f"{label} directory does not exist: {parent}"
            )
        return path

    # ---------- Run ----------
    def _on_run_clicked(self, btn):
        if self._busy:
            return
        input_path = self.input_gxf_entry.get_text().strip()
        if not input_path or not os.path.isfile(input_path):
            self._append_log(
                f"[GXFGenePos] Error: Input GFF3/GTF file not found: "
                f"{input_path or '(not set)'}"
            )
            return
        target_feature = self.target_feature_entry.get_text().strip()
        try:
            re.compile(target_feature, re.IGNORECASE)
        except re.error as exc:
            self._append_log(
                f"[GXFGenePos] Error: invalid Target Feature regex "
                f"{target_feature!r}: {exc}"
            )
            return
        try:
            gene_output_path = self._prepare_output_path(
                self.output_gene_pos_entry,
                ".genePos.txt",
                "Gene Position output",
            )
            chr_output_path = self._prepare_output_path(
                self.output_chr_len_entry,
                ".chrLenInfo.txt",
                "Chr Length output",
            )
        except ValueError as exc:
            self._append_log(f"[GXFGenePos] Error: {exc}")
            return

        input_real = os.path.realpath(input_path)
        if gene_output_path and os.path.realpath(gene_output_path) == input_real:
            self._append_log(
                "[GXFGenePos] Error: Gene Position output must not overwrite the input file."
            )
            return
        if chr_output_path and os.path.realpath(chr_output_path) == input_real:
            self._append_log(
                "[GXFGenePos] Error: Chr Length output must not overwrite the input file."
            )
            return
        if (
            gene_output_path
            and chr_output_path
            and os.path.realpath(gene_output_path)
            == os.path.realpath(chr_output_path)
        ):
            self._append_log(
                "[GXFGenePos] Error: Gene Position and Chr Length outputs must be different files."
            )
            return

        self._busy = True
        self.run_btn.set_sensitive(False)
        self._start_pulse()
        self._append_log(
            f"[GXFGenePos] Starting: input={input_path}, "
            f"target_feature={target_feature!r}, "
            f"genePos={gene_output_path or '(Text Output)'}, "
            f"chrLen={chr_output_path or '(none)'}"
        )

        def run_task():
            try:
                result = extract_gene_position(
                    input_path,
                    target_feature,
                    gene_output_path=gene_output_path,
                    chr_output_path=chr_output_path,
                )
                message_parts = [
                    f"[GXFGenePos] Finished: {result['gene_count']} gene-position row(s) "
                    f"({result['primary_count']} mRNA/transcript, "
                    f"{result['fallback_count']} target-feature parent fallback), "
                    f"{result['chr_count']} chromosome row(s); "
                    f"target-feature matches={result['target_match_count']}."
                ]
                if gene_output_path:
                    message_parts.append(
                        f"[GXFGenePos] Gene Position written to: {gene_output_path}"
                    )
                if chr_output_path:
                    message_parts.append(
                        f"[GXFGenePos] Chr Length Info written to: {chr_output_path}"
                    )
                return True, "\n".join(message_parts), result
            except Exception as exc:
                return False, f"[GXFGenePos] Error: {exc}", None

        def on_task_done(success, message, result):
            self._stop_pulse()
            self._busy = False
            self.run_btn.set_sensitive(True)
            self._append_log(message)
            if result is not None:
                if result["fallback_count"]:
                    self._append_log(
                        "[GXFGenePos] Fixed CDS to Parent Info. Automately."
                    )
                if result["missing_parent"]:
                    self._append_log(
                        f"[GXFGenePos] Warning: {result['missing_parent']} "
                        "target feature record(s) had no Parent attribute and were skipped."
                    )
                if result["missing_id"]:
                    self._append_log(
                        f"[GXFGenePos] Warning: {result['missing_id']} "
                        "mRNA/transcript record(s) had no ID attribute and were skipped."
                    )
                if result["target_match_count"] == 0:
                    self._append_log(
                        "[GXFGenePos] Note: no feature matched Target Feature; "
                        "only mRNA/transcript rows were produced."
                    )
                self._set_result(result["preview"])

        def runner():
            success, message, result = run_task()
            GLib.idle_add(on_task_done, success, message, result)

        threading.Thread(target=runner, daemon=True).start()

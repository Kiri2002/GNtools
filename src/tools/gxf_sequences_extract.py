import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.fasta_id_utils import format_fasta_record, iter_fasta_headers, split_header
from gntools.tools.widgets import bind_file_chooser

GFF3 = "GFF3"
GTF = "GTF"

_COMPLEMENT = {
    "A": "T", "C": "G", "G": "C", "T": "A", "U": "A",
    "a": "t", "c": "g", "g": "c", "t": "a", "u": "a",
    "N": "N", "n": "n",
}


def _parse_gff3_attributes(attribute_text):
    attrs = {}
    text = attribute_text or ""
    if text.startswith('"') and text.endswith('"'):
        text = text[1:-1]
    previous_key = None
    for part in text.split(";"):
        if not part:
            continue
        if "=" in part:
            key, value_text = part.split("=", 1)
            key = key.strip()
            if not key:
                continue
            values = []
            for value in value_text.split(","):
                value = value.strip()
                if value not in values:
                    values.append(value)
            attrs[key] = values
            previous_key = key
        elif previous_key is not None:
            value = part.strip()
            if value not in attrs[previous_key]:
                attrs[previous_key].append(value)
    return attrs


def _split_gtf_fields(attribute_text):
    fields = []
    buffer = []
    in_quotes = False
    for char in attribute_text or "":
        if char == '"':
            in_quotes = not in_quotes
            buffer.append(char)
        elif char == ";" and not in_quotes:
            fields.append("".join(buffer))
            buffer = []
        else:
            buffer.append(char)
    if buffer:
        fields.append("".join(buffer))
    return fields


def _parse_gtf_attributes(attribute_text):
    attrs = {}
    for field in _split_gtf_fields(attribute_text):
        field = field.strip()
        if not field:
            continue
        parts = field.split(None, 1)
        if len(parts) < 2:
            continue
        key = parts[0]
        value = parts[1].strip()
        if value.startswith('"') and value.endswith('"') and len(value) >= 2:
            value = value[1:-1]
        attrs[key] = [value]
    return attrs


def detect_gxf_file_type(path):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) < 9:
                continue
            first_attribute = columns[8].split(";")[0]
            return GFF3 if "=" in first_attribute else GTF
    raise ValueError("No GFF3/GTF records found in the input file.")


def iter_gxf_records(path, file_type):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) < 8:
                continue
            try:
                start = int(columns[3])
                end = int(columns[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            attributes = {}
            if len(columns) >= 9:
                if file_type == GFF3:
                    attributes = _parse_gff3_attributes(columns[8])
                else:
                    attributes = _parse_gtf_attributes(columns[8])
            yield {
                "chrom": columns[0],
                "feature": columns[2],
                "start": start,
                "end": end,
                "strand": columns[6],
                "attrs": attributes,
            }


def collect_feature_attributes(path):
    file_type = detect_gxf_file_type(path)
    feature_attrs = {}
    seen = {}
    record_count = 0
    for record in iter_gxf_records(path, file_type):
        record_count += 1
        feature = record["feature"]
        if not record["attrs"]:
            continue
        if feature not in feature_attrs:
            feature_attrs[feature] = []
            seen[feature] = set()
        for key in record["attrs"]:
            if key not in seen[feature]:
                seen[feature].add(key)
                feature_attrs[feature].append(key)
    if record_count == 0:
        raise ValueError("No GFF3/GTF records found in the input file.")
    return file_type, feature_attrs, record_count


def build_groups(path, file_type, feature_tag, id_attr):
    groups = {}
    missing_attribute = 0
    for record in iter_gxf_records(path, file_type):
        if record["feature"] != feature_tag:
            continue
        values = record["attrs"].get(id_attr) or []
        if not values or not values[0]:
            missing_attribute += 1
            continue
        group_id = values[0]
        key = (record["chrom"], group_id)
        if key not in groups:
            groups[key] = {
                "chrom": record["chrom"],
                "id": group_id,
                "id_attr": id_attr,
                "features": [],
            }
        groups[key]["features"].append(record)
    return list(groups.values()), missing_attribute


def _revcomp_preserve_case(sequence):
    result = []
    for char in reversed(sequence):
        if char in _COMPLEMENT:
            result.append(_COMPLEMENT[char])
        elif char.islower():
            result.append("n")
        else:
            result.append("N")
    return "".join(result)


def _merge_attributes(features):
    merged = {}
    for feature in features:
        for key, values in feature["attrs"].items():
            if key not in merged:
                merged[key] = []
            for value in values:
                if value not in merged[key]:
                    merged[key].append(value)
    return merged


def _flank_low(sequence, anchor_start, bases, label, force_text):
    if bases <= 0:
        return "", ""
    if anchor_start - bases < 0:
        if anchor_start == 1:
            value = 0
            raw = ""
        else:
            value = anchor_start
            raw = sequence[0:anchor_start - 1]
        field = f"\t{label}_Stream_Len {value} {force_text}"
    else:
        field = f"\t{label}_Stream_Len {bases}"
        raw = sequence[max(0, anchor_start - bases - 1):anchor_start - 1]
    raw = raw.lower()
    if len(raw) < bases:
        raw = ("N" * (bases - len(raw))) + raw
    return field, raw


def _flank_high(sequence, anchor_end, bases, label, force_text):
    if bases <= 0:
        return "", ""
    chromosome_length = len(sequence)
    if anchor_end + bases >= chromosome_length:
        value = chromosome_length - anchor_end
        field = f"\t{label}_Stream_Len {value} {force_text}"
        raw = sequence[anchor_end:chromosome_length]
    else:
        field = f"\t{label}_Stream_Len {bases}"
        raw = sequence[anchor_end:anchor_end + bases]
    raw = raw.lower()
    if len(raw) < bases:
        raw += "N" * (bases - len(raw))
    return field, raw


def _extract_group(group, genome_sequence, upstream, downstream, only_flanks, keep_attrs):
    features = sorted(group["features"], key=lambda item: item["start"])
    chromosome_length = len(genome_sequence)
    for feature in features:
        if (
            feature["start"] < 1
            or feature["end"] > chromosome_length
            or feature["start"] > feature["end"]
        ):
            raise ValueError(
                f"feature {group['id']} has coordinates outside {group['chrom']}"
            )

    first = features[0]
    last = features[-1]
    reverse = first["strand"] == "-"
    strand = "-" if reverse else "+"
    header = f"{group['id']}\t{strand}\t"

    if not only_flanks:
        feature_chunks = []
        intervals = []
        previous_end = 0
        for feature in features:
            feature_chunks.append(
                genome_sequence[feature["start"] - 1:feature["end"]]
            )
            intervals.append(feature["start"] - previous_end)
            previous_end = feature["end"]
        if intervals:
            intervals.pop(0)
        feature_text = "".join(feature_chunks)
        min_start = first["start"]
        max_end = last["end"]
    else:
        intervals = []
        feature_text = ""
        min_start = first["start"]
        max_end = last["end"]

    chunks = []
    if reverse:
        if downstream > 0:
            field, raw = _flank_low(
                genome_sequence,
                first["start"],
                downstream,
                "Down",
                "Force_Down_Stream_to_ChrLen",
            )
            header += field
            chunks.append(raw)
        if feature_text:
            chunks.append(feature_text)
        if upstream > 0:
            field, raw = _flank_high(
                genome_sequence,
                last["end"],
                upstream,
                "Up",
                "Force_Up_Stream_to_Chr_Start",
            )
            header += field
            chunks.append(raw)
        sequence = _revcomp_preserve_case("".join(chunks))
    else:
        if upstream > 0:
            field, raw = _flank_low(
                genome_sequence,
                first["start"],
                upstream,
                "Up",
                "Force_Up_Stream_to_Chr_Start",
            )
            header += field
            chunks.append(raw)
        if feature_text:
            chunks.append(feature_text)
        if downstream > 0:
            field, raw = _flank_high(
                genome_sequence,
                last["end"],
                downstream,
                "Down",
                "Force_Down_Stream_to_ChrLen",
            )
            header += field
            chunks.append(raw)
        sequence = "".join(chunks)

    if keep_attrs:
        interval_text = "[" + ", ".join(str(item) for item in intervals) + "]"
        header += (
            f"\tLen={len(sequence)}\tFeature_Counts={len(features)}"
            f"\tFeature_InteveralLen_Arr\t{interval_text}"
        )
        merged_attrs = _merge_attributes(features)
        attribute_parts = []
        primary_attr = group.get("id_attr")
        ordered_keys = []
        if primary_attr in merged_attrs:
            ordered_keys.append(primary_attr)
        ordered_keys.extend(
            key for key in merged_attrs if key != primary_attr
        )
        for key in ordered_keys:
            attribute_parts.append(
                f"{key}={','.join(merged_attrs[key])}"
            )
        if not only_flanks:
            attribute_parts.append(
                f"Location={group['chrom']}:{min_start} {max_end}"
            )
        if attribute_parts:
            header += "\t" + "\t".join(attribute_parts)
    return header, sequence


def _sanitize_tag(tag):
    value = re.sub(r"[^A-Za-z0-9._-]+", "_", tag or "").strip("_")
    return value or "sequences"


class GxfSequencesExtractController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_gff_entry = builder.get_object("input_gff_entry")
        self.input_gff_browse_btn = builder.get_object("input_gff_browse_btn")
        self.feature_tag_dropdown = builder.get_object("feature_tag_dropdown")
        self.feature_id_dropdown = builder.get_object("feature_id_dropdown")
        self.initialize_btn = builder.get_object("initialize_button")
        self.input_genome_entry = builder.get_object("input_genome_entry")
        self.input_genome_browse_btn = builder.get_object("input_genome_browse_btn")
        self.max_counts_entry = builder.get_object("max_counts_entry")
        self.min_counts_entry = builder.get_object("min_counts_entry")
        self.upstream_entry = builder.get_object("upstream_entry")
        self.downstream_entry = builder.get_object("downstream_entry")
        self.retain_attrs_check = builder.get_object("retain_attrs_check")
        self.retain_only_check = builder.get_object("retain_only_check")
        self.output_entry = builder.get_object("output_entry")
        self.output_browse_btn = builder.get_object("output_browse_btn")
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._feature_attrs = {}
        self._feature_tags = []
        self._initialized = False
        self._initialized_path = None
        self._gff_format = None
        self._busy = False
        self._pulse_id = None
        self._updating_dropdowns = False

        self._connect_signals()
        self._setup_dnd()
        self._update_controls()

    def _connect_signals(self):
        bind_file_chooser(
            self.input_gff_browse_btn,
            self.input_gff_entry,
            self.window,
            mode="open",
            title="Select Input GTF/GFF3 File",
        )
        bind_file_chooser(
            self.input_genome_browse_btn,
            self.input_genome_entry,
            self.window,
            mode="open",
            title="Select Genome FASTA File",
        )
        bind_file_chooser(
            self.output_browse_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save Extracted FASTA File",
        )
        self.input_gff_entry.connect("changed", self._on_gff_entry_changed)
        self.initialize_btn.connect("clicked", self._on_initialize_clicked)
        self.feature_tag_dropdown.connect("notify::selected", self._on_feature_tag_changed)
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        self._attach_drop_target(self.input_gff_entry, is_output=False)
        self._attach_drop_target(self.input_genome_entry, is_output=False)
        self._attach_drop_target(self.output_entry, is_output=True)

    def _attach_drop_target(self, entry, is_output):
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
            entry.set_text(self._derived_output_path(path))
        else:
            entry.set_text(path)
        return True

    def _derived_output_path(self, directory):
        gff_path = self.input_gff_entry.get_text().strip()
        stem = "features"
        if gff_path:
            stem = os.path.splitext(os.path.basename(gff_path))[0]
        tag = self._dropdown_text(self.feature_tag_dropdown)
        if not tag:
            tag = "sequences"
        return os.path.join(directory, f"{stem}_{_sanitize_tag(tag)}.fasta")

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

    def _dropdown_text(self, dropdown):
        model = dropdown.get_model()
        selected = dropdown.get_selected()
        if model is None or selected is None or selected < 0:
            return ""
        try:
            return model.get_string(selected)
        except Exception:
            return ""

    def _update_controls(self):
        selected_tag = self._dropdown_text(self.feature_tag_dropdown)
        selected_id = self._dropdown_text(self.feature_id_dropdown)
        has_feature = bool(selected_tag)
        has_id = bool(selected_id)
        self.feature_tag_dropdown.set_sensitive(self._initialized and not self._busy)
        self.feature_id_dropdown.set_sensitive(
            self._initialized and not self._busy and has_feature
        )
        self.initialize_btn.set_sensitive(not self._busy)
        self.input_gff_entry.set_sensitive(not self._busy)
        self.input_gff_browse_btn.set_sensitive(not self._busy)
        self.run_btn.set_sensitive(
            self._initialized and not self._busy and has_feature and has_id
        )

    def _set_dropdown(self, dropdown, items, select_index=0):
        model = Gtk.StringList.new(list(items))
        dropdown.set_model(model)
        if items:
            dropdown.set_selected(select_index if 0 <= select_index < len(items) else 0)
        else:
            dropdown.set_selected(Gtk.INVALID_LIST_POSITION)

    def _populate_feature_ids(self, tag):
        attrs = self._feature_attrs.get(tag, [])
        self._updating_dropdowns = True
        try:
            self._set_dropdown(self.feature_id_dropdown, attrs, 0)
        finally:
            self._updating_dropdowns = False
        self._update_controls()

    def _on_gff_entry_changed(self, entry):
        if self._initialized:
            self._initialized = False
            self._initialized_path = None
            self._gff_format = None
            self._feature_attrs = {}
            self._feature_tags = []
            self._updating_dropdowns = True
            try:
                self._set_dropdown(self.feature_tag_dropdown, [], 0)
                self._set_dropdown(self.feature_id_dropdown, [], 0)
            finally:
                self._updating_dropdowns = False
            self._append_log(
                "[GXFExtract] Input annotation changed; click Initialize again."
            )
        self._update_controls()

    def _on_feature_tag_changed(self, dropdown, pspec):
        if self._updating_dropdowns or not self._initialized:
            return
        tag = self._dropdown_text(dropdown)
        self._populate_feature_ids(tag)

    # ---------- Initialize ----------
    def _on_initialize_clicked(self, btn):
        if self._busy:
            return
        path = self.input_gff_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log(
                f"[GXFExtract] Error: Annotation file not found: {path or '(not set)'}"
            )
            return
        self._busy = True
        self._update_controls()
        self._start_pulse()
        self._append_log(f"[GXFExtract] Initializing annotation: {path}")

        def worker():
            try:
                file_type, feature_attrs, record_count = collect_feature_attributes(path)
                return path, file_type, feature_attrs, record_count, None
            except Exception as exc:
                return path, None, None, 0, str(exc)

        def on_done(path_result, file_type, feature_attrs, record_count, error):
            self._stop_pulse()
            self._busy = False
            self._update_controls()
            if error is not None:
                self._append_log(f"[GXFExtract] Initialization error: {error}")
                return
            if self.input_gff_entry.get_text().strip() != path_result:
                self._append_log(
                    "[GXFExtract] Initialization discarded because the annotation file changed."
                )
                return
            if not feature_attrs:
                self._append_log(
                    "[GXFExtract] Initialization finished, but no feature tags with attributes were found."
                )
                return
            self._gff_format = file_type
            self._initialized_path = path_result
            self._feature_attrs = feature_attrs
            self._feature_tags = list(feature_attrs.keys())
            self._updating_dropdowns = True
            try:
                self._set_dropdown(self.feature_tag_dropdown, self._feature_tags, 0)
            finally:
                self._updating_dropdowns = False
            self._initialized = True
            self._populate_feature_ids(self._feature_tags[0])
            self._update_controls()
            self._append_log(
                f"[GXFExtract] Initialization finished ({file_type}, {record_count} record(s)). "
                f"Feature tags: {', '.join(self._feature_tags)}"
            )
            if not feature_attrs.get(self._feature_tags[0]):
                self._append_log(
                    "[GXFExtract] Warning: the selected Feature Tag has no attributes."
                )

        def runner():
            result = worker()
            GLib.idle_add(on_done, *result)

        threading.Thread(target=runner, daemon=True).start()

    # ---------- Run ----------
    def _on_run_clicked(self, btn):
        if self._busy or not self._initialized:
            return
        gff_path = self.input_gff_entry.get_text().strip()
        if gff_path != self._initialized_path:
            self._append_log(
                "[GXFExtract] Error: annotation file changed; click Initialize again."
            )
            return
        feature_tag = self._dropdown_text(self.feature_tag_dropdown)
        feature_id = self._dropdown_text(self.feature_id_dropdown)
        if not feature_tag or not feature_id:
            self._append_log(
                "[GXFExtract] Error: select both Feature Tag and Feature ID after Initialize."
            )
            return
        genome_path = self.input_genome_entry.get_text().strip()
        if not genome_path or not os.path.isfile(genome_path):
            self._append_log(
                f"[GXFExtract] Error: Genome FASTA file not found: {genome_path or '(not set)'}"
            )
            return

        max_counts = self._parse_optional_count(self.max_counts_entry, "Max Feature Counts")
        if max_counts is False:
            return
        min_counts = self._parse_optional_count(self.min_counts_entry, "Min Feature Counts")
        if min_counts is False:
            return
        upstream = self._parse_nonnegative_int(self.upstream_entry, "Up Stream Bases")
        if upstream is False:
            return
        downstream = self._parse_nonnegative_int(self.downstream_entry, "Down Stream Bases")
        if downstream is False:
            return
        retain_attrs = self.retain_attrs_check.get_active()
        retain_only = self.retain_only_check.get_active()
        if retain_only and upstream == 0 and downstream == 0:
            self._append_log(
                "[GXFExtract] Error: Retain Only requires Up Stream Bases or Down Stream Bases to be greater than 0."
            )
            return

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            output_path = self._derived_output_path(output_path)
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(
                    f"[GXFExtract] Error: Output directory does not exist: {out_dir}"
                )
                return
            input_real_paths = {os.path.realpath(gff_path), os.path.realpath(genome_path)}
            if os.path.realpath(output_path) in input_real_paths:
                self._append_log(
                    "[GXFExtract] Error: Output file must not overwrite an input file."
                )
                return

        self._busy = True
        self._update_controls()
        self._start_pulse()
        self._append_log(
            f"[GXFExtract] Starting: feature={feature_tag}, id={feature_id}, "
            f"genome={genome_path}, up={upstream}, down={downstream}, "
            f"retain_attrs={retain_attrs}, retain_only={retain_only}"
            + (f" -> {output_path}" if output_path else " (Text Output only)")
        )

        def run_task():
            out_handle = None
            try:
                if output_path:
                    out_handle = open(output_path, "w", encoding="utf-8")
                groups, missing_attribute = build_groups(
                    gff_path, self._gff_format, feature_tag, feature_id
                )
                groups_by_chrom = {}
                for group in groups:
                    groups_by_chrom.setdefault(group["chrom"], []).append(group)

                display_limit = 1_000_000
                preview_parts = []
                preview_shown = 0
                truncated = False
                extracted = 0
                filtered = 0
                invalid = 0
                processed_chroms = set()
                total_groups = len(groups)

                for genome_header, genome_sequence in iter_fasta_headers(path=genome_path):
                    chrom = split_header(genome_header)[0]
                    if chrom in processed_chroms or chrom not in groups_by_chrom:
                        continue
                    processed_chroms.add(chrom)
                    for group in groups_by_chrom[chrom]:
                        count = len(group["features"])
                        if max_counts is not None and count > max_counts:
                            filtered += 1
                            continue
                        if min_counts is not None and count < min_counts:
                            filtered += 1
                            continue
                        try:
                            header, sequence = _extract_group(
                                group,
                                genome_sequence,
                                upstream,
                                downstream,
                                retain_only,
                                retain_attrs,
                            )
                        except Exception:
                            invalid += 1
                            continue
                        text = format_fasta_record(header, sequence)
                        if out_handle is not None:
                            out_handle.write(text)
                        extracted += 1
                        if preview_shown < display_limit:
                            take = text[:display_limit - preview_shown]
                            if len(take) < len(text):
                                truncated = True
                            preview_parts.append(take)
                            preview_shown += len(take)
                        else:
                            truncated = True

                missing_chrom_groups = sum(
                    len(groups_by_chrom[chrom])
                    for chrom in groups_by_chrom
                    if chrom not in processed_chroms
                )
                if extracted == 0:
                    result_text = (
                        "No sequences were extracted with the selected feature, "
                        "feature ID and filters.\n"
                    )
                else:
                    result_text = "".join(preview_parts)
                    if truncated:
                        result_text += (
                            "\n# ... Text Output truncated at 1,000,000 characters. "
                            "Set an Output File to save the complete result. ...\n"
                        )
                message = (
                    f"[GXFExtract] Finished: {extracted} sequence(s) extracted from "
                    f"{total_groups} group(s); {filtered} group(s) filtered by feature counts; "
                    f"{missing_attribute} feature record(s) lacked the selected ID; "
                    f"{missing_chrom_groups} group(s) were on sequences absent from the genome; "
                    f"{invalid} group(s) had invalid coordinates."
                )
                if output_path:
                    message += f"\n[GXFExtract] Output written to: {output_path}"
                if truncated:
                    message += "\n[GXFExtract] Warning: Text Output truncated at 1,000,000 characters."
                return True, message, result_text
            except Exception as exc:
                return False, f"[GXFExtract] Error: {exc}", None
            finally:
                if out_handle is not None:
                    out_handle.close()

        def on_task_done(success, message, result_text):
            self._stop_pulse()
            self._busy = False
            self._update_controls()
            self._append_log(message)
            if result_text is not None:
                self._set_result(result_text)

        def runner():
            success, message, result_text = run_task()
            GLib.idle_add(on_task_done, success, message, result_text)

        threading.Thread(target=runner, daemon=True).start()

    def _parse_optional_count(self, entry, label):
        raw = entry.get_text().strip()
        if not raw:
            return None
        try:
            value = int(raw)
            if value < 0:
                raise ValueError
        except ValueError:
            self._append_log(
                f"[GXFExtract] Error: {label} must be a non-negative integer, got {raw!r}."
            )
            return False
        return value

    def _parse_nonnegative_int(self, entry, label):
        raw = entry.get_text().strip()
        try:
            value = int(raw) if raw else 0
            if value < 0:
                raise ValueError
        except ValueError:
            self._append_log(
                f"[GXFExtract] Error: {label} must be a non-negative integer, got {raw!r}."
            )
            return False
        return value

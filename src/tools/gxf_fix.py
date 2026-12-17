# gxf_fix.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Python port of TBtools' GXF Fix pipeline (GXFFix.process + GXFSort.sortByPretty).
# The pipeline is reproduced stage by stage, including TBtools' ordering quirks
# (stable position sort, tree-based "pretty" sort, Java HashSet iteration order
# for root nodes) so the output is byte-identical to TBtools 2.570.

import math
import os
import re
import shutil
import tempfile

from gntools.tools.gxf_io import (
    GFF3,
    GTF,
    GxfRecord,
    detect_gxf_type,
    format_gff3_record,
    format_gtf_record,
    iter_gxf,
    parse_gff3_attributes,
)

# ---------------------------------------------------------------------------
# TBtools regular expressions (Pattern.CASE_INSENSITIVE everywhere).
# ---------------------------------------------------------------------------

_GENE_FLAG = re.compile(r"gene", re.IGNORECASE)
_MRNA_FLAG = re.compile(r"(?:mRNA)|(?:transcript\b)|(?:miRNA\b)", re.IGNORECASE)
_EXON_FLAG = re.compile(r"exon", re.IGNORECASE)
_CDS_FLAG = re.compile(r"cds", re.IGNORECASE)
_UTR_FLAG = re.compile(r"utr", re.IGNORECASE)

# RecallmRNAFeature's own flags (broader than GXFFix's mRNA flag).
_RECALL_EXON_FLAG = re.compile(
    r"(?:exon)|(?:cds)|(?:utr)|(?:.*codon.*)", re.IGNORECASE
)
_RECALL_MRNA_FLAG = re.compile(
    r"(?:mRNA)|(?:transcript\b)|(?:ncRNA)|(?:miRNA)|(?:rRNA)|(?:snoRNA)"
    r"|(?:snRNA)|(?:tRNA)|(?:lnc_RNA)|(?:lncRNA)",
    re.IGNORECASE,
)

# GXFSort's feature flags.
_SORT_GROUP_FLAG = re.compile(
    r"(?:mRNA)|(?:transcript\b)|(?:gene)", re.IGNORECASE
)
_SORT_CDS_EXON_FLAG = re.compile(
    r"(?:cds)|(?:exon\b)|(?:utr)", re.IGNORECASE
)

_REPEATED_ID_ATTR_KEYS = (
    "ID", "Parent", "Name", "Dbxref", "orig_transcript_id", "orig_protein_id",
)
_REPEATED_ID_PREFIX_THRESHOLD = 0.85

_PHASE_ASSOCIATED_CDS = (
    "CDS", "exon", "UTR", "five_prime_UTR", "three_prime_UTR",
    "5_prime_utr", "3_prime_utr", "start_codon", "stop_codon",
)


# ---------------------------------------------------------------------------
# Java String / HashMap / HashSet emulation.
#
# GXFSort.getBasalNodes iterates a java.util.HashSet<String>, so the order in
# which root nodes are emitted depends on String.hashCode and HashMap bucket
# ordering.  Reproducing it is required for byte-identical output when a block
# has more than one root (for example a mRNA whose gene record is missing).
# ---------------------------------------------------------------------------


def _java_string_hash(value):
    """java.lang.String.hashCode (UTF-16 code units, 32-bit signed)."""
    result = 0
    for char in value:
        code = ord(char)
        if code > 0xFFFF:
            code -= 0x10000
            for unit in (0xD800 + (code >> 10), 0xDC00 + (code & 0x3FF)):
                result = (31 * result + unit) & 0xFFFFFFFF
        else:
            result = (31 * result + code) & 0xFFFFFFFF
    return result


def _java_spread(hash_value):
    return (hash_value ^ (hash_value >> 16)) & 0xFFFFFFFF


class _JavaHashSetOrder:
    """Insertion for a java.util.HashSet<String>, iteration in bucket order."""

    def __init__(self):
        self._capacity = 16
        self._threshold = 12
        self._buckets = [[] for _ in range(16)]
        self._members = set()

    def add(self, value):
        if value in self._members:
            return
        index = _java_spread(_java_string_hash(value)) & (self._capacity - 1)
        self._buckets[index].append(value)
        self._members.add(value)
        if len(self._members) > self._threshold:
            self._resize()

    def _resize(self):
        old_buckets = self._buckets
        self._capacity *= 2
        self._threshold = int(self._capacity * 0.75)
        self._buckets = [[] for _ in range(self._capacity)]
        for bucket in old_buckets:
            for value in bucket:
                index = (
                    _java_spread(_java_string_hash(value))
                    & (self._capacity - 1)
                )
                self._buckets[index].append(value)

    def iteration_order(self):
        return [value for bucket in self._buckets for value in bucket]


def _java_hashset_order(values):
    ordered = _JavaHashSetOrder()
    for value in values:
        ordered.add(value)
    return ordered.iteration_order()


def _java_split(text, separator):
    """java.lang.String.split: trailing empty strings are removed."""
    parts = text.split(separator)
    while parts and parts[-1] == "":
        parts.pop()
    return parts


# ---------------------------------------------------------------------------
# Small record helpers.
# ---------------------------------------------------------------------------


def _first(attributes, key):
    values = attributes.get(key)
    return values[0] if values else None


def _add_unique(values, value):
    if value not in values:
        values.append(value)


def _make_record(columns, attributes, original=""):
    record = GxfRecord()
    record.chr = columns[0]
    record.source = columns[1]
    record.feature = columns[2]
    record.start = columns[3]
    record.end = columns[4]
    record.score = columns[5]
    record.strand = columns[6]
    record.phase = columns[7]
    record.attributes = attributes
    record.original = original
    return record


def _fork_record(chr_id, start, end, feature, source, strand, score, phase,
                 attributes):
    record = GxfRecord()
    record.chr = chr_id
    record.source = source
    record.feature = feature
    # Java sometimes keeps the original coordinate string and sometimes uses
    # Long.toString(); callers pass str for the former and int for the latter.
    record.start = start if isinstance(start, str) else str(start)
    record.end = end if isinstance(end, str) else str(end)
    record.score = score
    record.strand = strand
    record.phase = phase
    record.attributes = attributes
    return record


def _load(path):
    """Read all records of a GFF3/GTF file (GXFReader equivalent)."""
    gxf_type = detect_gxf_type(path)
    if gxf_type is None:
        raise ValueError(
            "TBtools can not decide whether input file is GFF3 or GTF format...."
        )
    return list(iter_gxf(path, gxf_type)), gxf_type


class _Gff3Writer:
    """TBtools Gff3Writer: always writes the ##gff-version 3 header."""

    def __init__(self, path):
        self._handle = open(path, "w", encoding="utf-8", newline="\n")
        self._handle.write("##gff-version 3\n")

    def write(self, record):
        self._handle.write(format_gff3_record(record) + "\n")

    def close(self):
        self._handle.close()


class _GxfWriter:
    """TBtools GXFWriter: no header; GFF3 formatting for a GFF3 input."""

    def __init__(self, path, gxf_type):
        self._handle = open(path, "w", encoding="utf-8", newline="\n")
        self._gxf_type = gxf_type

    def write(self, record):
        if self._gxf_type == GFF3:
            line = format_gff3_record(record)
        else:
            line = format_gtf_record(record, quoted=True)
        self._handle.write(line + "\n")

    def close(self):
        self._handle.close()


# ---------------------------------------------------------------------------
# GTF -> GFF3 conversion (exact GXFconverter.gtf2gff port; gxf_io's version is
# equivalent for gene/mRNA/exon/CDS/codon records but differs for UTR-only GTF
# records, which TBtools leaves untouched).
# ---------------------------------------------------------------------------

_GTF_MRNA_FLAG = re.compile(r"(?:mRNA)|(?:transcript\b)", re.IGNORECASE)
_GTF_EXON_FLAG = re.compile(r"exon", re.IGNORECASE)
_GTF_CDS_FLAG = re.compile(r"CDS", re.IGNORECASE)
_GTF_UTR_FLAG = re.compile(r"UTR", re.IGNORECASE)
_GTF_START_CODON_FLAG = re.compile(r"start_codon", re.IGNORECASE)
_GTF_STOP_CODON_FLAG = re.compile(r"stop_codon", re.IGNORECASE)


def _gtf2gff(record):
    attributes = record.attributes
    feature = record.feature
    if re.fullmatch(r"gene", feature, re.IGNORECASE):
        if "gene_id" in attributes:
            attributes["ID"] = attributes.pop("gene_id")
        return
    if _GTF_MRNA_FLAG.search(feature):
        record.feature = "mRNA"
        parent_hit = False
        for key in ("gene_id", "geneID", "gene_name"):
            if parent_hit or key not in attributes:
                continue
            values = attributes.pop(key)
            if "Parent" in attributes:
                for value in values:
                    _add_unique(attributes["Parent"], value)
            else:
                attributes["Parent"] = values
            parent_hit = True
        if "transcript_id" in attributes:
            attributes["ID"] = attributes.pop("transcript_id")
        return
    if not (
        _GTF_EXON_FLAG.search(feature)
        or _GTF_CDS_FLAG.search(feature)
        or _GTF_UTR_FLAG.search(feature)
        or _GTF_START_CODON_FLAG.search(feature)
        or _GTF_STOP_CODON_FLAG.search(feature)
    ):
        return
    if "transcript_id" in attributes:
        attributes["Parent"] = attributes.pop("transcript_id")
        return
    if _GTF_EXON_FLAG.search(feature):
        if "transcriptId" in attributes:
            attributes["Parent"] = attributes.pop("transcriptId")
        return
    if _GTF_CDS_FLAG.search(feature):
        if "proteinId" in attributes:
            attributes["Parent"] = attributes.pop("proteinId")
        return
    if (
        _GTF_START_CODON_FLAG.search(feature)
        or _GTF_STOP_CODON_FLAG.search(feature)
    ):
        if "transcriptId" in attributes:
            attributes["Parent"] = attributes.pop("transcriptId")
        elif "proteinId" in attributes:
            attributes["Parent"] = attributes.pop("proteinId")
        elif "name" in attributes:
            values = attributes.pop("name")
            if "Parent" in attributes:
                for value in values:
                    _add_unique(attributes["Parent"], value)
            else:
                attributes["Parent"] = values


def _convert_if_gtf(record, gxf_type):
    if gxf_type == GTF:
        _gtf2gff(record)


# ---------------------------------------------------------------------------
# Position sorting (GXFSort.sortByPos / ExternalSort with a single block).
# ---------------------------------------------------------------------------


def _position_key(line):
    if line.startswith("#"):
        return (0, "", 0, 0)
    columns = _java_split(line, "\t")
    return (1, columns[0], int(columns[3]), -int(columns[4]))


def _sort_by_pos_lines(lines):
    # Collections.sort is stable and the external sort runs as one block for
    # any realistic input, so a stable Python sort is equivalent.
    return sorted(lines, key=_position_key)


def _sort_by_pos(in_path, out_path):
    with open(in_path, "r", encoding="utf-8", errors="replace") as handle:
        lines = handle.read().splitlines()
    lines = _sort_by_pos_lines(lines)
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        for line in lines:
            handle.write(line + "\n")


def _sort_gxf(in_path, out_path):
    """GXFFix.sortGXF: strip comments, normalise start/end, sort by position."""
    lines = []
    with open(in_path, "r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.endswith("\r"):
                line = line[:-1]
            if re.fullmatch(r"\s*", line) or line.startswith("#"):
                if not line.startswith("##FASTA"):
                    continue
                break
            columns = _java_split(line, "\t")
            if len(columns) < 4:
                raise ValueError("Invalid Line:" + line)
            if int(columns[3]) > int(columns[4]):
                columns[3], columns[4] = columns[4], columns[3]
            lines.append("\t".join(columns))
    lines = _sort_by_pos_lines(lines)
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        for line in lines:
            handle.write(line + "\n")


# ---------------------------------------------------------------------------
# Stage 1: checkCirculizedAndDuplicated_Id_Parent.
# ---------------------------------------------------------------------------


def _check_circulized_and_duplicated_id_parent(in_path, out_path):
    records, gxf_type = _load(in_path)
    seen_transcript_ids = set()
    duplicated = []
    circular = []
    for record in records:
        _convert_if_gtf(record, gxf_type)
        if not _MRNA_FLAG.search(record.feature):
            continue
        if "ID" not in record.attributes:
            raise ValueError(
                "No ID Attr for mRNA:[" + record.original + "]"
            )
        current_id = _first(record.attributes, "ID")
        if current_id in seen_transcript_ids:
            duplicated.append(
                "Duplicated Transcript ID:[" + record.original + "]"
            )
        seen_transcript_ids.add(current_id)
        current_parent = _first(record.attributes, "Parent")
        if current_id == current_parent:
            circular.append(
                "Circulized ID and Parent Record:[" + record.original + "]"
            )
            circular.append("Auto Modify Gene ID to " + current_parent + ".gene")
            record.attributes["Parent"] = [current_parent + ".gene"]
    writer = _Gff3Writer(out_path)
    try:
        for record in records:
            writer.write(record)
    finally:
        writer.close()
    if duplicated:
        raise ValueError(
            "\n============================================\n"
            + "\n".join(duplicated)
            + "\n=======================================\n"
        )


# ---------------------------------------------------------------------------
# Stage 2: fixRepeatedIdPrefix.
# ---------------------------------------------------------------------------


def _fix_repeated_id_prefix(in_path, out_path):
    records, gxf_type = _load(in_path)
    values = []
    for record in records:
        _convert_if_gtf(record, gxf_type)
        for key in ("ID", "Parent"):
            for value in record.attributes.get(key, []):
                if value and (":" in value or "|" in value):
                    values.append(value)
    if not values:
        shutil.copyfile(in_path, out_path)
        return

    total = len(values)
    min_count = int(math.ceil(_REPEATED_ID_PREFIX_THRESHOLD * total))
    candidate_counts = {}
    candidate_order = _JavaHashSetOrder()
    for value in values:
        segments = _java_split(value, "|")
        index = -1
        for position, segment in enumerate(segments):
            if ":" in segment:
                index = position
                break
        if index < 1:
            continue
        candidate = "|" + "|".join(segments[1:index + 1]) + "|"
        if candidate not in candidate_counts:
            candidate_counts[candidate] = 0
            candidate_order.add(candidate)
        candidate_counts[candidate] += 1

    repeated_substring = None
    repeated_length = 0
    # TBtools iterates candidateCount.keySet() (a HashMap), not insertion order.
    for candidate in candidate_order.iteration_order():
        count = sum(1 for value in values if candidate in value)
        if count < min_count:
            continue
        if len(candidate) <= repeated_length:
            continue
        repeated_substring = candidate
        repeated_length = len(candidate)

    if not repeated_substring:
        shutil.copyfile(in_path, out_path)
        return

    old_to_new = {}
    distinct_values = []
    seen = set()
    for value in values:
        if value in seen:
            continue
        seen.add(value)
        distinct_values.append(value)
    for value in distinct_values:
        if repeated_substring not in value:
            continue
        index = value.index(repeated_substring)
        old_to_new[value] = value[index + repeated_length:]

    writer = _Gff3Writer(out_path)
    try:
        for record in records:
            attributes = record.attributes
            for key in _REPEATED_ID_ATTR_KEYS:
                if key not in attributes:
                    continue
                modified = []
                for value in attributes[key]:
                    _add_unique(modified, old_to_new.get(value, value))
                attributes[key] = modified
            writer.write(record)
    finally:
        writer.close()


# ---------------------------------------------------------------------------
# Stage 3: checkUsageOfGeneFeature.
# ---------------------------------------------------------------------------


def _check_usage_of_gene_feature(in_path, out_path):
    has_mrna = False
    with open(in_path, "r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.endswith("\r"):
                line = line[:-1]
            columns = _java_split(line, "\t")
            if len(columns) > 8 and columns[2] == "mRNA":
                has_mrna = True
    if has_mrna:
        shutil.copyfile(in_path, out_path)
        return False
    with open(in_path, "r", encoding="utf-8", errors="replace") as handle:
        lines = handle.read().splitlines()
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        for line in lines:
            columns = _java_split(line, "\t")
            if len(columns) > 8 and columns[2] == "gene":
                continue
            handle.write("\t".join(columns) + "\n")
    return True


# ---------------------------------------------------------------------------
# Stage 4: RecallmRNAFeature.recall.
# ---------------------------------------------------------------------------


def _recall_mrna(in_path, out_path):
    records, gxf_type = _load(in_path)
    recall_mrna = {}
    existing_mrna_ids = set()
    writer = _Gff3Writer(out_path)
    try:
        for record in records:
            chr_id = record.chr
            start_text = record.start
            end_text = record.end
            start = int(start_text)
            end = int(end_text)
            _convert_if_gtf(record, gxf_type)
            if not _RECALL_EXON_FLAG.search(record.feature):
                if "ID" not in record.attributes:
                    raise ValueError(
                        "No ID attribute for feature: " + record.original
                    )
                existing_mrna_ids.update(record.attributes["ID"])
            else:
                attributes = record.attributes
                if "Parent" not in attributes:
                    if "ID" not in attributes:
                        raise ValueError(
                            "No ID attribute for feature: " + record.original
                        )
                    attributes["Parent"] = [
                        value + "-mRNA" for value in attributes["ID"]
                    ]
                mrna_id = _first(attributes, "Parent")
                if mrna_id in recall_mrna:
                    mrna = recall_mrna[mrna_id]
                    if int(mrna.start) > start:
                        mrna.start = start_text
                    if int(mrna.end) < end:
                        mrna.end = end_text
                else:
                    mrna = GxfRecord()
                    mrna.chr = chr_id
                    mrna.start = start_text
                    mrna.end = end_text
                    mrna.feature = "mRNA"
                    mrna.source = "Recall"
                    mrna.strand = record.strand
                    mrna.score = "."
                    mrna.phase = "."
                    mrna_attributes = {}
                    for key, attr_values in attributes.items():
                        mrna_attributes[key] = list(attr_values)
                    mrna_attributes.pop("Parent", None)
                    if "gene_id" in mrna_attributes:
                        # TBtools aliases Parent to the gene_id value set, so a
                        # following gene_name merge also extends gene_id.
                        mrna_attributes["Parent"] = mrna_attributes["gene_id"]
                    if "gene_name" in mrna_attributes:
                        if "Parent" in mrna_attributes:
                            for value in mrna_attributes["gene_name"]:
                                _add_unique(mrna_attributes["Parent"], value)
                        else:
                            mrna_attributes["Parent"] = mrna_attributes[
                                "gene_name"
                            ]
                    mrna_attributes["ID"] = [mrna_id]
                    mrna.attributes = mrna_attributes
                    recall_mrna[mrna_id] = mrna
            writer.write(record)
        for mrna_id, mrna in recall_mrna.items():
            if mrna_id in existing_mrna_ids:
                continue
            writer.write(mrna)
    finally:
        writer.close()


# ---------------------------------------------------------------------------
# Stage 5: fixedUTR.
# ---------------------------------------------------------------------------


def _fixed_utr(in_path, out_path):
    sorted_path = out_path + ".sorted"
    _sort_gxf(in_path, sorted_path)
    records, gxf_type = _load(sorted_path)

    mrna_ranges = {}
    cds_ranges = {}
    exon_ranges = {}
    contain_utr = []
    contain_utr_set = set()

    for record in records:
        _convert_if_gtf(record, gxf_type)
        attributes = record.attributes
        if _MRNA_FLAG.search(record.feature):
            if "ID" not in attributes:
                raise ValueError(
                    "No ID Attr for mRNA:[" + record.original + "]"
                )
            current_id = _first(attributes, "ID")
            if current_id not in mrna_ranges:
                mrna_ranges[current_id] = [float("inf"), float("-inf")]
            if mrna_ranges[current_id][0] > int(record.start):
                mrna_ranges[current_id][0] = int(record.start)
            if mrna_ranges[current_id][1] < int(record.end):
                mrna_ranges[current_id][1] = int(record.end)
        if _CDS_FLAG.search(record.feature):
            if "Parent" not in attributes:
                raise ValueError(
                    "No Parent Attr for mRNA:[" + record.original + "]"
                )
            current_id = _first(attributes, "Parent")
            if current_id not in cds_ranges:
                cds_ranges[current_id] = [float("inf"), float("-inf")]
            if cds_ranges[current_id][0] > int(record.start):
                cds_ranges[current_id][0] = int(record.start)
            if cds_ranges[current_id][1] < int(record.end):
                cds_ranges[current_id][1] = int(record.end)
        if _EXON_FLAG.search(record.feature):
            if "Parent" not in attributes:
                raise ValueError(
                    "No Parent Attr for mRNA:[" + record.original + "]"
                )
            current_id = _first(attributes, "Parent")
            if current_id not in exon_ranges:
                exon_ranges[current_id] = [float("inf"), float("-inf")]
            if exon_ranges[current_id][0] > int(record.start):
                exon_ranges[current_id][0] = int(record.start)
            if exon_ranges[current_id][1] < int(record.end):
                exon_ranges[current_id][1] = int(record.end)
        if not _UTR_FLAG.search(record.feature):
            continue
        if "Parent" not in attributes:
            raise ValueError("No Parent Attr for mRNA:[" + record.original + "]")
        current_id = _first(attributes, "Parent")
        contain_utr.append(current_id)
        contain_utr_set.add(current_id)

    writer = _Gff3Writer(out_path)
    try:
        for record in records:
            attributes = record.attributes
            writer.write(record)
            if (
                _MRNA_FLAG.search(record.feature)
                and "ID" in attributes
                and _first(attributes, "ID") not in contain_utr_set
                and _first(attributes, "ID") not in exon_ranges
                and _first(attributes, "ID") in mrna_ranges
                and _first(attributes, "ID") in cds_ranges
            ):
                current_id = _first(attributes, "ID")
                mrna_range = mrna_ranges[current_id]
                cds_range = cds_ranges[current_id]
                if cds_range[0] <= cds_range[1]:
                    mrna_min, mrna_max = int(mrna_range[0]), int(mrna_range[1])
                    cds_min, cds_max = int(cds_range[0]), int(cds_range[1])
                    plus_strand = record.strand == "+"
                    parent_attributes = {"Parent": [current_id]}
                    if mrna_min < cds_min:
                        writer.write(_fork_record(
                            record.chr, mrna_min, cds_min - 1,
                            "five_prime_UTR" if plus_strand
                            else "three_prime_UTR",
                            "TBtools", record.strand, record.score,
                            record.phase, dict(parent_attributes),
                        ))
                    if mrna_max > cds_max:
                        writer.write(_fork_record(
                            record.chr, cds_max + 1, mrna_max,
                            "three_prime_UTR" if plus_strand
                            else "five_prime_UTR",
                            "TBtools", record.strand, record.score,
                            record.phase, dict(parent_attributes),
                        ))
            if _EXON_FLAG.search(record.feature):
                if "Parent" not in attributes:
                    raise ValueError(
                        "No Parent Attr for mRNA:[" + record.original + "]"
                    )
                current_id = _first(attributes, "Parent")
                if current_id in contain_utr_set:
                    continue
                exon_start = int(record.start)
                exon_end = int(record.end)
                if current_id not in cds_ranges:
                    continue
                cds_range = [int(value) for value in cds_ranges[current_id]]
                if exon_start >= cds_range[0] and exon_end <= cds_range[1]:
                    continue
                if exon_end <= cds_range[0]:
                    if exon_end == cds_range[0]:
                        fork_end = cds_range[0] - 1
                    else:
                        fork_end = record.end
                    writer.write(_fork_record(
                        record.chr, record.start, fork_end,
                        "five_prime_UTR" if record.strand == "+"
                        else "three_prime_UTR",
                        "TBtools", record.strand, record.score, record.phase,
                        {"Parent": list(attributes["Parent"])},
                    ))
                    continue
                if exon_start >= cds_range[1]:
                    if exon_start == cds_range[1]:
                        fork_start = cds_range[1] + 1
                    else:
                        fork_start = record.start
                    writer.write(_fork_record(
                        record.chr, fork_start, record.end,
                        "three_prime_UTR" if record.strand == "+"
                        else "five_prime_UTR",
                        "TBtools", record.strand, record.score, record.phase,
                        {"Parent": list(attributes["Parent"])},
                    ))
                    continue
                dispart = False
                if exon_start < cds_range[0]:
                    dispart = True
                    writer.write(_fork_record(
                        record.chr, record.start, cds_range[0] - 1,
                        "five_prime_UTR" if record.strand == "+"
                        else "three_prime_UTR",
                        "TBtools", record.strand, record.score, record.phase,
                        {"Parent": list(attributes["Parent"])},
                    ))
                if exon_end > cds_range[1]:
                    dispart = True
                    writer.write(_fork_record(
                        record.chr, cds_range[1] + 1, record.end,
                        "three_prime_UTR" if record.strand == "+"
                        else "five_prime_UTR",
                        "TBtools", record.strand, record.score, record.phase,
                        {"Parent": list(attributes["Parent"])},
                    ))
                if dispart:
                    continue
                raise ValueError(
                    "Out of range, contact CJ to check this file... "
                    "ccj0410@gmail.com."
                )
            if not _MRNA_FLAG.search(record.feature):
                continue
            if "ID" not in attributes:
                raise ValueError(
                    "No ID Attr for mRNA:[" + record.original + "]"
                )
            current_id = _first(attributes, "ID")
            if (
                current_id in contain_utr_set
                or current_id in exon_ranges
                or current_id not in cds_ranges
            ):
                continue
            cds_range = [int(value) for value in cds_ranges[current_id]]
            cds_start = int(record.start)
            cds_end = int(record.end)
            if cds_start >= cds_range[0] and cds_end <= cds_range[1]:
                continue
            if cds_start > cds_range[0]:
                writer.write(_fork_record(
                    record.chr, cds_range[0], cds_start - 1,
                    "five_prime_UTR" if record.strand == "+"
                    else "three_prime_UTR",
                    "TBtools", record.strand, record.score, record.phase,
                    {"Parent": list(attributes["ID"])},
                ))
            if cds_end >= cds_range[1]:
                continue
            writer.write(_fork_record(
                record.chr, cds_end + 1, cds_range[1],
                "three_prime_UTR" if record.strand == "+"
                else "five_prime_UTR",
                "TBtools", record.strand, record.score, record.phase,
                {"Parent": list(attributes["ID"])},
            ))
    finally:
        writer.close()


# ---------------------------------------------------------------------------
# Stage 6: fixedExon.
# ---------------------------------------------------------------------------


def _is_range_covered(existing, expected):
    if not existing:
        return False
    for exon in existing:
        if exon[0] <= expected[0] and exon[1] >= expected[1]:
            return True
    return False


def _fixed_exon(in_path, out_path):
    sorted_path = out_path + ".sorted"
    _sort_gxf(in_path, sorted_path)
    records, gxf_type = _load(sorted_path)

    existing_exon_ranges = {}
    exon_range_arr = {}
    for record in records:
        _convert_if_gtf(record, gxf_type)
        attributes = record.attributes
        if _EXON_FLAG.search(record.feature):
            if "Parent" not in attributes:
                continue
            exon_start = int(record.start)
            exon_end = int(record.end)
            for mrna_id in attributes["Parent"]:
                existing_exon_ranges.setdefault(mrna_id, []).append(
                    [exon_start, exon_end]
                )
            continue
        if not (
            _CDS_FLAG.search(record.feature)
            or _UTR_FLAG.search(record.feature)
        ):
            continue
        exon_start = int(record.start)
        exon_end = int(record.end)
        if "Parent" not in attributes:
            raise ValueError("No Parent Attr for mRNA:[" + record.original + "]")
        mrna_id = _first(attributes, "Parent")
        exon_range_arr.setdefault(mrna_id, []).append(
            [exon_start, exon_end]
        )

    writer = _Gff3Writer(out_path)
    try:
        for record in records:
            attributes = record.attributes
            writer.write(record)
            if not _MRNA_FLAG.search(record.feature):
                continue
            if "ID" not in attributes:
                continue
            mrna_id = _first(attributes, "ID")
            current_arr = exon_range_arr.get(mrna_id)
            if current_arr is None:
                continue
            current_arr.sort(key=lambda item: item[0])
            merged = [current_arr[0]]
            for index in range(1, len(current_arr)):
                current_range = current_arr[index]
                if merged[-1][1] + 1 >= current_range[0]:
                    merged[-1][1] = current_range[1]
                    continue
                merged.append(current_range)
            existing = existing_exon_ranges.get(mrna_id)
            for expected in merged:
                if _is_range_covered(existing, expected):
                    continue
                writer.write(_fork_record(
                    record.chr, expected[0], expected[1], "exon", "TBtools",
                    record.strand, ".", ".", {"Parent": [mrna_id]},
                ))
    finally:
        writer.close()


# ---------------------------------------------------------------------------
# Stage 7: fixedGene.
# ---------------------------------------------------------------------------


def _fixed_gene(in_path, out_path):
    sorted_path = out_path + ".sorted"
    _sort_gxf(in_path, sorted_path)
    sorted_records, gxf_type = _load(sorted_path)

    contain_genes = set()
    gene_range_map = {}
    for record in sorted_records:
        _convert_if_gtf(record, gxf_type)
        attributes = record.attributes
        if _GENE_FLAG.search(record.feature):
            if "ID" not in attributes:
                continue
            contain_genes.update(attributes["ID"])
            continue
        if not _MRNA_FLAG.search(record.feature):
            continue
        mrna_start = int(record.start)
        mrna_end = int(record.end)
        if "Parent" in attributes:
            gene_id = _first(attributes, "Parent")
        elif "geneID" in attributes:
            gene_id = _first(attributes, "geneID")
        else:
            gene_id = _first(attributes, "ID") + ".gene"
        if gene_id not in gene_range_map:
            gene_range_map[gene_id] = [
                float("inf"), float("-inf")
            ]
        if gene_range_map[gene_id][0] > mrna_start:
            gene_range_map[gene_id][0] = mrna_start
        if gene_range_map[gene_id][1] < mrna_end:
            gene_range_map[gene_id][1] = mrna_end

    records, gxf_type = _load(in_path)
    writer = _Gff3Writer(out_path)
    try:
        for record in records:
            _convert_if_gtf(record, gxf_type)
            attributes = record.attributes
            if not _MRNA_FLAG.search(record.feature):
                writer.write(record)
                continue
            if "Parent" in attributes:
                gene_id = _first(attributes, "Parent")
            elif "geneID" in attributes:
                gene_id = _first(attributes, "geneID")
            else:
                gene_id = _first(attributes, "ID") + ".gene"
                attributes["Parent"] = [gene_id]
            if gene_id in contain_genes:
                writer.write(record)
                continue
            gene_range = gene_range_map.get(gene_id)
            if gene_range is None:
                raise ValueError(
                    "No range recorded for gene: " + gene_id
                )
            writer.write(_fork_record(
                record.chr, int(gene_range[0]), int(gene_range[1]), "gene",
                "TBtools", record.strand, ".", ".", {"ID": [gene_id]},
            ))
            contain_genes.add(gene_id)
            writer.write(record)
    finally:
        writer.close()


# ---------------------------------------------------------------------------
# Stage 8: fixedDuplicatedIDs.
# ---------------------------------------------------------------------------


def _fixed_duplicated_ids(in_path, out_path):
    records, gxf_type = _load(in_path)
    duplicated_id_count = {}
    for record in records:
        _convert_if_gtf(record, gxf_type)
        attributes = record.attributes
        if not (
            _CDS_FLAG.search(record.feature)
            or _EXON_FLAG.search(record.feature)
            or _UTR_FLAG.search(record.feature)
        ):
            continue
        if "ID" not in attributes:
            continue
        for current_id in attributes["ID"]:
            duplicated_id_count[current_id] = (
                duplicated_id_count.get(current_id, 0) + 1
            )
    if not duplicated_id_count:
        shutil.copyfile(in_path, out_path)
        return

    unique_count = 1
    writer = _Gff3Writer(out_path)
    try:
        for record in records:
            attributes = record.attributes
            if (
                (
                    _CDS_FLAG.search(record.feature)
                    or _EXON_FLAG.search(record.feature)
                    or _UTR_FLAG.search(record.feature)
                )
                and "ID" in attributes
            ):
                is_duplicated = any(
                    duplicated_id_count.get(current_id, 0) > 1
                    for current_id in attributes["ID"]
                )
                if is_duplicated:
                    deduplicated = []
                    for current_id in attributes["ID"]:
                        _add_unique(
                            deduplicated,
                            current_id + ".u" + str(unique_count),
                        )
                        unique_count += 1
                    attributes["ID"] = deduplicated
            writer.write(record)
    finally:
        writer.close()


# ---------------------------------------------------------------------------
# Stage 9: dangling mRNA detection and split.
# ---------------------------------------------------------------------------


def _check_dangling_mrna(in_path):
    records, gxf_type = _load(in_path)
    mrna_ids = set()
    exon_parents = set()
    for record in records:
        _convert_if_gtf(record, gxf_type)
        attributes = record.attributes
        if _MRNA_FLAG.search(record.feature):
            if "ID" not in attributes:
                raise ValueError(
                    "No ID Attr for mRNA:[" + record.original + "]"
                )
            mrna_ids.add(_first(attributes, "ID"))
            continue
        if not (
            _EXON_FLAG.search(record.feature)
            or _CDS_FLAG.search(record.feature)
            or _UTR_FLAG.search(record.feature)
        ):
            continue
        if "Parent" not in attributes:
            continue
        exon_parents.add(_first(attributes, "Parent"))
    return mrna_ids - exon_parents


def _split_dangling_mrna(in_path, normal_path, dangling_path, dangling_ids):
    records, gxf_type = _load(in_path)
    parent_genes = set()
    for record in records:
        _convert_if_gtf(record, gxf_type)
        attributes = record.attributes
        if not _MRNA_FLAG.search(record.feature):
            continue
        if "ID" not in attributes or "Parent" not in attributes:
            continue
        if _first(attributes, "ID") in dangling_ids:
            parent_genes.add(_first(attributes, "Parent"))

    normal_writer = _Gff3Writer(normal_path)
    dangling_writer = _Gff3Writer(dangling_path)
    try:
        for record in records:
            attributes = record.attributes
            is_dangling = False
            if _MRNA_FLAG.search(record.feature):
                if (
                    "ID" in attributes
                    and _first(attributes, "ID") in dangling_ids
                ):
                    is_dangling = True
            elif _GENE_FLAG.search(record.feature):
                if (
                    "ID" in attributes
                    and _first(attributes, "ID") in parent_genes
                ):
                    is_dangling = True
            elif (
                "Parent" in attributes
                and _first(attributes, "Parent") in dangling_ids
            ):
                is_dangling = True
            if is_dangling:
                dangling_writer.write(record)
            else:
                normal_writer.write(record)
    finally:
        normal_writer.close()
        dangling_writer.close()


# ---------------------------------------------------------------------------
# Stage 10: GffCdsPhaseProcessor (5-argument constructor, null report).
# ---------------------------------------------------------------------------


class _CdsFeature:
    __slots__ = ("transcript_id", "chr", "start", "end", "strand", "phase",
                 "cds_id")

    def __init__(self, transcript_id, chr_id, start, end, strand, phase,
                 cds_id):
        self.transcript_id = transcript_id
        self.chr = chr_id
        self.start = start
        self.end = end
        self.strand = strand
        self.phase = phase
        self.cds_id = cds_id

    def length(self):
        return self.end - self.start + 1


class _TranscriptModel:
    __slots__ = ("transcript_id", "strand", "cds_features")

    def __init__(self, transcript_id, strand):
        self.transcript_id = transcript_id
        self.strand = strand
        self.cds_features = []

    def total_cds_length(self):
        return sum(feature.length() for feature in self.cds_features)

    def ordered_cds(self):
        if self.strand == "+":
            return sorted(self.cds_features, key=lambda item: item.start)
        return sorted(self.cds_features, key=lambda item: -item.end)


def _parse_strand(value):
    if value and value[0] in ("+", "-"):
        return value[0]
    return "+"


def _parse_phase(value):
    if value is None or value == "." or not value.strip():
        return -1
    try:
        phase = int(value.strip())
    except ValueError:
        return -1
    if phase < 0 or phase > 2:
        return -1
    return phase


def _extract_record_id(record):
    values = record.attributes.get("ID")
    return values[0] if values else None


def _extract_parent_id(record):
    values = record.attributes.get("Parent")
    return values[0] if values else None


def _cds_id(record):
    value = _extract_record_id(record)
    if value is not None:
        return value
    return record.chr + ":" + record.start + "-" + record.end


def _associated_transcript(record):
    feature = record.feature
    if feature in ("mRNA", "transcript"):
        return _extract_record_id(record)
    if feature in _PHASE_ASSOCIATED_CDS:
        return _extract_parent_id(record)
    return None


def _expected_phases(ordered_cds):
    phases = []
    cumulative = 0
    for index, cds in enumerate(ordered_cds):
        if index == 0:
            phases.append(0)
        else:
            remainder = cumulative % 3
            phases.append(0 if remainder == 0 else 3 - remainder)
        cumulative += cds.length()
    return phases


def _validate_transcript(transcript):
    if not transcript.cds_features:
        return ("INVALID_LENGTH", [])
    total = transcript.total_cds_length()
    if total % 3 != 0:
        return ("INVALID_LENGTH", [])
    ordered = transcript.ordered_cds()
    expected = _expected_phases(ordered)
    has_errors = False
    for cds, wanted in zip(ordered, expected):
        if cds.phase == -1 or cds.phase != wanted:
            has_errors = True
    if has_errors:
        for cds, wanted in zip(ordered, expected):
            cds.phase = wanted
        return ("CORRECTED", [])
    return ("VALID", [])


def _phase_process(in_path, main_path, corrected_path, problematic_path):
    records, gxf_type = _load(in_path)

    transcripts = {}
    gene_to_transcripts = {}
    for record in records:
        _convert_if_gtf(record, gxf_type)
        if record.feature == "CDS":
            parent_id = _extract_parent_id(record)
            if parent_id is None:
                continue
            transcript = transcripts.get(parent_id)
            if transcript is None:
                transcript = _TranscriptModel(
                    parent_id, _parse_strand(record.strand)
                )
                transcripts[parent_id] = transcript
            strand = _parse_strand(record.strand)
            if strand != transcript.strand:
                raise ValueError(
                    "CDS feature strand does not match transcript strand: "
                    + strand + " vs " + transcript.strand
                )
            transcript.cds_features.append(_CdsFeature(
                parent_id, record.chr, int(record.start), int(record.end),
                strand, _parse_phase(record.phase), _cds_id(record),
            ))
            continue
        if record.feature in ("mRNA", "transcript"):
            transcript_id = _extract_record_id(record)
            gene_id = _extract_parent_id(record)
            if transcript_id is None or gene_id is None:
                continue
            gene_to_transcripts.setdefault(gene_id, []).append(transcript_id)

    validation_results = {}
    for transcript_id, transcript in transcripts.items():
        status, _ = _validate_transcript(transcript)
        validation_results[transcript_id] = status

    genes_with_corrected_child = set()
    genes_with_problematic_child = set()
    for gene_id, transcript_ids in gene_to_transcripts.items():
        for transcript_id in transcript_ids:
            status = validation_results.get(transcript_id)
            if status is None:
                continue
            if status == "CORRECTED":
                genes_with_corrected_child.add(gene_id)
            if status in ("INVALID_LENGTH", "UNCORRECTABLE"):
                genes_with_problematic_child.add(gene_id)

    main_writer = _GxfWriter(main_path, gxf_type)
    corrected_writer = _GxfWriter(corrected_path, gxf_type)
    problematic_writer = _GxfWriter(problematic_path, gxf_type)
    main_count = 0
    corrected_count = 0
    problematic_count = 0
    try:
        for record in records:
            transcript_id = _associated_transcript(record)
            gene_id = (
                _extract_record_id(record)
                if record.feature == "gene" else None
            )
            status = (
                validation_results.get(transcript_id)
                if transcript_id is not None else None
            )
            if (
                record.feature == "CDS"
                and status == "CORRECTED"
            ):
                transcript = transcripts.get(transcript_id)
                if transcript is not None:
                    cds_id = _cds_id(record)
                    for feature in transcript.ordered_cds():
                        if feature.cds_id != cds_id:
                            continue
                        record.phase = str(feature.phase)
                        break
            main_writer.write(record)
            main_count += 1
            if (
                (transcript_id is not None and status == "CORRECTED")
                or (gene_id is not None
                    and gene_id in genes_with_corrected_child)
            ):
                corrected_writer.write(record)
                corrected_count += 1
            if (
                (transcript_id is not None
                 and status in ("INVALID_LENGTH", "UNCORRECTABLE"))
                or (gene_id is not None
                    and gene_id in genes_with_problematic_child)
            ):
                problematic_writer.write(record)
                problematic_count += 1
    finally:
        main_writer.close()
        corrected_writer.close()
        problematic_writer.close()
    return main_count, corrected_count, problematic_count


# ---------------------------------------------------------------------------
# Stage 11: GXFSort.sortByPretty.
# ---------------------------------------------------------------------------


def _parse_gff3_line(line):
    columns = _java_split(line, "\t")
    attributes = (
        parse_gff3_attributes(columns[8]) if len(columns) >= 9 else {}
    )
    return _make_record(columns, attributes, line), columns


def _write_pretty_block(block_lines, writer):
    tree = {}
    node2info = {}
    fake_count = 0
    for line in block_lines:
        record, columns = _parse_gff3_line(line)
        attributes = record.attributes
        if "Parent" not in attributes:
            parent_name = "Root"
        else:
            parent_name = attributes["Parent"][0]
        if "ID" not in attributes or attributes["ID"][0] == "null":
            child_name = "Node." + str(fake_count)
            fake_count += 1
        else:
            child_name = attributes["ID"][0]
        children = tree.setdefault(parent_name, [])
        if child_name not in children:
            children.append(child_name)
        node2info[child_name] = line

    all_children = set()
    for children in tree.values():
        all_children.update(children)
    basal_nodes = [
        node for node in _java_hashset_order(list(tree.keys()))
        if node not in all_children
    ]

    def emit(node):
        if node == "Root":
            for child in tree.get(node, []):
                writer.write(node2info[child] + "\n")
                emit(child)
            return
        if node not in node2info:
            for child in tree.get(node, []):
                writer.write(node2info[child] + "\n")
                emit(child)
            return
        for child in tree.get(node, []):
            writer.write(node2info[child] + "\n")
            if tree.get(child):
                emit(child)

    for node in basal_nodes:
        emit(node)


def _sort_by_pretty(in_path, out_path):
    pos_sorted = out_path + ".posSorted"
    _sort_by_pos(in_path, pos_sorted)
    try:
        records, gxf_type = _load(pos_sorted)
        handle = open(out_path, "w", encoding="utf-8", newline="\n")
        handle.write("##gff-version 3\n")
        pre_chr = ""
        current_start_range = float("inf")
        current_end_range = float("-inf")
        block = []

        def flush():
            if block:
                _write_pretty_block(block, handle)
                del block[:]

        try:
            for record in records:
                _convert_if_gtf(record, gxf_type)
                start = int(record.start)
                end = int(record.end)
                if (
                    abs(start - end) > 1000000
                    and not _SORT_GROUP_FLAG.search(record.feature)
                ):
                    handle.write(record.original + "\n")
                    continue
                if pre_chr != record.chr and block:
                    flush()
                    current_start_range = start
                    current_end_range = end
                elif current_end_range < start:
                    flush()
                    current_start_range = start
                    current_end_range = end
                else:
                    if current_start_range > start:
                        current_start_range = start
                    if current_end_range < end:
                        current_end_range = end
                pre_chr = record.chr
                block.append(record.original)
            flush()
        finally:
            handle.close()
    finally:
        if os.path.exists(pos_sorted):
            os.remove(pos_sorted)


# ---------------------------------------------------------------------------
# Public API.
# ---------------------------------------------------------------------------


def _replace_suffix(name, replacement):
    return re.sub(
        r"\.(gff3|gtf|gff)$",
        lambda match: replacement + "." + match.group(1),
        name,
        count=1,
    )


def _default_dangling_path(out_path):
    directory, name = os.path.split(out_path)
    if re.search(r"\.(gff3|gtf|gff)$", name):
        new_name = re.sub(
            r"\.(gff3|gtf|gff)$",
            lambda match: ".dangling." + match.group(1),
            name,
            count=1,
        )
    else:
        new_name = name + ".dangling.gff3"
    return os.path.join(directory, new_name)


def fix_gxf(in_path, out_path, dangling_path=None, fix_repeated_id_prefix=True,
            log=None):
    """Port of TBtools GXFFix.process().

    Writes the fixed GFF3 to out_path; writes dangling-mRNA records to
    dangling_path (default: out_path with suffix .dangling.gff3 only when
    dangling records exist) and returns a dict with counts/paths.
    """
    in_path = os.path.abspath(in_path)
    out_path = os.path.abspath(out_path)
    if not os.path.isfile(in_path):
        raise FileNotFoundError(in_path)
    out_dir = os.path.dirname(out_path) or "."
    if out_dir and not os.path.isdir(out_dir):
        os.makedirs(out_dir, exist_ok=True)

    if log is None:
        log = lambda message: None  # noqa: E731

    directory, out_name = os.path.split(out_path)
    corrected_path = os.path.join(
        directory,
        _replace_suffix(out_name, "_phase_corrected")
        if re.search(r"\.(gff3|gtf|gff)$", out_name)
        else out_name + "_phase_corrected.gff3",
    )
    problematic_path = os.path.join(
        directory,
        _replace_suffix(out_name, "_phase_problematic")
        if re.search(r"\.(gff3|gtf|gff)$", out_name)
        else out_name + "_phase_problematic.gff3",
    )
    if dangling_path is None:
        dangling_path = _default_dangling_path(out_path)
    else:
        dangling_path = os.path.abspath(dangling_path)

    temp_dir = tempfile.mkdtemp(prefix="TBtools", suffix=".gxfFix")
    try:
        sorted_path = os.path.join(temp_dir, "sorted.gff3")
        _sort_gxf(in_path, sorted_path)

        log("Check Circulized or Duplicated ID-Parent...")
        fixed_circulized_path = os.path.join(
            temp_dir, "fixedCirculizedID.gff3"
        )
        _check_circulized_and_duplicated_id_parent(
            sorted_path, fixed_circulized_path
        )

        input_for_gene_feature = fixed_circulized_path
        if fix_repeated_id_prefix:
            log("Check and Fix repeated ID prefix (e.g. colon/pipe-separated)...")
            id_prefix_path = os.path.join(temp_dir, "idPrefixFixed.gff3")
            _fix_repeated_id_prefix(fixed_circulized_path, id_prefix_path)
            input_for_gene_feature = id_prefix_path

        log("Check for Gene->mRNA Features...")
        remrna_path = os.path.join(temp_dir, "remRNAFixed.gff3")
        _check_usage_of_gene_feature(input_for_gene_feature, remrna_path)

        log("Check and Fix mRNA Features...")
        mrna_path = os.path.join(temp_dir, "mRNAFixed.gff3")
        _recall_mrna(remrna_path, mrna_path)

        log("Check and Fix UTR Features...")
        utr_path = os.path.join(temp_dir, "utrFixed.gff3")
        _fixed_utr(mrna_path, utr_path)

        log("Check and Fix exon Features...")
        exon_path = os.path.join(temp_dir, "exonFixed.gff3")
        _fixed_exon(utr_path, exon_path)

        log("Check and Fix gene Features...")
        gene_path = os.path.join(temp_dir, "geneFixed.gff3")
        _fixed_gene(exon_path, gene_path)

        log("Check and Fix Duplicated IDs of CDS and Exon...")
        deduplicated_path = os.path.join(temp_dir, "deDup.gff3")
        _fixed_duplicated_ids(gene_path, deduplicated_path)

        log("Check dangling mRNA features")
        dangling_ids = _check_dangling_mrna(deduplicated_path)
        dangling_written = False
        if dangling_ids:
            normal_path = os.path.join(temp_dir, "normal.gff3")
            _split_dangling_mrna(
                deduplicated_path, normal_path, dangling_path, dangling_ids
            )
            deduplicated_path = normal_path
            dangling_written = True
            log(
                "Found " + str(len(dangling_ids))
                + " dangling mRNA features. Separated to: "
                + os.path.basename(dangling_path)
            )

        log("Check and Fix CDS Phase...")
        phase_fixed_path = os.path.join(temp_dir, "phaseFixed.gff3")
        main_count, corrected_count, problematic_count = _phase_process(
            deduplicated_path, phase_fixed_path, corrected_path,
            problematic_path,
        )

        log("Sorting GFF3 File...")
        _sort_by_pretty(phase_fixed_path, out_path)
    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)

    return {
        "in_path": in_path,
        "out_path": out_path,
        "records": main_count,
        "dangling_path": dangling_path if dangling_written else None,
        "dangling_count": len(dangling_ids),
        "phase_corrected_path": corrected_path,
        "phase_corrected_records": corrected_count,
        "phase_problematic_path": problematic_path,
        "phase_problematic_records": problematic_count,
        "type": "GFF3",
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GxfFixController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.output_entry = self.builder.get_object("output_gxf_entry")
        self.output_btn = self.builder.get_object("output_gxf_btn")
        self.fix_prefix_check = self.builder.get_object("fix_prefix_check")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GXF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Fixed GFF3 File",
        )
        for entry, is_output in (
            (self.input_entry, False),
            (self.output_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, target, value, x, y, entry, is_output):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        if os.path.isdir(path) and not is_output:
            return False
        entry.set_text(path)
        return True

    def _on_run_clicked(self, btn):
        in_path = self.input_entry.get_text().strip()
        out_path = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFFix] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0] + ".fixed.gff3",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0] + ".fixed.gff3",
            )
        fix_prefix = self.fix_prefix_check.get_active()

        self._append_log(f"[GXFFix] Starting: {in_path} -> {out_path}")
        self._append_log(
            f"[GXFFix] Remove repeated ID prefix: {fix_prefix}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFFix] Error: {error}")
                self._set_result(f"# GXF Fix\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFFix] Finished: {stats['records']} record(s) written."
            )
            self._append_log(f"[GXFFix] Output: {stats['out_path']}")
            if stats["dangling_path"]:
                self._append_log(
                    f"[GXFFix] Dangling mRNAs ({stats['dangling_count']}): "
                    f"{stats['dangling_path']}"
                )
            self._append_log(
                f"[GXFFix] Phase extras: "
                f"{stats['phase_corrected_path']}, "
                f"{stats['phase_problematic_path']}"
            )
            self._set_result(
                "# GXF Fix\n"
                f"Input: {in_path}\n"
                f"Output (GFF3): {stats['out_path']}\n"
                f"Records: {stats['records']}\n"
                f"Remove repeated ID prefix: {fix_prefix}\n"
                f"Dangling mRNAs: {stats['dangling_count']}\n"
                f"Dangling output: {stats['dangling_path'] or '(none)'}\n"
                f"Phase-corrected records: {stats['phase_corrected_records']}\n"
                f"Phase-problematic records: {stats['phase_problematic_records']}\n"
                "\nExtra files:\n"
                f"  {stats['phase_corrected_path']}\n"
                f"  {stats['phase_problematic_path']}\n"
                + (f"  {stats['dangling_path']}\n" if stats["dangling_path"] else "")
            )

        self.run_in_background(
            lambda: fix_gxf(
                in_path, out_path, fix_repeated_id_prefix=fix_prefix,
                log=self._append_log,
            ),
            done,
        )

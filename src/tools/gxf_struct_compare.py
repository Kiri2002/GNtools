# gxf_struct_compare.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Plot-free Python port of TBtools' Struct. Anno. Compare. It mirrors
# biocjava.bioDoer.StructAnnoCompare.Core, StructAnnoCompareTables,
# StructAnnoCompareTrackExport and the run-name/validation logic of
# StructAnnoCompareService when generateVisualization is false. Only CSV/BED
# tables are produced (no jigplot figures).

import gzip
import math
import os
import re
from pathlib import Path


SYNTENIC_ATTRIBUTE_KEYS = [
    "exact",
    "gene_boundary_changed",
    "utr_added",
    "utr_lost",
    "utr_exon_added",
    "utr_exon_removed",
    "utr_refined",
    "coding_exon_gain",
    "coding_exon_loss",
    "exon_boundary_refined",
    "cds_change",
    "cds_boundary_refined",
    "isoform_change",
]

CHANGE_LOG_COLUMNS = [
    "before_gene",
    "after_gene",
    "seqid",
    "before_start",
    "before_end",
    "after_start",
    "after_end",
    "before_gene_start",
    "before_gene_end",
    "after_gene_start",
    "after_gene_end",
    "strand",
    "match_type",
    "change_subtype",
    "before_length",
    "after_length",
    "before_gene_length",
    "after_gene_length",
    "before_exons",
    "after_exons",
    "before_cds",
    "after_cds",
    "before_mrnas",
    "after_mrnas",
]

CURATION_CORE_COLUMNS = [
    "species_id",
    "Species",
    "total_before_genes",
    "total_after_genes",
    "changed_before_genes",
    "changed_before_pct",
    "changed_after_genes",
    "changed_after_pct",
    "new_loci_no_overlap",
    "deleted_loci_no_overlap",
    "split_events",
    "merge_events",
    "rep_transcript_pairs",
    "rep_structural_changed",
    "rep_structural_changed_pct",
    "rep_exon_changed",
    "rep_exon_changed_before_pct",
    "rep_exon_changed_after_pct",
    "rep_exon_count_changed",
    "rep_exon_boundary_changed_same_count",
    "rep_cds_count_changed",
    "rep_cds_boundary_changed_same_count",
]

CURATION_SUMMARY_COLUMNS = [
    "input_file_1",
    "input_file_2",
    "deleted_loci",
    "new_loci",
    "split_events",
    "merge_events",
    "exon_changes_in_file_1",
    "exon_changes_in_file_2",
]

CURATION_SUMMARY_COLUMN_INFO_COLUMNS = ["column", "description"]

_MATCH_TYPE_COLORS = {
    "syntenic": "65,105,225",
    "split": "245,133,24",
    "merge": "128,85,170",
    "complex": "214,39,40",
    "novel": "44,160,44",
    "deleted": "120,120,120",
    "unresolved_overlap_before": "150,95,50",
    "unresolved_overlap_after": "150,95,50",
}
_DEFAULT_COLOR = "80,80,80"

_KEEP_TYPES = {
    "gene",
    "mRNA",
    "transcript",
    "exon",
    "CDS",
    "five_prime_UTR",
    "three_prime_UTR",
}


# ---------------------------------------------------------------------------
# Java-compatible scalar formatting

def _java_double_str(value):
    """Return Double.toString(value) for the finite values this module emits."""
    value = float(value)
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "Infinity" if value > 0 else "-Infinity"
    if value == 0.0:
        return "-0.0" if math.copysign(1.0, value) < 0 else "0.0"
    sign = "-" if value < 0 else ""
    text = repr(abs(value))
    if "e" in text or "E" in text:
        mantissa, exponent_text = re.split("[eE]", text)
        exponent = int(exponent_text)
    else:
        mantissa, exponent = text, 0
    if "." in mantissa:
        integer_part, fraction_part = mantissa.split(".")
    else:
        integer_part, fraction_part = mantissa, ""
    digits = (integer_part + fraction_part).lstrip("0")
    exp10 = exponent - len(fraction_part)
    stripped = digits.rstrip("0")
    exp10 += len(digits) - len(stripped)
    digits = stripped or "0"
    count = len(digits)
    point = exp10 + count
    if -2 <= point <= 7:
        if point <= 0:
            body = "0." + "0" * (-point) + digits
        elif point >= count:
            body = digits + "0" * (point - count) + ".0"
        else:
            body = digits[:point] + "." + digits[point:]
        return sign + body
    tail = digits[1:] or "0"
    return sign + digits[0] + "." + tail + "E" + str(point - 1)


def _shortest_decimal_parts(value):
    """Return (sign, digits, exp10) for abs(value) = digits * 10**exp10."""
    text = repr(abs(float(value)))
    if "e" in text or "E" in text:
        mantissa, exponent_text = re.split("[eE]", text)
        exponent = int(exponent_text)
    else:
        mantissa, exponent = text, 0
    if "." in mantissa:
        integer_part, fraction_part = mantissa.split(".")
    else:
        integer_part, fraction_part = mantissa, ""
    digits = (integer_part + fraction_part).lstrip("0")
    exp10 = exponent - len(fraction_part)
    stripped = digits.rstrip("0")
    exp10 += len(digits) - len(stripped)
    return stripped or "0", exp10


def _java_fixed2(value):
    """Return String.format(Locale.ROOT, "%.2f", value).

    Java's Formatter rounds the shortest decimal representation of the double
    (round half up), not its exact binary expansion, so format the shortest
    digits the same way.
    """
    value = float(value)
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "Infinity" if value > 0 else "-Infinity"
    if value == 0.0:
        return "-0.00" if math.copysign(1.0, value) < 0 else "0.00"
    sign = "-" if value < 0 else ""
    digits, exp10 = _shortest_decimal_parts(value)
    exponent = exp10 + 2
    if exponent >= 0:
        cents = int(digits) * (10 ** exponent)
    else:
        shift = -exponent
        if shift > len(digits):
            cents = 0
        else:
            quotient = digits[:len(digits) - shift]
            cents = int(quotient) if quotient else 0
            if digits[len(digits) - shift] >= "5":
                cents += 1
    return sign + str(cents // 100) + "." + str(cents % 100).zfill(2)


def _value_str(value):
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return _java_double_str(value)
    return str(value)


def _csv_escape(value):
    if any(ch in value for ch in (",", '"', "\n", "\r")):
        return '"' + value.replace('"', '""') + '"'
    return value


def _write_csv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write(",".join(columns))
        handle.write("\n")
        for row in rows:
            handle.write(
                ",".join(_csv_escape(_value_str(row.get(column))) for column in columns)
            )
            handle.write("\n")


# ---------------------------------------------------------------------------
# GFF3 parsing and gene-model derivation (Core.parseGff3 / parseGff3ToModels)

class GffFeature:
    __slots__ = (
        "seqid", "source", "type", "start", "end", "score", "strand",
        "phase", "attributes",
    )

    def __init__(self, seqid, source, feature_type, start, end, score, strand,
                 phase, attributes):
        self.seqid = seqid
        self.source = source
        self.type = feature_type
        self.start = start
        self.end = end
        self.score = score
        self.strand = strand
        self.phase = phase
        self.attributes = attributes


class ExonFeature:
    __slots__ = ("start", "end")

    def __init__(self, start, end):
        self.start = start
        self.end = end


class CDSFeature:
    __slots__ = ("start", "end", "phase")

    def __init__(self, start, end, phase):
        self.start = start
        self.end = end
        self.phase = phase


class UTRFeature:
    __slots__ = ("start", "end", "utr_type")

    def __init__(self, start, end, utr_type):
        self.start = start
        self.end = end
        self.utr_type = utr_type


class MRNAModel:
    __slots__ = (
        "mrna_id", "exons", "cds", "utrs", "raw_start", "raw_end",
        "has_explicit_exon", "exons_are_inferred", "order",
    )

    def __init__(self, mrna_id, raw_start, raw_end, order):
        self.mrna_id = mrna_id
        self.exons = []
        self.cds = []
        self.utrs = []
        self.raw_start = raw_start
        self.raw_end = raw_end
        self.has_explicit_exon = False
        self.exons_are_inferred = False
        self.order = order

    def exon_count(self):
        return len(self.exons)

    def cds_length(self):
        return sum(cds.end - cds.start + 1 for cds in self.cds)

    def has_five_prime_utr(self):
        return any(utr.utr_type == "five_prime_UTR" for utr in self.utrs)

    def has_three_prime_utr(self):
        return any(utr.utr_type == "three_prime_UTR" for utr in self.utrs)

    def five_prime_utr_length(self):
        return sum(
            utr.end - utr.start + 1
            for utr in self.utrs
            if utr.utr_type == "five_prime_UTR"
        )

    def three_prime_utr_length(self):
        return sum(
            utr.end - utr.start + 1
            for utr in self.utrs
            if utr.utr_type == "three_prime_UTR"
        )


class GeneModel:
    __slots__ = (
        "gene_id", "seqid", "start", "end", "strand", "source", "mrnas",
        "raw_start", "raw_end",
    )

    def __init__(self, gene_id, seqid, start, end, strand, source, raw_start,
                 raw_end):
        self.gene_id = gene_id
        self.seqid = seqid
        self.start = start
        self.end = end
        self.strand = strand
        self.source = source
        self.mrnas = []
        self.raw_start = raw_start
        self.raw_end = raw_end

    def length(self):
        return self.end - self.start + 1

    def mrna_count(self):
        return len(self.mrnas)

    def total_exon_count(self):
        return sum(mrna.exon_count() for mrna in self.mrnas)

    def total_cds_length(self):
        return sum(mrna.cds_length() for mrna in self.mrnas)

    def primary_mrna(self):
        best = None
        for mrna in self.mrnas:
            if (
                best is not None
                and mrna.cds_length() <= best.cds_length()
                and (
                    mrna.cds_length() != best.cds_length()
                    or mrna.exon_count() <= best.exon_count()
                )
            ):
                continue
            best = mrna
        return best


def _parse_attributes(attribute_text):
    attributes = {}
    for raw_part in attribute_text.split(";"):
        part = raw_part.strip()
        if not part or "=" not in part:
            continue
        key, value = part.split("=", 1)
        attributes.setdefault(key.strip(), []).append(value.strip())
    return attributes


def _attr(attributes, key):
    direct = attributes.get(key)
    if direct is not None:
        return direct
    return attributes.get(key.lower(), [])


def _normalize_attribute_ids(values, prefixes):
    normalized = []
    seen = set()
    for raw in values or []:
        for part in raw.split(","):
            item = part.strip()
            if not item:
                continue
            for prefix in prefixes:
                if item.startswith(prefix):
                    item = item[len(prefix):]
                    break
            if not item or item in seen:
                continue
            seen.add(item)
            normalized.append(item)
    return normalized


def _normalize_attribute_id(values, prefixes):
    ids = _normalize_attribute_ids(values, prefixes)
    return ids[0] if ids else ""


def _parse_gff3(path):
    features = []
    path = Path(path)
    if path.name.endswith(".gz"):
        handle = gzip.open(path, "rt", encoding="utf-8", errors="replace")
    else:
        handle = open(path, "r", encoding="utf-8", errors="replace")
    with handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 9:
                continue
            features.append(
                GffFeature(
                    fields[0], fields[1], fields[2],
                    int(fields[3]), int(fields[4]),
                    fields[5], fields[6], fields[7],
                    _parse_attributes(fields[8]),
                )
            )
    return features


def _contains_mrna_identity(mrnas, target):
    return any(mrna is target for mrna in mrnas)


def _sort_mrna_features(mrna):
    mrna.exons.sort(key=lambda exon: (exon.start, exon.end))
    mrna.cds.sort(key=lambda cds: (cds.start, cds.end))
    mrna.utrs.sort(key=lambda utr: (utr.start, utr.end, utr.utr_type))


def _add_missing_utr(missing, present_utr_types, start, end, utr_type):
    if start <= end and utr_type not in present_utr_types:
        missing.append(UTRFeature(start, end, utr_type))


def _derive_missing_utrs(gene, mrna):
    if not mrna.cds:
        return
    cds_start = min(cds.start for cds in mrna.cds)
    cds_end = max(cds.end for cds in mrna.cds)
    before_cds_type = "three_prime_UTR" if gene.strand == "-" else "five_prime_UTR"
    after_cds_type = "five_prime_UTR" if gene.strand == "-" else "three_prime_UTR"
    present_utr_types = {utr.utr_type for utr in mrna.utrs}
    missing = []
    if not mrna.exons:
        return
    for exon in mrna.exons:
        if exon.end < cds_start:
            _add_missing_utr(
                missing, present_utr_types, exon.start, exon.end, before_cds_type
            )
            continue
        if exon.start > cds_end:
            _add_missing_utr(
                missing, present_utr_types, exon.start, exon.end, after_cds_type
            )
            continue
        _add_missing_utr(
            missing, present_utr_types, exon.start, cds_start - 1, before_cds_type
        )
        _add_missing_utr(
            missing, present_utr_types, cds_end + 1, exon.end, after_cds_type
        )
    mrna.utrs.extend(missing)
    _sort_mrna_features(mrna)


def _derive_missing_exons(mrna):
    if mrna.exons:
        return
    intervals = [[cds.start, cds.end] for cds in mrna.cds]
    intervals.extend([utr.start, utr.end] for utr in mrna.utrs)
    if not intervals:
        return
    intervals.sort(key=lambda interval: (interval[0], interval[1]))
    merged = [list(intervals[0])]
    for index in range(1, len(intervals)):
        current = intervals[index]
        last = merged[-1]
        if current[0] <= last[1] + 1:
            last[1] = max(last[1], current[1])
            continue
        merged.append(list(current))
    for interval in merged:
        mrna.exons.append(ExonFeature(interval[0], interval[1]))
    mrna.exons_are_inferred = True


def _parse_gff3_to_models(path, gene_scope):
    genes = {}
    mrnas = {}
    mrna_children = {}
    features = [feature for feature in _parse_gff3(path) if feature.type in _KEEP_TYPES]

    for feature in features:
        if feature.type != "gene":
            continue
        gene_id = _normalize_attribute_id(_attr(feature.attributes, "ID"), ("gene:",))
        if not gene_id:
            continue
        genes[gene_id] = GeneModel(
            gene_id, feature.seqid, feature.start, feature.end, feature.strand,
            feature.source, feature.start, feature.end,
        )

    mrna_order = 0
    for feature in features:
        if feature.type not in ("mRNA", "transcript"):
            continue
        mrna_id = _normalize_attribute_id(
            _attr(feature.attributes, "ID"), ("transcript:",)
        )
        if not mrna_id:
            continue
        mrnas[mrna_id] = MRNAModel(mrna_id, feature.start, feature.end, mrna_order)
        mrna_order += 1
        for gene_id in _normalize_attribute_ids(
            _attr(feature.attributes, "Parent"), ("gene:",)
        ):
            mrna_children.setdefault(gene_id, []).append(feature)

    for gene_id, child_features in mrna_children.items():
        gene = genes.get(gene_id)
        if gene is None:
            continue
        for mrna_feature in child_features:
            mrna_id = _normalize_attribute_id(
                _attr(mrna_feature.attributes, "ID"), ("transcript:",)
            )
            mrna = mrnas.get(mrna_id)
            if mrna is None or _contains_mrna_identity(gene.mrnas, mrna):
                continue
            gene.mrnas.append(mrna)

    if not any(gene.mrnas for gene in genes.values()):
        for gene_id in genes:
            child_features = mrna_children.get(gene_id)
            if child_features is None:
                continue
            gene = genes[gene_id]
            for mrna_feature in child_features:
                mrna_id = _normalize_attribute_id(
                    _attr(mrna_feature.attributes, "ID"), ("transcript:",)
                )
                mrna = mrnas.get(mrna_id)
                if mrna is None or _contains_mrna_identity(gene.mrnas, mrna):
                    continue
                gene.mrnas.append(mrna)

    for feature in features:
        if feature.type not in (
            "exon", "CDS", "five_prime_UTR", "three_prime_UTR"
        ):
            continue
        for mrna_id in _normalize_attribute_ids(
            _attr(feature.attributes, "Parent"), ("transcript:",)
        ):
            mrna = mrnas.get(mrna_id)
            if mrna is None:
                continue
            if feature.type == "exon":
                mrna.exons.append(ExonFeature(feature.start, feature.end))
                mrna.has_explicit_exon = True
            elif feature.type == "CDS":
                mrna.cds.append(
                    CDSFeature(feature.start, feature.end, feature.phase)
                )
            else:
                mrna.utrs.append(
                    UTRFeature(feature.start, feature.end, feature.type)
                )

    for gene in genes.values():
        for mrna in gene.mrnas:
            _sort_mrna_features(mrna)
        for mrna in gene.mrnas:
            _derive_missing_utrs(gene, mrna)
        for mrna in gene.mrnas:
            _derive_missing_exons(mrna)
        for mrna in gene.mrnas:
            _sort_mrna_features(mrna)
        gene.mrnas = [
            mrna for mrna in gene.mrnas
            if mrna.has_explicit_exon or mrna.cds
        ]
        starts = []
        ends = []
        for mrna in gene.mrnas:
            if mrna.exons:
                starts.append(min(exon.start for exon in mrna.exons))
                ends.append(max(exon.end for exon in mrna.exons))
                continue
            if mrna.cds:
                starts.append(min(cds.start for cds in mrna.cds))
                ends.append(max(cds.end for cds in mrna.cds))
                continue
            if not mrna.utrs:
                continue
            starts.append(min(utr.start for utr in mrna.utrs))
            ends.append(max(utr.end for utr in mrna.utrs))
        if not starts:
            continue
        gene.start = min(starts)
        gene.end = max(ends)

    filtered = {}
    for gene_id, gene in genes.items():
        if gene.mrna_count() == 0:
            continue
        if gene_scope == "mrna":
            keep = gene.mrna_count() > 0
        elif gene_scope == "coding":
            keep = gene.total_cds_length() > 0
        elif gene_scope == "all":
            keep = True
        else:
            raise ValueError("Unsupported gene_scope: " + str(gene_scope))
        if not keep:
            continue
        filtered[gene_id] = gene
    return filtered


# ---------------------------------------------------------------------------
# Interval and overlap helpers (Core)

def _overlap_len(a_start, a_end, b_start, b_end):
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def _merge_intervals(intervals):
    valid = [
        [interval[0], interval[1]]
        for interval in intervals
        if interval[0] > 0 and interval[1] > 0 and interval[0] <= interval[1]
    ]
    valid.sort(key=lambda interval: (interval[0], interval[1]))
    if not valid:
        return valid
    merged = [valid[0]]
    for index in range(1, len(valid)):
        current = valid[index]
        last = merged[-1]
        if current[0] <= last[1] + 1:
            last[1] = max(last[1], current[1])
            continue
        merged.append(current)
    return merged


def _interval_total_length(intervals):
    return sum(
        interval[1] - interval[0] + 1
        for interval in _merge_intervals(intervals)
    )


def _interval_overlap_length(left_intervals, right_intervals):
    left = _merge_intervals(left_intervals)
    right = _merge_intervals(right_intervals)
    total = 0
    i = 0
    j = 0
    while i < len(left) and j < len(right):
        l_interval = left[i]
        r_interval = right[j]
        total += _overlap_len(
            l_interval[0], l_interval[1], r_interval[0], r_interval[1]
        )
        if l_interval[1] < r_interval[1]:
            i += 1
            continue
        j += 1
    return total


def _mrna_feature_intervals(mrna):
    if mrna.exons:
        return [[exon.start, exon.end] for exon in mrna.exons]
    intervals = [[cds.start, cds.end] for cds in mrna.cds]
    intervals.extend([utr.start, utr.end] for utr in mrna.utrs)
    return intervals


def _gene_feature_intervals(gene):
    intervals = []
    for mrna in gene.mrnas:
        intervals.extend(_mrna_feature_intervals(mrna))
    if intervals:
        return _merge_intervals(intervals)
    return [[gene.start, gene.end]]


def _mrna_cds_intervals(mrna):
    return [[cds.start, cds.end] for cds in mrna.cds]


def _gene_lacks_explicit_exons(gene):
    for mrna in gene.mrnas:
        if not mrna.exons or mrna.exons_are_inferred:
            continue
        return False
    return True


def _gene_transcript_interval_sets(gene, cds_only, fallback_to_gene_span):
    sets = []
    for mrna in gene.mrnas:
        intervals = (
            _mrna_cds_intervals(mrna) if cds_only else _mrna_feature_intervals(mrna)
        )
        intervals = _merge_intervals(intervals)
        if not intervals:
            continue
        sets.append((mrna, intervals))
    if sets or not fallback_to_gene_span:
        return sets
    sets.append((None, [[gene.start, gene.end]]))
    return sets


class _TranscriptOverlapMetrics:
    __slots__ = (
        "score", "jaccard", "overlap", "left_length", "right_length",
        "left_mrna", "right_mrna",
    )

    def __init__(self, score, jaccard, overlap, left_length, right_length,
                 left_mrna, right_mrna):
        self.score = score
        self.jaccard = jaccard
        self.overlap = overlap
        self.left_length = left_length
        self.right_length = right_length
        self.left_mrna = left_mrna
        self.right_mrna = right_mrna


def _mrna_id(mrna):
    return "" if mrna is None else mrna.mrna_id


def _compare_transcript_overlap_metrics(a, b):
    if a.score != b.score:
        return -1 if a.score < b.score else 1
    if a.jaccard != b.jaccard:
        return -1 if a.jaccard < b.jaccard else 1
    if a.overlap != b.overlap:
        return -1 if a.overlap < b.overlap else 1
    left_delta = -abs(a.left_length - a.right_length)
    right_delta = -abs(b.left_length - b.right_length)
    if left_delta != right_delta:
        return -1 if left_delta < right_delta else 1
    left_ids = (_mrna_id(a.left_mrna), _mrna_id(b.left_mrna))
    if left_ids[0] != left_ids[1]:
        return -1 if left_ids[0] < left_ids[1] else 1
    right_ids = (_mrna_id(a.right_mrna), _mrna_id(b.right_mrna))
    if right_ids[0] != right_ids[1]:
        return -1 if right_ids[0] < right_ids[1] else 1
    return 0


def _best_transcript_overlap_metrics(a, b, cds_only=False,
                                    fallback_to_gene_span=True):
    best = _TranscriptOverlapMetrics(0.0, 0.0, 0, 0, 0, None, None)
    left_sets = _gene_transcript_interval_sets(a, cds_only, fallback_to_gene_span)
    right_sets = _gene_transcript_interval_sets(b, cds_only, fallback_to_gene_span)
    for left_mrna, left_intervals in left_sets:
        left_length = _interval_total_length(left_intervals)
        if left_length == 0:
            continue
        for right_mrna, right_intervals in right_sets:
            right_length = _interval_total_length(right_intervals)
            if right_length == 0:
                continue
            overlap = _interval_overlap_length(left_intervals, right_intervals)
            if overlap == 0:
                continue
            score = float(overlap) / float(min(left_length, right_length))
            union = left_length + right_length - overlap
            jaccard = 0.0 if union == 0 else float(overlap) / float(union)
            candidate = _TranscriptOverlapMetrics(
                score, jaccard, overlap, left_length, right_length,
                left_mrna, right_mrna,
            )
            if _compare_transcript_overlap_metrics(candidate, best) <= 0:
                continue
            best = candidate
    return best


def _cds_compatible_reciprocal_overlap(a, b):
    if not _gene_lacks_explicit_exons(a) and not _gene_lacks_explicit_exons(b):
        return 0.0
    return _best_transcript_overlap_metrics(a, b, True, False).score


def _cds_overlap_ratio(a, b):
    return _best_transcript_overlap_metrics(a, b, True, False).score


def _any_feature_overlap_len(a, b):
    return _interval_overlap_length(
        _gene_feature_intervals(a), _gene_feature_intervals(b)
    )


def _feature_overlap_len(a, b):
    return _best_transcript_overlap_metrics(a, b).overlap


def _reciprocal_overlap(a, b):
    return max(
        _best_transcript_overlap_metrics(a, b).score,
        _cds_compatible_reciprocal_overlap(a, b),
    )


def _containment_overlap(a, b):
    return _best_transcript_overlap_metrics(a, b).score


def _jaccard_overlap(a, b):
    return _best_transcript_overlap_metrics(a, b).jaccard


class _Pair:
    __slots__ = ("before", "after", "score", "jaccard")

    def __init__(self, before, after, score, jaccard):
        self.before = before
        self.after = after
        self.score = score
        self.jaccard = jaccard


def _find_overlapping_pairs(before_genes, after_genes, min_reciprocal,
                            overlap_mode, diagnostics, weak_rejected):
    if overlap_mode not in ("reciprocal", "containment"):
        raise ValueError("Unsupported overlap_mode: " + str(overlap_mode))
    pairs = []
    before_index = 0
    active_before = []
    for after in after_genes:
        active_before = [
            before for before in active_before if not before.end < after.start
        ]
        while (
            before_index < len(before_genes)
            and before_genes[before_index].start <= after.end
        ):
            active_before.append(before_genes[before_index])
            before_index += 1
        for before in active_before:
            if before.strand != after.strand:
                continue
            if _feature_overlap_len(before, after) == 0:
                continue
            reciprocal = _reciprocal_overlap(before, after)
            containment = _containment_overlap(before, after)
            if diagnostics is not None:
                diagnostics["same_strand_overlaps"] = (
                    diagnostics.get("same_strand_overlaps", 0) + 1
                )
            if containment >= min_reciprocal and reciprocal < min_reciprocal:
                if diagnostics is not None:
                    diagnostics["containment_pairs_filtered_by_reciprocal"] = (
                        diagnostics.get(
                            "containment_pairs_filtered_by_reciprocal", 0
                        ) + 1
                    )
                if weak_rejected is not None:
                    weak_rejected["before"].add(before.gene_id)
                    weak_rejected["after"].add(after.gene_id)
            score = reciprocal if overlap_mode == "reciprocal" else containment
            if not score >= min_reciprocal:
                continue
            pairs.append(
                _Pair(before, after, score, _jaccard_overlap(before, after))
            )
    return pairs


def _count_no_overlap_loci(before_genes, after_genes):
    before_by_seq = _group_by_seqid(before_genes)
    after_by_seq = _group_by_seqid(after_genes)
    return {
        "no_overlap_after_loci": _count_without_overlap(after_by_seq, before_by_seq),
        "no_overlap_before_loci": _count_without_overlap(before_by_seq, after_by_seq),
    }


def _group_by_seqid(genes):
    groups = {}
    for gene in genes.values():
        groups.setdefault(gene.seqid, []).append(gene)
    for group in groups.values():
        group.sort(key=lambda gene: (gene.start, gene.end, gene.gene_id))
    return groups


def _count_without_overlap(query_by_seq, target_by_seq):
    count = 0
    for seqid, query_genes in query_by_seq.items():
        target_genes = target_by_seq.get(seqid, [])
        active = []
        target_index = 0
        for query in query_genes:
            active = [
                target for target in active if not target.end < query.start
            ]
            while (
                target_index < len(target_genes)
                and target_genes[target_index].start <= query.end
            ):
                active.append(target_genes[target_index])
                target_index += 1
            has_overlap = False
            for target in active:
                if _any_feature_overlap_len(query, target) <= 0:
                    continue
                has_overlap = True
                break
            if has_overlap:
                continue
            count += 1
    return count


def _compare_pair_quality(a, b):
    a_cds = _cds_overlap_ratio(a.before, a.after)
    b_cds = _cds_overlap_ratio(b.before, b.after)
    a_flag = a_cds >= 0.5
    b_flag = b_cds >= 0.5
    if a_flag != b_flag:
        return 1 if a_flag else -1
    if a_cds != b_cds:
        return -1 if a_cds < b_cds else 1
    if a.jaccard != b.jaccard:
        return -1 if a.jaccard < b.jaccard else 1
    if a.score != b.score:
        return -1 if a.score < b.score else 1
    return 0


class _PruneResult:
    __slots__ = ("pairs", "pruned_count")

    def __init__(self, pairs, pruned_count):
        self.pairs = pairs
        self.pruned_count = pruned_count


def _prune_containment_bridge_edges(containment_pairs, reciprocal_pairs):
    all_pairs = []
    seen = set()
    for pair in list(containment_pairs) + list(reciprocal_pairs):
        key = (pair.before.gene_id, pair.after.gene_id)
        if key in seen:
            continue
        seen.add(key)
        all_pairs.append(pair)
    best_after_by_before = {}
    best_before_by_after = {}
    for pair in all_pairs:
        best_after = best_after_by_before.get(pair.before.gene_id)
        if best_after is None or _compare_pair_quality(pair, best_after) > 0:
            best_after_by_before[pair.before.gene_id] = pair
        best_before = best_before_by_after.get(pair.after.gene_id)
        if best_before is not None and _compare_pair_quality(pair, best_before) <= 0:
            continue
        best_before_by_after[pair.after.gene_id] = pair
    mutual_anchor_after_by_before = {}
    mutual_anchor_before_by_after = {}
    for pair in all_pairs:
        if (
            best_after_by_before.get(pair.before.gene_id) is not pair
            or best_before_by_after.get(pair.after.gene_id) is not pair
        ):
            continue
        if (
            _cds_overlap_ratio(pair.before, pair.after) < 0.5
            and pair.jaccard < 0.5
            and pair.score < 0.95
        ):
            continue
        mutual_anchor_after_by_before[pair.before.gene_id] = pair.after.gene_id
        mutual_anchor_before_by_after[pair.after.gene_id] = pair.before.gene_id
    pruned = []
    pruned_count = 0
    for pair in containment_pairs:
        before_anchor = mutual_anchor_after_by_before.get(pair.before.gene_id)
        after_anchor = mutual_anchor_before_by_after.get(pair.after.gene_id)
        bridges_two_independent_anchors = (
            before_anchor is not None
            and after_anchor is not None
            and before_anchor != pair.after.gene_id
            and after_anchor != pair.before.gene_id
        )
        low_support_bridge = (
            _cds_overlap_ratio(pair.before, pair.after) < 0.5
            and pair.jaccard < 0.25
        )
        if bridges_two_independent_anchors and low_support_bridge:
            pruned_count += 1
            continue
        pruned.append(pair)
    return _PruneResult(pruned, pruned_count)


class _GenePair:
    __slots__ = ("before", "after")

    def __init__(self, before, after):
        self.before = before
        self.after = after


class _SplitEvent:
    __slots__ = ("before", "afters")

    def __init__(self, before, afters):
        self.before = before
        self.afters = afters


class _MergeEvent:
    __slots__ = ("befores", "after")

    def __init__(self, befores, after):
        self.befores = befores
        self.after = after


class _ComplexEvent:
    __slots__ = ("befores", "afters", "edge_pairs")

    def __init__(self, befores, afters, edge_pairs):
        self.befores = befores
        self.afters = afters
        self.edge_pairs = edge_pairs


class _ResolvedMatches:
    def __init__(self):
        self.syntenic = []
        self.split = []
        self.merge = []
        self.complex = []
        self.novel = []
        self.deleted = []


def _resolve_matches(pairs, before_genes, after_genes):
    adjacency = {}
    before_nodes = []
    after_nodes = []
    direct_pair_ids = set()
    for pair in pairs:
        before_node = ("before", pair.before.gene_id)
        after_node = ("after", pair.after.gene_id)
        adjacency.setdefault(before_node, []).append(after_node)
        adjacency.setdefault(after_node, []).append(before_node)
        if before_node not in before_nodes:
            before_nodes.append(before_node)
        if after_node not in after_nodes:
            after_nodes.append(after_node)
        direct_pair_ids.add((pair.before.gene_id, pair.after.gene_id))
    all_nodes = list(before_nodes) + list(after_nodes)
    visited = set()
    loci = []
    for node in all_nodes:
        if node in visited:
            continue
        component = []
        stack = [node]
        while stack:
            current = stack.pop()
            if current in visited:
                continue
            visited.add(current)
            component.append(current)
            for neighbor in adjacency.get(current, []):
                if neighbor in visited:
                    continue
                stack.append(neighbor)
        component_before = sorted(
            current_id for side, current_id in component if side == "before"
        )
        component_after = sorted(
            current_id for side, current_id in component if side == "after"
        )
        if not component_before and not component_after:
            continue
        loci.append((component_before, component_after))
    resolved = _ResolvedMatches()
    matched_before = set()
    matched_after = set()
    for component_before, component_after in loci:
        nb = len(component_before)
        na = len(component_after)
        if nb == 1 and na == 1:
            before = before_genes.get(component_before[0])
            after = after_genes.get(component_after[0])
            resolved.syntenic.append(_GenePair(before, after))
            matched_before.add(component_before[0])
            matched_after.add(component_after[0])
            continue
        if nb == 1 and na >= 2:
            before = before_genes.get(component_before[0])
            afters = []
            for after_id in component_after:
                afters.append(after_genes.get(after_id))
                matched_after.add(after_id)
            resolved.split.append(_SplitEvent(before, afters))
            matched_before.add(component_before[0])
            continue
        if nb >= 2 and na == 1:
            befores = []
            for before_id in component_before:
                befores.append(before_genes.get(before_id))
                matched_before.add(before_id)
            after = after_genes.get(component_after[0])
            resolved.merge.append(_MergeEvent(befores, after))
            matched_after.add(component_after[0])
            continue
        if nb < 2 or na < 2:
            continue
        befores = []
        for before_id in component_before:
            befores.append(before_genes.get(before_id))
            matched_before.add(before_id)
        afters = []
        for after_id in component_after:
            afters.append(after_genes.get(after_id))
            matched_after.add(after_id)
        edge_pairs = []
        for before_id in component_before:
            for after_id in component_after:
                if (before_id, after_id) not in direct_pair_ids:
                    continue
                edge_pairs.append(
                    _GenePair(before_genes.get(before_id), after_genes.get(after_id))
                )
        resolved.complex.append(_ComplexEvent(befores, afters, edge_pairs))
    for after_id, after_gene in after_genes.items():
        if after_id in matched_after:
            continue
        resolved.novel.append(after_gene)
    for before_id, before_gene in before_genes.items():
        if before_id in matched_before:
            continue
        resolved.deleted.append(before_gene)
    return resolved


def _exon_signature(mrna):
    parts = sorted(str(exon.start) + ":" + str(exon.end) for exon in mrna.exons)
    return "|".join(parts)


def _cds_signature(mrna):
    parts = sorted(str(cds.start) + ":" + str(cds.end) for cds in mrna.cds)
    return "|".join(parts)


def _utr_signature(mrna):
    parts = sorted(
        str(utr.start) + ":" + str(utr.end) + ":" + utr.utr_type
        for utr in mrna.utrs
    )
    return "|".join(parts)


def _transcript_signature(mrna):
    return (
        "(" + _exon_signature(mrna) + ")(" + _cds_signature(mrna) + ")("
        + _utr_signature(mrna) + ")"
    )


def _gene_structure_signature(gene):
    parts = sorted(_transcript_signature(mrna) for mrna in gene.mrnas)
    return "||".join(parts)


def _exon_overlaps_cds(exon, cds_features):
    for cds in cds_features:
        if _overlap_len(exon.start, exon.end, cds.start, cds.end) <= 0:
            continue
        return True
    return False


def _coding_exon_count(mrna):
    if mrna.exons:
        return sum(
            1 for exon in mrna.exons if _exon_overlaps_cds(exon, mrna.cds)
        )
    return len(mrna.cds)


def _utr_only_exon_count(mrna):
    if mrna.exons:
        return sum(
            1 for exon in mrna.exons if not _exon_overlaps_cds(exon, mrna.cds)
        )
    return len(mrna.utrs) if mrna.utrs else 0


class _TranscriptScore:
    __slots__ = (
        "exact", "cds_equal", "exons_equal", "utrs_equal", "common_cds",
        "common_exons", "common_utrs", "cds_length_delta_neg",
        "exon_count_delta_neg", "after_cds_length", "after_exon_count",
        "after_mrna_id",
    )

    def __init__(self, exact, cds_equal, exons_equal, utrs_equal, common_cds,
                 common_exons, common_utrs, cds_length_delta_neg,
                 exon_count_delta_neg, after_cds_length, after_exon_count,
                 after_mrna_id):
        self.exact = exact
        self.cds_equal = cds_equal
        self.exons_equal = exons_equal
        self.utrs_equal = utrs_equal
        self.common_cds = common_cds
        self.common_exons = common_exons
        self.common_utrs = common_utrs
        self.cds_length_delta_neg = cds_length_delta_neg
        self.exon_count_delta_neg = exon_count_delta_neg
        self.after_cds_length = after_cds_length
        self.after_exon_count = after_exon_count
        self.after_mrna_id = after_mrna_id

    def compare_to(self, other):
        for left, right in (
            (self.exact, other.exact),
            (self.cds_equal, other.cds_equal),
            (self.exons_equal, other.exons_equal),
            (self.utrs_equal, other.utrs_equal),
        ):
            if left != right:
                return 1 if left else -1
        for left, right in (
            (self.common_cds, other.common_cds),
            (self.common_exons, other.common_exons),
            (self.common_utrs, other.common_utrs),
            (self.cds_length_delta_neg, other.cds_length_delta_neg),
            (self.exon_count_delta_neg, other.exon_count_delta_neg),
            (self.after_cds_length, other.after_cds_length),
            (self.after_exon_count, other.after_exon_count),
        ):
            if left != right:
                return -1 if left < right else 1
        if self.after_mrna_id != other.after_mrna_id:
            return -1 if self.after_mrna_id < other.after_mrna_id else 1
        return 0


def _signature_set(signature):
    if not signature:
        return set()
    return set(signature.split("|"))


def _intersection_size(a, b):
    return sum(1 for item in a if item in b)


def _transcript_match_score(before, after):
    b_exons = _exon_signature(before)
    a_exons = _exon_signature(after)
    b_cds = _cds_signature(before)
    a_cds = _cds_signature(after)
    b_utrs = _utr_signature(before)
    a_utrs = _utr_signature(after)
    return _TranscriptScore(
        b_exons == a_exons and b_cds == a_cds and b_utrs == a_utrs,
        b_cds == a_cds,
        b_exons == a_exons,
        b_utrs == a_utrs,
        _intersection_size(_signature_set(b_cds), _signature_set(a_cds)),
        _intersection_size(_signature_set(b_exons), _signature_set(a_exons)),
        _intersection_size(_signature_set(b_utrs), _signature_set(a_utrs)),
        -abs(before.cds_length() - after.cds_length()),
        -abs(before.exon_count() - after.exon_count()),
        after.cds_length(),
        after.exon_count(),
        after.mrna_id,
    )


def _select_representative_mrna_pair(before_gene, after_gene):
    if not before_gene.mrnas or not after_gene.mrnas:
        return before_gene.primary_mrna(), after_gene.primary_mrna()
    before = before_gene.primary_mrna()
    best = None
    best_score = None
    for candidate in after_gene.mrnas:
        score = _transcript_match_score(before, candidate)
        if best is not None and score.compare_to(best_score) <= 0:
            continue
        best = candidate
        best_score = score
    return before, best


def _summarize_representative_transcript_changes(syntenic_pairs):
    summary = {
        "rep_transcript_pairs": 0,
        "rep_structural_changed": 0,
        "rep_exon_count_changed": 0,
        "rep_exon_boundary_changed_same_count": 0,
        "rep_cds_count_changed": 0,
        "rep_cds_boundary_changed_same_count": 0,
    }
    for pair in syntenic_pairs:
        before, after = _select_representative_mrna_pair(pair.before, pair.after)
        if before is None or after is None:
            continue
        summary["rep_transcript_pairs"] += 1
        exon_changed = False
        cds_changed = False
        if before.exon_count() != after.exon_count():
            summary["rep_exon_count_changed"] += 1
            exon_changed = True
        elif _exon_signature(before) != _exon_signature(after):
            summary["rep_exon_boundary_changed_same_count"] += 1
            exon_changed = True
        if len(before.cds) != len(after.cds):
            summary["rep_cds_count_changed"] += 1
            cds_changed = True
        elif _cds_signature(before) != _cds_signature(after):
            summary["rep_cds_boundary_changed_same_count"] += 1
            cds_changed = True
        if not exon_changed and not cds_changed:
            continue
        summary["rep_structural_changed"] += 1
    return summary


def _gene_boundary_changed(before, after, boundary_tol):
    return (
        abs(before.start - after.start) > boundary_tol
        or abs(before.end - after.end) > boundary_tol
    )


def _compute_syntenic_attributes(before, after, boundary_tol, cds_change_pct,
                                 utr_change_pct):
    attrs = {key: False for key in SYNTENIC_ATTRIBUTE_KEYS}
    attrs["gene_boundary_changed"] = _gene_boundary_changed(
        before, after, boundary_tol
    )
    before_mrna, after_mrna = _select_representative_mrna_pair(before, after)
    if before_mrna is None or after_mrna is None:
        attrs["exact"] = not attrs["gene_boundary_changed"]
        return attrs
    exact_boundaries = not attrs["gene_boundary_changed"]
    exon_diff = after_mrna.exon_count() - before_mrna.exon_count()
    coding_exon_diff = _coding_exon_count(after_mrna) - _coding_exon_count(before_mrna)
    utr_only_exon_diff = _utr_only_exon_count(after_mrna) - _utr_only_exon_count(before_mrna)
    primary_exon_coords_changed = (
        _exon_signature(before_mrna) != _exon_signature(after_mrna)
    )
    b_cds = before_mrna.cds_length()
    a_cds = after_mrna.cds_length()
    primary_cds_coords_changed = (
        _cds_signature(before_mrna) != _cds_signature(after_mrna)
    )
    if b_cds > 0:
        cds_change = float(abs(a_cds - b_cds)) / float(b_cds)
    else:
        cds_change = 1.0 if a_cds > 0 else 0.0
    cds_changed = cds_change >= cds_change_pct or primary_cds_coords_changed
    b_utr5 = before_mrna.has_five_prime_utr()
    b_utr3 = before_mrna.has_three_prime_utr()
    a_utr5 = after_mrna.has_five_prime_utr()
    a_utr3 = after_mrna.has_three_prime_utr()
    attrs["utr_added"] = (not b_utr5 and a_utr5) or (not b_utr3 and a_utr3)
    attrs["utr_lost"] = (b_utr5 and not a_utr5) or (b_utr3 and not a_utr3)
    primary_utr_coords_changed = (
        _utr_signature(before_mrna) != _utr_signature(after_mrna)
    )
    utr5_refined = False
    utr3_refined = False
    if b_utr5 and a_utr5 and before_mrna.five_prime_utr_length() > 0:
        delta = abs(
            after_mrna.five_prime_utr_length()
            - before_mrna.five_prime_utr_length()
        )
        utr5_refined = (
            float(delta) / float(before_mrna.five_prime_utr_length())
            >= utr_change_pct
        )
    if b_utr3 and a_utr3 and before_mrna.three_prime_utr_length() > 0:
        delta = abs(
            after_mrna.three_prime_utr_length()
            - before_mrna.three_prime_utr_length()
        )
        utr3_refined = (
            float(delta) / float(before_mrna.three_prime_utr_length())
            >= utr_change_pct
        )
    attrs["utr_refined"] = (
        utr5_refined
        or utr3_refined
        or (
            primary_utr_coords_changed
            and not attrs["utr_added"]
            and not attrs["utr_lost"]
        )
    )
    attrs["coding_exon_gain"] = coding_exon_diff > 0
    attrs["coding_exon_loss"] = coding_exon_diff < 0
    attrs["utr_exon_added"] = utr_only_exon_diff > 0
    attrs["utr_exon_removed"] = utr_only_exon_diff < 0
    attrs["exon_boundary_refined"] = (
        coding_exon_diff == 0
        and utr_only_exon_diff == 0
        and exon_diff == 0
        and primary_exon_coords_changed
    )
    attrs["cds_change"] = cds_changed
    attrs["cds_boundary_refined"] = cds_changed and a_cds == b_cds
    mrna_count_changed = before.mrna_count() != after.mrna_count()
    total_exon_diff = abs(after.total_exon_count() - before.total_exon_count())
    b_total_cds = before.total_cds_length()
    a_total_cds = after.total_cds_length()
    if b_total_cds > 0:
        total_cds_change = float(abs(a_total_cds - b_total_cds)) / float(b_total_cds)
    else:
        total_cds_change = 1.0 if a_total_cds > 0 else 0.0
    isoform_restructured = (
        (total_exon_diff > 0 and total_exon_diff != abs(exon_diff))
        or (
            total_cds_change >= cds_change_pct
            and abs(total_cds_change - cds_change) > 0.001
        )
        or (
            _gene_structure_signature(before) != _gene_structure_signature(after)
            and not primary_exon_coords_changed
            and not primary_cds_coords_changed
            and not primary_utr_coords_changed
        )
    )
    attrs["isoform_change"] = mrna_count_changed or isoform_restructured
    attrs["exact"] = (
        exact_boundaries
        and _gene_structure_signature(before) == _gene_structure_signature(after)
        and not attrs["utr_added"]
        and not attrs["utr_lost"]
        and not attrs["utr_refined"]
        and not attrs["isoform_change"]
    )
    return attrs


def _classify_syntenic_change(before, after, boundary_tol, cds_change_pct,
                              utr_change_pct):
    before_mrna, after_mrna = _select_representative_mrna_pair(before, after)
    if before_mrna is None or after_mrna is None:
        if not _gene_boundary_changed(before, after, boundary_tol):
            return "exact"
        return "boundary_refined"
    exact_boundaries = not _gene_boundary_changed(before, after, boundary_tol)
    exon_diff = after_mrna.exon_count() - before_mrna.exon_count()
    coding_exon_diff = _coding_exon_count(after_mrna) - _coding_exon_count(before_mrna)
    utr_only_exon_diff = _utr_only_exon_count(after_mrna) - _utr_only_exon_count(before_mrna)
    primary_exon_coords_changed = (
        _exon_signature(before_mrna) != _exon_signature(after_mrna)
    )
    b_cds = before_mrna.cds_length()
    a_cds = after_mrna.cds_length()
    primary_cds_coords_changed = (
        _cds_signature(before_mrna) != _cds_signature(after_mrna)
    )
    if b_cds > 0:
        cds_change = float(abs(a_cds - b_cds)) / float(b_cds)
    else:
        cds_change = 1.0 if a_cds > 0 else 0.0
    b_utr5 = before_mrna.has_five_prime_utr()
    b_utr3 = before_mrna.has_three_prime_utr()
    a_utr5 = after_mrna.has_five_prime_utr()
    a_utr3 = after_mrna.has_three_prime_utr()
    utr5_gained = not b_utr5 and a_utr5
    utr5_lost = b_utr5 and not a_utr5
    utr3_gained = not b_utr3 and a_utr3
    utr3_lost = b_utr3 and not a_utr3
    any_utr_gained = utr5_gained or utr3_gained
    any_utr_lost = utr5_lost or utr3_lost
    any_utr_type_changed = any_utr_gained or any_utr_lost
    primary_utr_coords_changed = (
        _utr_signature(before_mrna) != _utr_signature(after_mrna)
    )
    utr5_refined = False
    utr3_refined = False
    if b_utr5 and a_utr5 and before_mrna.five_prime_utr_length() > 0:
        delta = abs(
            after_mrna.five_prime_utr_length()
            - before_mrna.five_prime_utr_length()
        )
        utr5_refined = (
            float(delta) / float(before_mrna.five_prime_utr_length())
            >= utr_change_pct
        )
    if b_utr3 and a_utr3 and before_mrna.three_prime_utr_length() > 0:
        delta = abs(
            after_mrna.three_prime_utr_length()
            - before_mrna.three_prime_utr_length()
        )
        utr3_refined = (
            float(delta) / float(before_mrna.three_prime_utr_length())
            >= utr_change_pct
        )
    utr_boundary_refined = (
        utr5_refined
        or utr3_refined
        or (primary_utr_coords_changed and not any_utr_type_changed)
    )
    mrna_count_changed = before.mrna_count() != after.mrna_count()
    total_exon_diff = abs(after.total_exon_count() - before.total_exon_count())
    b_total_cds = before.total_cds_length()
    a_total_cds = after.total_cds_length()
    if b_total_cds > 0:
        total_cds_change = float(abs(a_total_cds - b_total_cds)) / float(b_total_cds)
    else:
        total_cds_change = 1.0 if a_total_cds > 0 else 0.0
    isoform_restructured = (
        (total_exon_diff > 0 and total_exon_diff != abs(exon_diff))
        or (
            total_cds_change >= cds_change_pct
            and abs(total_cds_change - cds_change) > 0.001
        )
        or (
            _gene_structure_signature(before) != _gene_structure_signature(after)
            and not primary_exon_coords_changed
            and not primary_cds_coords_changed
            and not primary_utr_coords_changed
        )
    )
    isoform_changed = mrna_count_changed or isoform_restructured
    cds_changed = cds_change >= cds_change_pct or primary_cds_coords_changed
    if (
        exact_boundaries
        and _gene_structure_signature(before) == _gene_structure_signature(after)
        and not any_utr_type_changed
        and not utr_boundary_refined
        and not isoform_changed
    ):
        return "exact"
    changes = []
    if coding_exon_diff > 0:
        changes.append("exon_gain")
    elif coding_exon_diff < 0:
        changes.append("exon_loss")
    if utr_only_exon_diff > 0:
        changes.append("utr_exon_added")
    elif utr_only_exon_diff < 0:
        changes.append("utr_exon_removed")
    if (
        coding_exon_diff == 0
        and utr_only_exon_diff == 0
        and exon_diff == 0
        and primary_exon_coords_changed
    ):
        changes.append("exon_boundary_refined")
    if cds_changed:
        if a_cds > b_cds:
            changes.append("cds_extended")
        elif a_cds < b_cds:
            changes.append("cds_truncated")
        else:
            changes.append("cds_boundary_refined")
    has_exon_utr_change = (
        "utr_exon_added" in changes or "utr_exon_removed" in changes
    )
    if not has_exon_utr_change:
        if any_utr_gained:
            changes.append("utr_added")
        if any_utr_lost:
            changes.append("utr_lost")
        if utr_boundary_refined and not any_utr_type_changed:
            changes.append("utr_refined")
    if isoform_changed:
        isoform_tags = []
        if mrna_count_changed:
            isoform_tags.append(
                "mrna_" + str(before.mrna_count()) + "x" + str(after.mrna_count())
            )
        if isoform_restructured:
            isoform_tags.append("restructured")
        changes.append("isoform_" + "_".join(isoform_tags))
    if not changes:
        return "exact" if exact_boundaries else "boundary_refined"
    return "_".join(changes)


def _group_by_locus(genes):
    groups = {}
    for gene in genes.values():
        groups.setdefault(gene.seqid + "\u0000" + gene.strand, []).append(gene)
    for group in groups.values():
        group.sort(key=lambda gene: (gene.start, gene.gene_id))
    return groups


def _seqs_from_groups(groups):
    return {key.split("\u0000")[0] for key in groups}


def _make_change_log_row(before, after, match_type, change_subtype):
    anchor = before if before is not None else after
    row = {}
    row["before_gene"] = before.gene_id if before is not None else ""
    row["after_gene"] = after.gene_id if after is not None else ""
    row["seqid"] = anchor.seqid if anchor is not None else ""
    for key, value in (
        ("before_start", before.start if before is not None else 0),
        ("before_end", before.end if before is not None else 0),
        ("after_start", after.start if after is not None else 0),
        ("after_end", after.end if after is not None else 0),
        (
            "before_gene_start",
            before.raw_start if before is not None else 0,
        ),
        ("before_gene_end", before.raw_end if before is not None else 0),
        ("after_gene_start", after.raw_start if after is not None else 0),
        ("after_gene_end", after.raw_end if after is not None else 0),
        ("strand", anchor.strand if anchor is not None else ""),
        ("match_type", match_type),
        ("change_subtype", change_subtype),
        ("before_length", before.length() if before is not None else 0),
        ("after_length", after.length() if after is not None else 0),
        (
            "before_gene_length",
            before.raw_end - before.raw_start + 1 if before is not None else 0,
        ),
        (
            "after_gene_length",
            after.raw_end - after.raw_start + 1 if after is not None else 0,
        ),
        (
            "before_exons",
            before.total_exon_count() if before is not None else 0,
        ),
        ("after_exons", after.total_exon_count() if after is not None else 0),
        ("before_cds", before.total_cds_length() if before is not None else 0),
        ("after_cds", after.total_cds_length() if after is not None else 0),
        ("before_mrnas", before.mrna_count() if before is not None else 0),
        ("after_mrnas", after.mrna_count() if after is not None else 0),
    ):
        row[key] = value
    return row


def _compare_annotations(before_gff, after_gff, min_reciprocal, boundary_tol,
                         cds_change_pct, utr_change_pct, gene_scope, overlap_mode,
                         logger):
    if overlap_mode not in ("reciprocal", "containment", "hybrid"):
        raise ValueError("Unsupported overlap_mode: " + str(overlap_mode))
    logger("Parsing before: " + str(before_gff))
    before_genes = _parse_gff3_to_models(before_gff, gene_scope)
    logger("  Found " + str(len(before_genes)) + " gene models")
    logger("Parsing after: " + str(after_gff))
    after_genes = _parse_gff3_to_models(after_gff, gene_scope)
    logger("  Found " + str(len(after_genes)) + " gene models")
    before_groups = _group_by_locus(before_genes)
    after_groups = _group_by_locus(after_genes)
    before_seqs = _seqs_from_groups(before_groups)
    after_seqs = _seqs_from_groups(after_groups)
    common_seqs = before_seqs & after_seqs
    if not common_seqs:
        logger("  FATAL: No common seqids between before and after!")
        return None
    logger("  Common seqids: " + str(len(common_seqs)))
    reciprocal_pairs = []
    containment_pairs = []
    diagnostics = {}
    weak_rejected = {"before": set(), "after": set()}
    for key, before_list in before_groups.items():
        seqid = key.split("\u0000")[0]
        if seqid not in after_seqs:
            continue
        after_list = after_groups.get(key, [])
        if not before_list or not after_list:
            continue
        pairs = _find_overlapping_pairs(
            before_list, after_list, min_reciprocal,
            "reciprocal" if overlap_mode == "hybrid" else overlap_mode,
            diagnostics, weak_rejected,
        )
        if overlap_mode == "hybrid":
            reciprocal_pairs.extend(pairs)
            containment_pairs.extend(
                _find_overlapping_pairs(
                    before_list, after_list, min_reciprocal, "containment",
                    None, None,
                )
            )
            continue
        reciprocal_pairs.extend(pairs)
    reciprocal_pair_keys = set()
    pruned_containment_bridge_edges = 0
    if overlap_mode == "hybrid":
        prune_result = _prune_containment_bridge_edges(
            containment_pairs, reciprocal_pairs
        )
        graph_pairs = prune_result.pairs
        pruned_containment_bridge_edges = prune_result.pruned_count
        for pair in graph_pairs:
            reciprocal_pair_keys.add((pair.before.gene_id, pair.after.gene_id))
        logger(
            "  Found " + str(len(reciprocal_pairs))
            + " strict reciprocal candidate pairs"
        )
        logger(
            "  Found " + str(len(containment_pairs))
            + " containment candidate pairs"
        )
        logger(
            "  Pruned weak bridge edges between strong 1:1 anchors: "
            + str(pruned_containment_bridge_edges)
        )
    else:
        graph_pairs = reciprocal_pairs
        logger("  Found " + str(len(graph_pairs)) + " candidate matching pairs")
    graph_resolved = _resolve_matches(graph_pairs, before_genes, after_genes)
    weak_one_to_one = []
    if overlap_mode == "hybrid":
        resolved = _ResolvedMatches()
        for pair in graph_resolved.syntenic:
            key = (pair.before.gene_id, pair.after.gene_id)
            if key in reciprocal_pair_keys:
                resolved.syntenic.append(pair)
                continue
            weak_one_to_one.append(pair)
        resolved.split.extend(graph_resolved.split)
        resolved.merge.extend(graph_resolved.merge)
        resolved.complex.extend(graph_resolved.complex)
        resolved.novel.extend(graph_resolved.novel)
        resolved.deleted.extend(graph_resolved.deleted)
    else:
        resolved = graph_resolved
    no_overlap_counts = _count_no_overlap_loci(before_genes, after_genes)
    strict_novel = []
    strict_deleted = []
    unresolved_novel = []
    unresolved_deleted = []
    if overlap_mode == "hybrid":
        strict_novel.extend(resolved.novel)
        strict_deleted.extend(resolved.deleted)
        for pair in weak_one_to_one:
            unresolved_deleted.append(pair.before)
            unresolved_novel.append(pair.after)
    else:
        weak_before = weak_rejected.get("before", set())
        weak_after = weak_rejected.get("after", set())
        for gene in resolved.novel:
            if gene.gene_id in weak_after:
                unresolved_novel.append(gene)
                continue
            strict_novel.append(gene)
        for gene in resolved.deleted:
            if gene.gene_id in weak_before:
                unresolved_deleted.append(gene)
                continue
            strict_deleted.append(gene)
    change_log = []
    syntenic_by_subtype = {}
    attribute_counts = {key: 0 for key in SYNTENIC_ATTRIBUTE_KEYS}
    representative = _summarize_representative_transcript_changes(
        resolved.syntenic
    )
    for pair in resolved.syntenic:
        subtype = _classify_syntenic_change(
            pair.before, pair.after, boundary_tol, cds_change_pct, utr_change_pct
        )
        syntenic_by_subtype[subtype] = syntenic_by_subtype.get(subtype, 0) + 1
        attrs = _compute_syntenic_attributes(
            pair.before, pair.after, boundary_tol, cds_change_pct, utr_change_pct
        )
        for key, value in attrs.items():
            if not value:
                continue
            attribute_counts[key] = attribute_counts.get(key, 0) + 1
        change_log.append(
            _make_change_log_row(pair.before, pair.after, "syntenic", subtype)
        )
    for event in resolved.split:
        for after in event.afters:
            change_log.append(
                _make_change_log_row(
                    event.before, after, "split",
                    "split_into_" + str(len(event.afters)),
                )
            )
    for event in resolved.merge:
        for before in event.befores:
            change_log.append(
                _make_change_log_row(
                    before, event.after, "merge",
                    "merge_from_" + str(len(event.befores)),
                )
            )
    for event in resolved.complex:
        for pair in event.edge_pairs:
            change_log.append(
                _make_change_log_row(
                    pair.before, pair.after, "complex",
                    "complex_" + str(len(event.befores)) + "x"
                    + str(len(event.afters)),
                )
            )
    for gene in strict_novel:
        change_log.append(_make_change_log_row(None, gene, "novel", "new_gene"))
    for gene in strict_deleted:
        change_log.append(
            _make_change_log_row(gene, None, "deleted", "lost_gene")
        )
    for gene in unresolved_novel:
        change_log.append(
            _make_change_log_row(
                None, gene, "unresolved_overlap_after", "weak_overlap_new_gene"
            )
        )
    for gene in unresolved_deleted:
        change_log.append(
            _make_change_log_row(
                gene, None, "unresolved_overlap_before", "weak_overlap_lost_gene"
            )
        )
    summary = {}
    summary["gene_scope"] = gene_scope
    summary["overlap_mode"] = overlap_mode
    summary["overlap_threshold"] = min_reciprocal
    summary["boundary_tolerance_bp"] = boundary_tol
    summary["cds_change_threshold"] = cds_change_pct
    summary["utr_change_threshold"] = utr_change_pct
    summary["candidate_pairs"] = (
        len(reciprocal_pairs) if overlap_mode == "hybrid" else len(graph_pairs)
    )
    summary["same_strand_overlaps"] = diagnostics.get("same_strand_overlaps", 0)
    summary["containment_pairs_filtered_by_reciprocal"] = diagnostics.get(
        "containment_pairs_filtered_by_reciprocal", 0
    )
    summary["containment_candidate_pairs"] = (
        len(containment_pairs) if overlap_mode == "hybrid" else ""
    )
    summary["containment_bridge_edges_pruned"] = pruned_containment_bridge_edges
    summary["total_before_genes"] = len(before_genes)
    summary["total_after_genes"] = len(after_genes)
    summary["syntenic_total"] = len(resolved.syntenic)
    exact_count = attribute_counts.get("exact", 0)
    summary["changed_before_genes"] = len(before_genes) - exact_count
    summary["changed_before_pct"] = (
        0.0
        if not before_genes
        else float(len(before_genes) - exact_count) / float(len(before_genes)) * 100.0
    )
    summary["changed_after_genes"] = len(after_genes) - exact_count
    summary["changed_after_pct"] = (
        0.0
        if not after_genes
        else float(len(after_genes) - exact_count) / float(len(after_genes)) * 100.0
    )
    for key, value in no_overlap_counts.items():
        summary[key] = value
    for key, value in representative.items():
        summary[key] = value
    rep_pairs = representative.get("rep_transcript_pairs", 0)
    rep_changed = representative.get("rep_structural_changed", 0)
    summary["rep_structural_changed_pct"] = (
        0.0 if rep_pairs == 0 else float(rep_changed) / float(rep_pairs) * 100.0
    )
    summary["split_events"] = len(resolved.split)
    summary["merge_events"] = len(resolved.merge)
    summary["complex_events"] = len(resolved.complex)
    summary["unresolved_overlap_after_genes"] = len(unresolved_novel)
    summary["unresolved_overlap_before_genes"] = len(unresolved_deleted)
    summary["novel_genes"] = len(strict_novel)
    summary["deleted_genes"] = len(strict_deleted)
    for key in SYNTENIC_ATTRIBUTE_KEYS:
        summary["one_to_one_" + key] = attribute_counts.get(key, 0)
    for subtype, value in syntenic_by_subtype.items():
        summary["syntenic_" + subtype] = value
    summary["before_in_splits"] = len(resolved.split)
    summary["before_in_merges"] = sum(
        len(event.befores) for event in resolved.merge
    )
    summary["before_in_complex"] = sum(
        len(event.befores) for event in resolved.complex
    )
    summary["after_in_splits"] = sum(
        len(event.afters) for event in resolved.split
    )
    summary["after_in_merges"] = len(resolved.merge)
    summary["after_in_complex"] = sum(
        len(event.afters) for event in resolved.complex
    )
    return {"summary": summary, "change_log": change_log}


# ---------------------------------------------------------------------------
# Track export (StructAnnoCompareTrackExport.writeAnnotationChangesBed)

def _clean_value(value, missing=""):
    if value is None:
        return missing
    text = str(value).strip()
    return missing if not text else text


def _safe_token(value):
    text = _clean_value(value, "NA")
    return re.sub(r"[^A-Za-z0-9_.:-]+", "_", text)


def _parse_int(value):
    text = _clean_value(value, "")
    if not text:
        return 0
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return int(value)
    return int(float(text))


def _interval_from_row(row, prefix):
    start = _parse_int(row.get(prefix + "_start"))
    end = _parse_int(row.get(prefix + "_end"))
    if start <= 0 or end < start:
        return None
    return (start, end)


def _event_interval(row):
    intervals = []
    before = _interval_from_row(row, "before")
    if before is not None:
        intervals.append(before)
    after = _interval_from_row(row, "after")
    if after is not None:
        intervals.append(after)
    if not intervals:
        raise ValueError("Row has no valid before/after interval")
    minimum = intervals[0][0]
    maximum = intervals[0][1]
    for interval in intervals:
        minimum = min(minimum, interval[0])
        maximum = max(maximum, interval[1])
    return minimum, maximum


def _write_annotation_changes_bed(path, change_log):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        for row in change_log:
            seqid = _clean_value(row.get("seqid"), "NA")
            strand = _clean_value(row.get("strand"), ".")
            start, end = _event_interval(row)
            bed_start = start - 1
            bed_end = end
            match_type = _clean_value(row.get("match_type"), "unknown")
            name = (
                _safe_token(row.get("match_type")) + "|"
                + _safe_token(row.get("change_subtype")) + "|"
                + _safe_token(row.get("before_gene")) + "->"
                + _safe_token(row.get("after_gene"))
            )
            color = _MATCH_TYPE_COLORS.get(match_type, _DEFAULT_COLOR)
            handle.write(
                "\t".join(
                    (
                        seqid,
                        str(bed_start),
                        str(bed_end),
                        name,
                        "0",
                        strand,
                        str(bed_start),
                        str(bed_end),
                        color,
                    )
                )
            )
            handle.write("\n")


# ---------------------------------------------------------------------------
# Curation tables (StructAnnoCompareTables single-run writers)

def _as_int(value):
    if value is None or str(value) == "":
        return 0
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return int(value)
    return int(float(str(value)))


def _string_value(value, default):
    if value is None:
        return default
    text = _value_str(value)
    return default if text == "" else text


def _file_name(path):
    return "" if path is None else Path(path).name


def _format_ratio(count, denominator):
    percent = 0.0 if denominator == 0 else float(count) / float(denominator) * 100.0
    return _java_fixed2(percent) + "% (" + str(count) + "/" + str(denominator) + ")"


def _build_curation_summary_row(summary, before_gff, after_gff):
    total_before = _as_int(summary.get("total_before_genes"))
    total_after = _as_int(summary.get("total_after_genes"))
    rep_exon_changed = (
        _as_int(summary.get("rep_exon_count_changed"))
        + _as_int(summary.get("rep_exon_boundary_changed_same_count"))
    )
    return {
        "input_file_1": _file_name(before_gff),
        "input_file_2": _file_name(after_gff),
        "deleted_loci": _as_int(summary.get("no_overlap_before_loci")),
        "new_loci": _as_int(summary.get("no_overlap_after_loci")),
        "split_events": _as_int(summary.get("split_events")),
        "merge_events": _as_int(summary.get("merge_events")),
        "exon_changes_in_file_1": _format_ratio(rep_exon_changed, total_before),
        "exon_changes_in_file_2": _format_ratio(rep_exon_changed, total_after),
    }


def _build_curation_core_metrics_row(summary, species_id, species_label,
                                     before_gff, after_gff):
    total_before = _as_int(summary.get("total_before_genes"))
    total_after = _as_int(summary.get("total_after_genes"))
    rep_exon_changed = (
        _as_int(summary.get("rep_exon_count_changed"))
        + _as_int(summary.get("rep_exon_boundary_changed_same_count"))
    )
    return {
        "species_id": species_id,
        "Species": species_id if not species_label or not species_label.strip() else species_label,
        "total_before_genes": total_before,
        "total_after_genes": total_after,
        "changed_before_genes": _as_int(summary.get("changed_before_genes")),
        "changed_before_pct": _string_value(summary.get("changed_before_pct"), "0"),
        "changed_after_genes": _as_int(summary.get("changed_after_genes")),
        "changed_after_pct": _string_value(summary.get("changed_after_pct"), "0"),
        "new_loci_no_overlap": _as_int(summary.get("no_overlap_after_loci")),
        "deleted_loci_no_overlap": _as_int(summary.get("no_overlap_before_loci")),
        "split_events": _as_int(summary.get("split_events")),
        "merge_events": _as_int(summary.get("merge_events")),
        "rep_transcript_pairs": _as_int(summary.get("rep_transcript_pairs")),
        "rep_structural_changed": _as_int(summary.get("rep_structural_changed")),
        "rep_structural_changed_pct": _string_value(
            summary.get("rep_structural_changed_pct"), "0"
        ),
        "rep_exon_changed": rep_exon_changed,
        "rep_exon_changed_before_pct": (
            0.0
            if total_before == 0
            else float(rep_exon_changed) / float(total_before) * 100.0
        ),
        "rep_exon_changed_after_pct": (
            0.0
            if total_after == 0
            else float(rep_exon_changed) / float(total_after) * 100.0
        ),
        "rep_exon_count_changed": _as_int(summary.get("rep_exon_count_changed")),
        "rep_exon_boundary_changed_same_count": _as_int(
            summary.get("rep_exon_boundary_changed_same_count")
        ),
        "rep_cds_count_changed": _as_int(summary.get("rep_cds_count_changed")),
        "rep_cds_boundary_changed_same_count": _as_int(
            summary.get("rep_cds_boundary_changed_same_count")
        ),
    }


def _curation_summary_column_info_rows():
    return [
        {
            "column": "input_file_1",
            "description": "File name of the original annotation input.",
        },
        {
            "column": "input_file_2",
            "description": "File name of the revised annotation input.",
        },
        {
            "column": "deleted_loci",
            "description": (
                "Number of loci in input_file_1 with no feature overlap in "
                "input_file_2."
            ),
        },
        {
            "column": "new_loci",
            "description": (
                "Number of loci in input_file_2 with no feature overlap in "
                "input_file_1."
            ),
        },
        {
            "column": "split_events",
            "description": (
                "Number of non-1:1 events where one input_file_1 locus maps "
                "to multiple input_file_2 loci."
            ),
        },
        {
            "column": "merge_events",
            "description": (
                "Number of non-1:1 events where multiple input_file_1 loci "
                "map to one input_file_2 locus."
            ),
        },
        {
            "column": "exon_changes_in_file_1",
            "description": (
                "Representative-transcript exon changes formatted as percent "
                "(changed loci / total input_file_1 loci)."
            ),
        },
        {
            "column": "exon_changes_in_file_2",
            "description": (
                "Representative-transcript exon changes formatted as percent "
                "(changed loci / total input_file_2 loci)."
            ),
        },
    ]


# ---------------------------------------------------------------------------
# Run-name inference and the public entry point

def _infer_name(before):
    file_name = Path(before).name
    index = file_name.find(".before")
    if index >= 0:
        return file_name[:index]
    last_dot = file_name.rfind(".")
    return file_name[:last_dot] if last_dot > 0 else file_name


def _resolve_run_name(configured_name, before):
    if configured_name is not None and configured_name.strip():
        return configured_name.strip()
    return _infer_name(before)


def struct_compare(before_gff, after_gff, out_dir, run_name=None,
                   reciprocal_overlap=0.5, boundary_tol=10,
                   cds_change_pct=0.1, utr_change_pct=0.1,
                   gene_scope="mrna", overlap_mode="hybrid", log=None):
    """Port of StructAnnoCompareService.run() with generateVisualization=false."""
    if before_gff is None:
        raise ValueError("Before GFF/GFF3 file is required.")
    if after_gff is None:
        raise ValueError("After GFF/GFF3 file is required.")
    if out_dir is None:
        raise ValueError("Output directory is required.")
    before = Path(before_gff)
    after = Path(after_gff)
    if not before.is_file():
        raise ValueError("Before file not found: " + str(before))
    if not after.is_file():
        raise ValueError("After file not found: " + str(after))
    name = _resolve_run_name(run_name, before)
    logger = log if log is not None else (lambda message: None)
    logger("============================================================")
    logger("Run name: " + name)
    logger("  Before: " + str(before))
    logger("  After:  " + str(after))
    logger("  Gene scope: " + str(gene_scope))
    logger("  Overlap mode: " + str(overlap_mode))
    logger("  Reciprocal overlap threshold: " + _value_str(reciprocal_overlap))
    logger("  Generate visualization: False")
    logger("============================================================")
    result = _compare_annotations(
        before, after, reciprocal_overlap, boundary_tol, cds_change_pct,
        utr_change_pct, gene_scope, overlap_mode, logger,
    )
    if result is None:
        raise ValueError(
            "No common seqids between before and after annotation files."
        )
    output_dir = Path(out_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_path = output_dir / (name + "_change_summary.csv")
    change_log_path = output_dir / (name + "_change_log.csv")
    _write_csv(summary_path, list(result["summary"].keys()), [result["summary"]])
    _write_csv(change_log_path, CHANGE_LOG_COLUMNS, result["change_log"])
    tracks_dir = output_dir / "tracks"
    tracks_dir.mkdir(parents=True, exist_ok=True)
    annotation_changes_bed_path = tracks_dir / (name + "_annotation_changes.bed")
    _write_annotation_changes_bed(
        annotation_changes_bed_path, result["change_log"]
    )
    logger("Annotation changes BED saved: " + str(annotation_changes_bed_path))
    curation_summary_path = output_dir / "curation_summary_table.csv"
    curation_summary_columns_path = output_dir / "curation_summary_table_columns.csv"
    _write_csv(
        curation_summary_path, CURATION_SUMMARY_COLUMNS,
        [_build_curation_summary_row(result["summary"], before, after)],
    )
    _write_csv(
        curation_summary_columns_path, CURATION_SUMMARY_COLUMN_INFO_COLUMNS,
        _curation_summary_column_info_rows(),
    )
    curation_core_metrics_path = output_dir / "curation_core_metrics.csv"
    _write_csv(
        curation_core_metrics_path, CURATION_CORE_COLUMNS,
        [
            _build_curation_core_metrics_row(
                result["summary"], name, name, before, after
            )
        ],
    )
    logger("Summary saved: " + str(summary_path))
    logger(
        "Change log saved: " + str(change_log_path) + " ("
        + str(len(result["change_log"])) + " entries)"
    )
    logger("Curation summary saved: " + str(curation_summary_path))
    logger(
        "Curation summary columns saved: " + str(curation_summary_columns_path)
    )
    logger("Curation core metrics saved: " + str(curation_core_metrics_path))
    return {
        "run_name": name,
        "change_log_entries": len(result["change_log"]),
        "summary_path": summary_path,
        "change_log_path": change_log_path,
        "annotation_changes_bed_path": annotation_changes_bed_path,
        "curation_summary_table_path": curation_summary_path,
        "curation_summary_columns_path": curation_summary_columns_path,
        "curation_core_metrics_path": curation_core_metrics_path,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GxfStructCompareController(GxfPageController):
    def setup(self):
        self.before_entry = self.builder.get_object("before_gxf_entry")
        self.before_btn = self.builder.get_object("before_gxf_btn")
        self.after_entry = self.builder.get_object("after_gxf_entry")
        self.after_btn = self.builder.get_object("after_gxf_btn")
        self.output_entry = self.builder.get_object("output_dir_entry")
        self.output_btn = self.builder.get_object("output_dir_btn")
        self.run_name_entry = self.builder.get_object("run_name_entry")
        self.reciprocal_entry = self.builder.get_object("reciprocal_entry")
        self.boundary_entry = self.builder.get_object("boundary_entry")
        self.cds_entry = self.builder.get_object("cds_change_entry")
        self.utr_entry = self.builder.get_object("utr_change_entry")
        self.scope_combo = self.builder.get_object("gene_scope_combo")
        self.overlap_combo = self.builder.get_object("overlap_mode_combo")

        for btn, entry in (
            (self.before_btn, self.before_entry),
            (self.after_btn, self.after_entry),
        ):
            bind_file_chooser(
                btn, entry, self.window,
                mode="open", title="Select GFF3 File",
            )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="folder", title="Select Output Directory",
        )
        for entry, is_output in (
            (self.before_entry, False),
            (self.after_entry, False),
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

    @staticmethod
    def _number(entry, label, cast, default):
        text = entry.get_text().strip()
        if not text:
            return default
        try:
            return cast(text)
        except ValueError:
            raise ValueError(f"{label} is not a valid number: {text}")

    def _on_run_clicked(self, btn):
        before = self.before_entry.get_text().strip()
        after = self.after_entry.get_text().strip()
        out_dir = self.output_entry.get_text().strip()
        if not before or not os.path.isfile(before):
            self._append_log(
                f"[GXFStructCompare] Error: before GFF3 file not found: "
                f"{before or '(not set)'}"
            )
            return
        if not after or not os.path.isfile(after):
            self._append_log(
                f"[GXFStructCompare] Error: after GFF3 file not found: "
                f"{after or '(not set)'}"
            )
            return
        try:
            reciprocal = self._number(
                self.reciprocal_entry, "Reciprocal overlap", float, 0.5
            )
            boundary = self._number(
                self.boundary_entry, "Boundary tolerance", int, 10
            )
            cds_change = self._number(
                self.cds_entry, "CDS change threshold", float, 0.1
            )
            utr_change = self._number(
                self.utr_entry, "UTR change threshold", float, 0.1
            )
        except ValueError as error:
            self._append_log(f"[GXFStructCompare] Error: {error}")
            return
        if not out_dir:
            out_dir = os.path.join(
                os.path.dirname(before) or ".",
                os.path.splitext(os.path.basename(before))[0]
                + "_structCompare",
            )
        run_name = self.run_name_entry.get_text().strip() or None
        scope = self.scope_combo.get_active_id() or "mrna"
        overlap = self.overlap_combo.get_active_id() or "hybrid"

        self._append_log(
            f"[GXFStructCompare] Starting: {before} vs {after} -> {out_dir}"
        )
        self._append_log(
            f"[GXFStructCompare] scope={scope} overlap={overlap} "
            f"reciprocal={reciprocal} boundary={boundary} "
            f"cds={cds_change} utr={utr_change}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFStructCompare] Error: {error}")
                self._set_result(f"# GXF Struct. Anno. Compare\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFStructCompare] Finished: {stats['change_log_entries']} "
                f"change-log entries."
            )
            for key in (
                "summary_path", "change_log_path",
                "annotation_changes_bed_path", "curation_summary_table_path",
                "curation_summary_columns_path",
                "curation_core_metrics_path",
            ):
                self._append_log(f"[GXFStructCompare] Output: {stats[key]}")
            self._set_result(
                "# GXF Struct. Anno. Compare\n"
                f"Before: {before}\n"
                f"After: {after}\n"
                f"Run name: {stats['run_name']}\n"
                f"Gene scope: {scope}\n"
                f"Overlap mode: {overlap}\n"
                f"Change-log entries: {stats['change_log_entries']}\n"
                "\nOutput files:\n"
                f"  {stats['summary_path']}\n"
                f"  {stats['change_log_path']}\n"
                f"  {stats['annotation_changes_bed_path']}\n"
                f"  {stats['curation_summary_table_path']}\n"
                f"  {stats['curation_summary_columns_path']}\n"
                f"  {stats['curation_core_metrics_path']}\n"
            )

        self.run_in_background(
            lambda: struct_compare(
                before, after, out_dir, run_name=run_name,
                reciprocal_overlap=reciprocal, boundary_tol=boundary,
                cds_change_pct=cds_change, utr_change_pct=utr_change,
                gene_scope=scope, overlap_mode=overlap,
                log=self._append_log,
            ),
            done,
        )

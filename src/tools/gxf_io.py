# gxf_io.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GFF3/GTF reading, conversion and writing that mirrors TBtools'
# GXFReader / Gff3Writer / GtfWriter / GXFWriter / GXFconverter, so the GXF
# tools can reproduce TBtools output byte for byte.

import re

GFF3 = "GFF3"
GTF = "GTF"

_GENE_FLAG = re.compile(r"gene", re.IGNORECASE)
_MRNA_FLAG = re.compile(r"(?:mRNA)|(?:transcript\b)", re.IGNORECASE)
_EXON_FLAG = re.compile(r"exon", re.IGNORECASE)
_CDS_FLAG = re.compile(r"CDS", re.IGNORECASE)
_UTR_FLAG = re.compile(r"UTR", re.IGNORECASE)


class GxfRecord:
    """One GFF3/GTF line with ordered attributes."""

    __slots__ = (
        "chr", "source", "feature", "start", "end", "score", "strand",
        "phase", "attributes", "original",
    )

    def __init__(self):
        self.chr = ""
        self.source = ""
        self.feature = ""
        self.start = ""
        self.end = ""
        self.score = ""
        self.strand = ""
        self.phase = ""
        self.attributes = {}
        self.original = ""

    def copy(self):
        record = GxfRecord()
        for name in self.__slots__:
            value = getattr(self, name)
            if name == "attributes":
                value = {key: list(values) for key, values in value.items()}
            setattr(record, name, value)
        return record


def _add_unique(values, value):
    if value not in values:
        values.append(value)


def split_masked(text, delimiter, quote='"'):
    """Split like TBtools StringTools.maskedSplit (ignores delimiters in quotes)."""
    parts = []
    current = []
    in_quote = False
    index = 0
    pattern = re.compile(delimiter)
    while index < len(text):
        char = text[index]
        if char == quote:
            in_quote = not in_quote
            current.append(char)
            index += 1
            continue
        if not in_quote:
            match = pattern.match(text, index)
            if match and match.end() > index:
                parts.append("".join(current))
                current = []
                index = match.end()
                continue
        current.append(char)
        index += 1
    parts.append("".join(current))
    return parts


def parse_gff3_attributes(attribute):
    if attribute.startswith('"') and attribute.endswith('"') and len(attribute) >= 2:
        attribute = attribute[1:-1]
    attributes = {}
    previous = ""
    for chunk in attribute.split(";"):
        if not chunk:
            continue
        if "=" in chunk:
            name, value = chunk.split("=", 1)
            name = name.strip()
            values = []
            for item in value.split(","):
                _add_unique(values, item.strip())
            attributes[name] = values
            previous = name
        elif previous and previous in attributes:
            _add_unique(attributes[previous], chunk)
    return attributes


def parse_gtf_attributes(attribute):
    attributes = {}
    for chunk in split_masked(attribute, r"\s*;\s*"):
        chunk = chunk.strip()
        if not chunk:
            continue
        key, _, value = chunk.partition(" ")
        if value == "":
            continue
        value = re.sub(r'^"', "", value)
        value = re.sub(r'"$', "", value)
        attributes[key] = [value]
    return attributes


def detect_gxf_type(path_or_text):
    """Return GFF3, GTF or None, mirroring GussorOfGtfAndGff.predictFileType."""
    if isinstance(path_or_text, str) and (
        "\n" in path_or_text or "\t" in path_or_text or ";" in path_or_text
    ):
        lines = path_or_text.splitlines()
    else:
        with open(path_or_text, "r", encoding="utf-8", errors="replace") as handle:
            lines = handle.read().splitlines()
    for line in lines:
        if not line or line.startswith("#") or not line.strip():
            continue
        columns = line.split("\t")
        if len(columns) < 9:
            continue
        first_flag = columns[8].split(";")[0]
        return GFF3 if "=" in first_flag else GTF
    return None


def iter_gxf(path_or_text, gxf_type=None):
    """Yield GxfRecord for every non-comment line."""
    if isinstance(path_or_text, str) and (
        "\n" in path_or_text or "\t" in path_or_text
    ):
        lines = path_or_text.splitlines()
    else:
        with open(path_or_text, "r", encoding="utf-8", errors="replace") as handle:
            lines = handle.read().splitlines()
    if gxf_type is None:
        gxf_type = detect_gxf_type(path_or_text)
    parser = parse_gff3_attributes if gxf_type == GFF3 else parse_gtf_attributes
    for line in lines:
        if not line or line.startswith("#") or not line.strip():
            continue
        columns = line.split("\t")
        if len(columns) < 8:
            continue
        record = GxfRecord()
        record.chr = columns[0]
        record.source = columns[1]
        record.feature = columns[2]
        start, end = columns[3], columns[4]
        if not start or not end:
            continue
        if float(start) > float(end):
            start, end = end, start
        record.start = start
        record.end = end
        record.score = columns[5]
        record.strand = columns[6]
        record.phase = columns[7]
        record.attributes = parser(columns[8]) if len(columns) >= 9 else {}
        record.original = line
        yield record


def gtf_to_gff(record):
    """In-place GTF -> GFF3 attribute conversion (TBtools GXFconverter)."""
    attributes = record.attributes
    feature = record.feature
    if _GENE_FLAG.fullmatch(feature):
        if "gene_id" in attributes:
            attributes["ID"] = attributes.pop("gene_id")
    elif _MRNA_FLAG.search(feature):
        record.feature = "mRNA"
        parent_hit = False
        for key in ("gene_id", "geneID", "gene_name"):
            if not parent_hit and key in attributes:
                values = attributes.pop(key)
                attributes.setdefault("Parent", [])
                for value in values:
                    _add_unique(attributes["Parent"], value)
                parent_hit = True
        if "transcript_id" in attributes:
            attributes["ID"] = attributes.pop("transcript_id")
    elif (
        _EXON_FLAG.search(feature)
        or _CDS_FLAG.search(feature)
        or _UTR_FLAG.search(feature)
        or re.search("stop_codon", feature, re.IGNORECASE)
        or re.search("start_codon", feature, re.IGNORECASE)
    ):
        if "transcript_id" in attributes:
            attributes["Parent"] = attributes.pop("transcript_id")
        elif _EXON_FLAG.search(feature):
            if "transcriptId" in attributes:
                attributes["Parent"] = attributes.pop("transcriptId")
        elif _CDS_FLAG.search(feature):
            if "proteinId" in attributes:
                attributes["Parent"] = attributes.pop("proteinId")
        else:
            if "transcriptId" in attributes:
                attributes["Parent"] = attributes.pop("transcriptId")
            elif "proteinId" in attributes:
                attributes["Parent"] = attributes.pop("proteinId")
            elif "name" in attributes:
                values = attributes.pop("name")
                attributes.setdefault("Parent", [])
                for value in values:
                    _add_unique(attributes["Parent"], value)


def gff_to_gtf(record):
    """In-place GFF3 -> GTF attribute conversion (TBtools GXFconverter)."""
    attributes = record.attributes
    feature = record.feature
    if _GENE_FLAG.fullmatch(feature):
        if "ID" in attributes:
            attributes["gene_id"] = attributes.pop("ID")
    elif _MRNA_FLAG.fullmatch(feature):
        if "Parent" in attributes:
            attributes["gene_id"] = attributes.pop("Parent")
        if "ID" in attributes:
            attributes["transcript_id"] = attributes.pop("ID")
    elif (
        _EXON_FLAG.fullmatch(feature)
        or _CDS_FLAG.fullmatch(feature)
        or _UTR_FLAG.search(feature)
    ):
        if "Parent" in attributes:
            attributes["transcript_id"] = attributes.pop("Parent")


def _record_columns(record):
    return [
        record.chr, record.source, record.feature, record.start, record.end,
        record.score, record.strand, record.phase,
    ]


def format_gff3_record(record):
    line = "\t".join(_record_columns(record)) + "\t"
    chunks = []
    for key, values in record.attributes.items():
        chunks.append(key + "=" + ",".join(values))
    return line + ";".join(chunks).rstrip("\t")


def format_gtf_record(record, quoted=False):
    line = "\t".join(_record_columns(record)) + "\t"
    chunks = []
    for key, values in record.attributes.items():
        value = ",".join(values)
        if quoted:
            chunks.append(key + ' "' + value + '";')
        else:
            chunks.append(key + " " + value + ";")
    joined = "".join(chunks)
    if joined.endswith(";"):
        joined = joined[:-1]
    return line + joined


def format_record(record, gxf_type, quoted=True):
    if gxf_type == GFF3:
        return format_gff3_record(record)
    return format_gtf_record(record, quoted=quoted)


def write_records(path, records, gxf_type, header=False, quoted=True):
    with open(path, "w", encoding="utf-8") as handle:
        if header and gxf_type == GFF3:
            handle.write("##gff-version 3\n")
        for record in records:
            handle.write(format_record(record, gxf_type, quoted=quoted) + "\n")
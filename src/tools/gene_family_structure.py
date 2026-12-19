# gene_family_structure.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Gene family gene-structure error detection (GSAQ) -- a native Python port of
# TBtools' StructureAlnQualityUtils.process() pipeline together with the
# com.example.cli scoring classes (GeneAnnotationScorer, GeneAnnotationAnalyzer,
# GeneAnnotationUtility, GenePostProcessor, GeneQualityScorer,
# HomologousGeneComparator and the model/* classes).
#
# Pipeline (same order as TBtools):
#   1. extract one CDS FASTA record per transcript from the genome + GFF3/GTF
#      (GXF2NonCodingCDS.getCDSFiles -> ExtractFeaturefromGFF3andGenome /
#      ExtractFeaturefromGTFandGenome),
#   2. optionally keep only the FASTA IDs listed in a text file,
#   3. translate with Translater (standard code, '*' stops, trailing partial
#      codon ignored),
#   4. self-DIAMOND blastp search (outfmt 6, evalue 0.001, 25 target sequences),
#   5. score the annotation (GeneAnnotationScorer.scoreGeneAnnotations) and
#      return the comprehensive summary.
#
# The scoring core follows the Java code literally, including its quirks:
#   * only feature type "mRNA" (case-insensitive) seeds a gene, so GTF input
#     extracts CDS/proteins but produces an empty final table,
#   * the intermediate *_quality_distribution.tab is written first and parsed
#     back, so the quality scores are computed from the *formatted* values,
#   * GenePostProcessor maps column 16 to the DTW score and column 17 to the CDS
#     count similarity (the analyzer's edit-distance column), leaving total
#     length and edit-distance similarity at 0.0,
#   * gene grouping and CDS-ID iteration use Java HashMap/HashSet ordering,
#     which is reproduced so tied quality scores keep TBtools' row order.

import math
import os
import re
import shutil
import subprocess
import tempfile

_GFF3 = "GFF3"
_GTF = "GTF"
_SEP = "#TBtools#"

_MIN_SEQUENCE_IDENTITY = 25.0
_HIGH_QUALITY_THRESHOLD = 80.0
_MEDIUM_QUALITY_THRESHOLD = 50.0
_MAX_GENE_PAIRS = -1

_DIAMOND_EVALUE = 0.001
_DIAMOND_HITS = 25

# TBtools Translater uses the standard genetic code (standardCodes.csv, T and U).
_AAS = "FFLLSSSSYY**CC*W" "LLLLPPPPHHQQRRRR" "IIIMTTTTNNKKSSRR" "VVVVAAAADDEEGGGG"
_BASE1 = "TTTTTTTTTTTTTTTT" "CCCCCCCCCCCCCCCC" "AAAAAAAAAAAAAAAA" "GGGGGGGGGGGGGGGG"
_BASE2 = "TTTTCCCCAAAAGGGG" * 4
_BASE3 = "TCAG" * 16
_CODON_TABLE = {}
for _b1, _b2, _b3, _aa in zip(_BASE1, _BASE2, _BASE3, _AAS):
    _CODON_TABLE[_b1 + _b2 + _b3] = _aa
    _CODON_TABLE[_b1.replace("T", "U") + _b2.replace("T", "U") + _b3.replace("T", "U")] = _aa
del _b1, _b2, _b3, _aa


# ---------------------------------------------------------------------------
# Java collection-order emulation
# ---------------------------------------------------------------------------

class _JavaHashOrder:
    """Iteration order of java.util.HashMap / java.util.HashSet for String keys.

    HashMap (no-arg constructor) lazily allocates a 16-slot table, doubles it
    when size exceeds 0.75 * capacity and walks buckets from 0 upwards, each
    bucket in insertion order.  Reproducing that order matters because the
    quality table sorts equal scores with a stable sort on top of HashMap
    iteration order.
    """

    __slots__ = ("_capacity", "_threshold", "_buckets", "_size", "_seen")

    def __init__(self):
        self._capacity = 0
        self._threshold = 0
        self._buckets = None
        self._size = 0
        self._seen = set()

    @staticmethod
    def _hash(key):
        value = 0
        for char in key:
            value = (value * 31 + ord(char)) & 0xFFFFFFFF
        if value >= 0x80000000:
            value -= 0x100000000
        spread = (value ^ ((value & 0xFFFFFFFF) >> 16)) & 0xFFFFFFFF
        return spread

    def _resize(self):
        if self._capacity == 0:
            new_capacity = 16
        else:
            new_capacity = self._capacity * 2
        new_buckets = [[] for _ in range(new_capacity)]
        if self._buckets is not None:
            for bucket in self._buckets:
                for key in bucket:
                    new_buckets[self._hash(key) & (new_capacity - 1)].append(key)
        self._capacity = new_capacity
        self._threshold = int(new_capacity * 0.75)
        self._buckets = new_buckets

    def add(self, key):
        if key in self._seen:
            return
        if self._buckets is None or self._size + 1 > self._threshold:
            self._resize()
        self._buckets[self._hash(key) & (self._capacity - 1)].append(key)
        self._seen.add(key)
        self._size += 1

    def keys(self):
        if self._buckets is None:
            return []
        keys = []
        for bucket in self._buckets:
            keys.extend(bucket)
        return keys


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _read_text(path):
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as handle:
        return handle.read()


def _read_java_lines(path):
    """Read lines the way java.io.BufferedReader.readLine() does."""
    return _read_text(path).splitlines()


def _split_file_lines(path):
    """Read a file the way Files.readString(...).split("\\n") does."""
    return _read_text(path).split("\n")


def _java_div(numerator, denominator):
    if denominator == 0:
        if numerator == 0:
            return float("nan")
        return float("inf") if numerator > 0 else float("-inf")
    return numerator / denominator


def _java_fmt1(value):
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "Infinity" if value > 0 else "-Infinity"
    return "%.1f" % value


def _wrap60(sequence):
    sequence = re.sub(r"[\n\r \t]", "", sequence)
    if not sequence:
        return ""
    return "\n".join(sequence[index:index + 60]
                     for index in range(0, len(sequence), 60))


_COMPLEMENT = {
    "A": "T", "a": "t", "T": "A", "t": "a",
    "C": "G", "c": "g", "G": "C", "g": "c",
    "U": "A", "u": "a",
}


def _revcomp(sequence):
    """Fasta.getRevAndComp() against a reversed sequence (TBtools semantics)."""
    result = []
    for char in reversed(sequence):
        mapped = _COMPLEMENT.get(char)
        if mapped is not None:
            result.append(mapped)
        elif char in "\n\r ":
            continue
        elif char.islower():
            result.append("n")
        else:
            result.append("N")
    return "".join(result)


# ---------------------------------------------------------------------------
# GFF3/GTF parsing (GXFReader + attribute parsers)
# ---------------------------------------------------------------------------

def _predict_file_type(path):
    for line in _read_java_lines(path):
        if line.startswith("#") or not line.strip() or len(line.split("\t")) < 9:
            continue
        first_flag = line.split("\t")[8].split(";")[0]
        return _GFF3 if "=" in first_flag else _GTF
    raise ValueError("TBtools can not decide whether input file is GFF3 or GTF format....")


def _masked_split(text, pattern, masked_char='"'):
    masked = []
    in_masked_region = False
    for char in text:
        if char == masked_char:
            in_masked_region = not in_masked_region
            masked.append("_")
        elif in_masked_region:
            masked.append("_")
        else:
            masked.append(char)
    regex = re.compile(pattern)
    parts = []
    previous_end = 0
    for match in regex.finditer("".join(masked)):
        parts.append(text[previous_end:match.start()])
        previous_end = match.end()
    parts.append(text[previous_end:])
    return parts


def _parse_gff3_attributes(attribute):
    attributes = {}
    text = attribute
    if text.startswith('"') and text.endswith('"') and len(text) >= 2:
        text = text[1:-1]
    previous_key = ""
    for chunk in text.split(";"):
        if not chunk:
            continue
        if "=" in chunk:
            key, value_text = chunk.split("=", 1)
            key = key.strip()
            values = []
            for value in value_text.split(","):
                value = value.strip()
                if value not in values:
                    values.append(value)
            attributes[key] = values
            previous_key = key
        else:
            if previous_key not in attributes:
                raise ValueError("Parent key is Empty")
            value = chunk.strip()
            if value not in attributes[previous_key]:
                attributes[previous_key].append(value)
    return attributes


def _parse_gtf_attributes(attribute):
    attributes = {}
    for chunk in _masked_split(attribute, r"\s*;\s*"):
        chunk = chunk.strip()
        if not chunk:
            continue
        key_and_value = chunk.split(None, 1)
        if len(key_and_value) < 2:
            raise ValueError("Invalid GTF attribute: %s" % chunk)
        key = key_and_value[0]
        value = key_and_value[1]
        value = re.sub(r'^"', "", value, count=1)
        value = re.sub(r'"$', "", value, count=1)
        attributes[key] = [value]
    return attributes


def _iter_gxf_records(path, file_type):
    """Yield the records GXFReader.getNext() would return."""
    for line in _read_java_lines(path):
        if line.startswith("#") or not line.strip():
            continue
        columns = line.split("\t")
        if len(columns) < 8:
            raise ValueError(
                "Invalid GFF3/GTF line (expected at least 8 tab-separated "
                "columns): %s" % line)
        start_text, end_text = columns[3], columns[4]
        try:
            start_value = float(start_text)
            end_value = float(end_text)
        except ValueError:
            raise ValueError(
                "Invalid GFF3/GTF start/end coordinate: %s" % line) from None
        if start_value > end_value:
            start_text, end_text = end_text, start_text
        try:
            start = int(start_text)
            end = int(end_text)
        except ValueError:
            raise ValueError(
                "Invalid GFF3/GTF start/end coordinate: %s" % line) from None
        attributes = {}
        if len(columns) >= 9:
            try:
                if file_type == _GFF3:
                    attributes = _parse_gff3_attributes(columns[8])
                else:
                    attributes = _parse_gtf_attributes(columns[8])
            except (ValueError, KeyError):
                attributes = {}
        yield {
            "chr": columns[0],
            "feature": columns[2],
            "start": start,
            "end": end,
            "strand": columns[6],
            "attrs": attributes,
        }


# ---------------------------------------------------------------------------
# Genome FASTA reading
# ---------------------------------------------------------------------------

def _genome_sequences(path):
    """Ordered {first header token: (full header, sequence)} like the .fai map."""
    sequences = {}
    current_header = None
    chunks = []

    def flush():
        if current_header is None:
            return
        sequence = re.sub(r"[ \t]", "", "".join(chunks))
        token = current_header.split()[0] if current_header.split() else ""
        sequences[token] = (current_header, sequence)

    for line in _read_java_lines(path):
        if not line.strip() or line.startswith("#"):
            continue
        if line.startswith(">"):
            flush()
            current_header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line)
    flush()
    return sequences


def _genome_slice(sequence, start, end):
    """SeqExtracterAccordingFAindex.getOneFastaSubSeq(name, start-1, end)."""
    begin = start - 1
    if begin < 0:
        begin = 0
    if begin > len(sequence):
        raise ValueError(
            "Feature start %d is beyond the chromosome length %d." % (start, len(sequence)))
    return sequence[begin:min(end, len(sequence))]


# ---------------------------------------------------------------------------
# GXF2NonCodingCDS.getCDSFiles
# ---------------------------------------------------------------------------

def _predict_ids(records, file_type, gff_path):
    feature_keys = _JavaHashOrder()
    tags = {}
    for record in records:
        feature = record["feature"]
        if feature not in tags:
            tags[feature] = []
            feature_keys.add(feature)
        for key in record["attrs"]:
            entry = feature + "\t" + key
            if entry not in tags[feature]:
                tags[feature].append(entry)
    feature_id = None
    uniq_id = None
    for feature in feature_keys.keys():
        if not feature.lower() == "cds":
            continue
        feature_id = feature
        for feature_and_key in tags[feature]:
            key = feature_and_key.split("\t", 1)[1]
            if file_type == _GFF3:
                if key.lower() == "parent":
                    uniq_id = key
            else:
                if key.lower() == "transcript_id":
                    uniq_id = key
    if feature_id is None or uniq_id is None:
        raise ValueError(
            "Annotation file of %s do not posses CDS<=>Parent/transcript_id."
            % gff_path)
    return feature_id, uniq_id


def _extract_cds_records(gff_path, genome_path):
    """Return [(transcript_id, strand, sequence)] in TBtools output order."""
    file_type = _predict_file_type(gff_path)
    records = list(_iter_gxf_records(gff_path, file_type))
    feature_id, uniq_id = _predict_ids(records, file_type, gff_path)

    id_to_features = {}
    chr_to_ids = {}
    for record in records:
        if record["feature"] != feature_id:
            continue
        attrs = record["attrs"]
        if uniq_id not in attrs:
            continue
        values = attrs[uniq_id]
        if not values:
            continue
        identifier = values[0]
        if file_type == _GFF3:
            identifier = record["chr"] + _SEP + identifier
            display_id = identifier.split(_SEP)[1]
        else:
            display_id = identifier
        info = (record["start"], record["end"], record["strand"])
        id_to_features.setdefault(identifier, []).append(info)
        chr_ids = chr_to_ids.setdefault(record["chr"], _JavaHashOrder())
        chr_ids.add(identifier)

    genome = _genome_sequences(genome_path)
    out = []
    for token, (_header, sequence) in genome.items():
        if token not in chr_to_ids:
            continue
        for identifier in chr_to_ids[token].keys():
            features = id_to_features[identifier]
            if not features:
                continue
            if file_type == _GFF3:
                display_id = identifier.split(_SEP)[1]
            else:
                display_id = identifier
            features.sort(key=lambda item: item[0])
            strand = "-" if features[0][2] == "-" else "+"
            pieces = [_genome_slice(sequence, start, end)
                      for start, end, _strand in features]
            cds = "".join(pieces)
            if strand == "-":
                cds = _revcomp(cds)
            out.append((display_id, strand, cds))
    return out


def _cds_fasta_text(records, cds_list_path=None, cds_ids=None):
    if cds_ids is not None:
        selected = [(identifier, strand, sequence)
                    for identifier, strand, sequence in records
                    if identifier in cds_ids]
        if not selected:
            raise ValueError(
                "!!!! Input CDS List match no ID in extracted CDS File.\n"
                "Please Check the Input Files. !!!!")
        blocks = [">%s\n%s\n" % (identifier, re.sub(r"\s+", "", sequence))
                  for identifier, _strand, sequence in selected]
    else:
        blocks = [">%s\t%s\t\n%s\n" % (identifier, strand, _wrap60(sequence))
                  for identifier, strand, sequence in records]
    return "".join(blocks)


def _read_cds_id_set(cds_list_path):
    if not os.path.isfile(cds_list_path):
        raise ValueError("Input CDS list file not found: %s" % cds_list_path)
    return set(_read_java_lines(cds_list_path))


def _translate(sequence):
    sequence = sequence.upper()
    amino_acids = []
    for index in range(0, len(sequence) - 2, 3):
        amino_acids.append(_CODON_TABLE.get(sequence[index:index + 3], "X"))
    return "".join(amino_acids)


def _translate_fasta_text(cds_text):
    records = _parse_fasta_text(cds_text)
    blocks = [">%s\n%s\n" % (identifier, _translate(sequence))
              for identifier, sequence in records]
    return "".join(blocks)


def _parse_fasta_text(text):
    records = []
    identifier = None
    chunks = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        if line.startswith(">"):
            if identifier is not None:
                records.append((identifier, re.sub(r"\s+", "", "".join(chunks))))
            header = line[1:].strip()
            identifier = header.split()[0] if header.split() else ""
            chunks = []
        elif identifier is not None:
            chunks.append(line)
    if identifier is not None:
        records.append((identifier, re.sub(r"\s+", "", "".join(chunks))))
    return records


# ---------------------------------------------------------------------------
# DIAMOND (DiamondWrapper.compare)
# ---------------------------------------------------------------------------

def _run_diamond(protein_path, work_dir, threads):
    executable = shutil.which("diamond")
    if executable is None:
        raise ValueError(
            "DIAMOND executable not found on PATH. Install diamond or make it "
            "available before running this tool.")
    db_name = "query.link"
    query_name = "query.link"
    out_name = "hits.tsv"
    makedb = [
        executable, "makedb",
        "--threads", str(threads),
        "--db", db_name,
        "--in", db_name,
    ]
    # Seed the database input with the protein FASTA.
    with open(protein_path, "r", encoding="utf-8") as source:
        protein_text = source.read()
    with open(os.path.join(work_dir, db_name), "w", encoding="utf-8") as handle:
        handle.write(protein_text)
    result = run_process(makedb, cwd=work_dir, capture_output=True, text=True)
    if result.returncode != 0:
        raise ValueError("DIAMOND makedb failed (exit=%d): %s"
                         % (result.returncode, (result.stderr or result.stdout).strip()))
    blastp = [
        executable, "blastp",
        "--outfmt", "6",
        "--threads", str(threads),
        "--max-target-seqs", str(_DIAMOND_HITS),
        "-e", "0.001",
        "--db", db_name,
        "--query", query_name,
        "--out", out_name,
    ]
    result = run_process(blastp, cwd=work_dir, capture_output=True, text=True)
    if result.returncode != 0:
        raise ValueError("DIAMOND blastp failed (exit=%d): %s"
                         % (result.returncode, (result.stderr or result.stdout).strip()))
    return os.path.join(work_dir, out_name)


# ---------------------------------------------------------------------------
# Scoring: GeneAnnotationAnalyzer
# ---------------------------------------------------------------------------

class _Gene:
    __slots__ = ("gene_id", "chromosome", "start", "end", "strand", "cds")

    def __init__(self, gene_id, chromosome, start, end, strand):
        self.gene_id = gene_id
        self.chromosome = chromosome
        self.start = start
        self.end = end
        self.strand = strand
        self.cds = []

    @property
    def gene_type(self):
        if len(self.cds) == 1:
            return "SINGLE_EXON"
        if len(self.cds) > 1:
            return "MULTI_EXON"
        return "SINGLETON"


class _CDS:
    __slots__ = ("start", "end", "phase")

    def __init__(self, start, end, phase):
        self.start = start
        self.end = end
        self.phase = phase

    @property
    def length(self):
        return self.end - self.start + 1


def _extract_attribute(attributes, name):
    for attr in attributes.split(";"):
        if attr.startswith(name + "="):
            return attr[len(name) + 1:]
    return None


def _load_gene_structures(gff_path):
    genes = {}
    parsed = []
    cds_counters = {}
    for line in _split_file_lines(gff_path):
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        feature_type = parts[2].lower()
        if feature_type == "mrna":
            gene_id = _extract_attribute(parts[8], "ID")
            if gene_id is None:
                continue
            try:
                gene = _Gene(gene_id, parts[0], int(parts[3]), int(parts[4]),
                             parts[6])
            except ValueError:
                raise ValueError(
                    "Invalid mRNA coordinate in line: %s" % line) from None
            genes[gene_id] = gene
            cds_counters[gene_id] = 0
            continue
        if feature_type != "cds":
            continue
        parent_id = _extract_attribute(parts[8], "Parent")
        if parent_id is None or parent_id not in genes:
            continue
        try:
            phase = int(parts[7])
        except ValueError:
            raise ValueError(
                "Invalid CDS phase value '%s' in line: %s" % (parts[7], line)) from None
        try:
            start = int(parts[3])
            end = int(parts[4])
        except ValueError:
            raise ValueError(
                "Invalid CDS coordinate in line: %s" % line) from None
        cds_counters[parent_id] += 1
        genes[parent_id].cds.append(_CDS(start, end, phase))
    for gene in genes.values():
        if gene.cds:
            parsed.append(gene)
    return genes, parsed


def _load_homologous_pairs(diamond_path, genes):
    pairs = []
    pair_count = 0
    for line in _split_file_lines(diamond_path):
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 12:
            continue
        query_gene = parts[0]
        subject_gene = parts[1]
        try:
            identity = float(parts[2])
            alignment_length = int(parts[3])
            mismatches = int(parts[4])
            gap_opens = int(parts[5])
            query_start = int(parts[6])
            query_end = int(parts[7])
            subject_start = int(parts[8])
            subject_end = int(parts[9])
        except ValueError:
            continue
        e_value = parts[10]
        try:
            bit_score = float(parts[11])
        except ValueError:
            continue
        if query_gene == subject_gene or identity < _MIN_SEQUENCE_IDENTITY:
            continue
        query_gene_obj = genes.get(query_gene)
        subject_gene_obj = genes.get(subject_gene)
        if query_gene_obj is None or subject_gene_obj is None:
            continue
        if not query_gene_obj.cds or not subject_gene_obj.cds:
            continue
        pair_count += 1
        pairs.append({
            "pair_id": "pair_%03d" % pair_count,
            "reference": query_gene_obj,
            "query": subject_gene_obj,
            "identity": identity,
            "alignment_length": alignment_length,
            "mismatches": mismatches,
            "gap_opens": gap_opens,
            "query_start": query_start,
            "query_end": query_end,
            "subject_start": subject_start,
            "subject_end": subject_end,
            "e_value": e_value,
            "bit_score": bit_score,
        })
        if _MAX_GENE_PAIRS > 0 and len(pairs) >= _MAX_GENE_PAIRS:
            break
    return pairs


def _java_remainder(value, divisor):
    return value - int(value / divisor) * divisor


def _phase_consistent(cds, next_cds):
    if next_cds is None:
        return True
    return _java_remainder(cds.length - cds.phase, 3) == next_cds.phase


def _levenshtein_int(a, b):
    rows = len(a) + 1
    cols = len(b) + 1
    dp = [[0] * cols for _ in range(rows)]
    for i in range(rows):
        dp[i][0] = i
    for j in range(cols):
        dp[0][j] = j
    for i in range(1, rows):
        for j in range(1, cols):
            if a[i - 1] == b[j - 1]:
                dp[i][j] = dp[i - 1][j - 1]
            else:
                dp[i][j] = 1 + min(dp[i - 1][j], dp[i][j - 1], dp[i - 1][j - 1])
    return dp[rows - 1][cols - 1]


def _levenshtein_str(a, b):
    rows = len(a) + 1
    cols = len(b) + 1
    dp = [[0] * cols for _ in range(rows)]
    for i in range(rows):
        dp[i][0] = i
    for j in range(cols):
        dp[0][j] = j
    for i in range(1, rows):
        for j in range(1, cols):
            if a[i - 1] == b[j - 1]:
                dp[i][j] = dp[i - 1][j - 1]
            else:
                dp[i][j] = 1 + min(dp[i - 1][j], dp[i][j - 1], dp[i - 1][j - 1])
    return dp[rows - 1][cols - 1]


def _structure_count_similarity(ref, query):
    if not ref and not query:
        return 0.0
    ref_count = len(ref)
    query_count = len(query)
    if ref_count == query_count:
        return 1.0
    similarity = 1.0 - abs(ref_count - query_count) / float(max(ref_count, query_count))
    return max(0.0, similarity)


def _dtw_alignment(ref, query):
    ref_len = len(ref)
    query_len = len(query)
    infinity = float("inf")
    dtw = [[0.0] * (query_len + 1) for _ in range(ref_len + 1)]
    for i in range(1, ref_len + 1):
        dtw[i][0] = infinity
    for j in range(1, query_len + 1):
        dtw[0][j] = infinity
    dtw[0][0] = 0.0
    for i in range(1, ref_len + 1):
        for j in range(1, query_len + 1):
            cost = abs(ref[i - 1] - query[j - 1]) / float(max(ref[i - 1], query[j - 1]))
            dtw[i][j] = cost + min(dtw[i - 1][j], dtw[i][j - 1], dtw[i - 1][j - 1])
    max_possible_distance = ref_len + query_len
    return max(0.0, 1.0 - dtw[ref_len][query_len] / max_possible_distance)


def _length_pattern_similarity(ref, query):
    if not ref or not query:
        return 0.0
    return _dtw_alignment([cds.length for cds in ref],
                          [cds.length for cds in query])


def _total_length_similarity(ref, query):
    ref_total = 0
    for cds in ref:
        ref_total += cds.length
    query_total = 0
    for cds in query:
        query_total += cds.length
    if ref_total == 0 and query_total == 0:
        return 0.0
    return min(ref_total, query_total) / float(max(ref_total, query_total))


def _phase_pattern_similarity(ref_phases, query_phases):
    max_len = max(len(ref_phases), len(query_phases))
    if max_len == 0:
        return 1.0
    distance = _levenshtein_int(ref_phases, query_phases)
    return max(0.0, 1.0 - distance / float(max_len))


def _phase_transition_similarity(ref, query):
    min_size = min(len(ref), len(query))
    if min_size <= 1:
        return 1.0
    consistent = 0
    total = min_size - 1
    for index in range(total):
        ref_consistent = _phase_consistent(ref[index], ref[index + 1])
        query_consistent = _phase_consistent(query[index], query[index + 1])
        if ref_consistent == query_consistent:
            consistent += 1
    return consistent / float(total) if total > 0 else 1.0


def _codon_phase_similarity(ref, query):
    if not ref or not query:
        return 0.0
    pattern = _phase_pattern_similarity([cds.phase for cds in ref],
                                        [cds.phase for cds in query])
    transition = _phase_transition_similarity(ref, query)
    return (pattern + transition) / 2.0


def _categorize_length(length):
    if length < 100:
        return "S"
    if length < 300:
        return "M"
    if length < 600:
        return "L"
    return "X"


def _structure_pattern(cds_list):
    pattern = []
    for cds in cds_list:
        pattern.append(_categorize_length(cds.length))
        pattern.append(str(cds.phase))
    return "".join(pattern)


def _structural_edit_distance_similarity(ref, query):
    ref_pattern = _structure_pattern(ref)
    query_pattern = _structure_pattern(query)
    distance = _levenshtein_str(ref_pattern, query_pattern)
    max_len = max(len(ref_pattern), len(query_pattern))
    similarity = 1.0 - distance / float(max_len) if max_len > 0 else 1.0
    return max(0.0, similarity)


def _special_case_adjustment(ref_gene, query_gene):
    adjustment = 0.0
    if ref_gene.gene_type == "SINGLE_EXON" and query_gene.gene_type == "SINGLE_EXON":
        adjustment += 0.05
    if ref_gene.gene_type == "SINGLETON" or query_gene.gene_type == "SINGLETON":
        adjustment -= 0.1
    return adjustment


def _compare_homologs(ref_gene, query_gene):
    ref = ref_gene.cds
    query = query_gene.cds
    structure_count = _structure_count_similarity(ref, query)
    length_pattern = _length_pattern_similarity(ref, query)
    total_length = _total_length_similarity(ref, query)
    codon_phase = _codon_phase_similarity(ref, query)
    edit_distance = _structural_edit_distance_similarity(ref, query)
    adjustment = _special_case_adjustment(ref_gene, query_gene)
    overall = (structure_count * 0.15
               + length_pattern * 0.25
               + total_length * 0.15
               + codon_phase * 0.3
               + edit_distance * 0.15
               + adjustment) * 100.0
    return {
        "overall": overall,
        "structure_count": structure_count,
        "length_pattern": length_pattern,
        "total_length": total_length,
        "codon_phase": codon_phase,
        "edit_distance": edit_distance,
    }


def _perform_similarity_analysis(pairs):
    results = []
    for pair in pairs:
        score = _compare_homologs(pair["reference"], pair["query"])
        overall = score["overall"]
        if overall >= _HIGH_QUALITY_THRESHOLD:
            category = "HIGH"
        elif overall >= _MEDIUM_QUALITY_THRESHOLD:
            category = "MEDIUM"
        else:
            category = "LOW"
        results.append({
            "pair_id": pair["pair_id"],
            "query_gene": pair["reference"].gene_id,
            "subject_gene": pair["query"].gene_id,
            "sequence_identity": pair["identity"],
            "alignment_length": pair["alignment_length"],
            "mismatches": pair["mismatches"],
            "gap_opens": pair["gap_opens"],
            "query_start": pair["query_start"],
            "query_end": pair["query_end"],
            "subject_start": pair["subject_start"],
            "subject_end": pair["subject_end"],
            "e_value": pair["e_value"],
            "bit_score": pair["bit_score"],
            "overall": overall,
            "category": category,
            "codon_phase": score["codon_phase"],
            "length_pattern": score["length_pattern"],
            "edit_distance": score["edit_distance"],
        })
    return results


def _write_quality_distribution_tab(path, results):
    lines = ["PairID\tQueryGene\tSubjectGene\tSequenceIdentity\tAlignmentLength\t"
             "Mismatches\tGapOpens\tQueryStart\tQueryEnd\tSubjectStart\t"
             "SubjectEnd\tEValue\tBitScore\tOverallSimilarity\tQualityCategory\t"
             "CodonPhaseScore\tLengthPatternScore\tEditDistanceScore"]
    for result in results:
        lines.append("%s\t%s\t%s\t%.2f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%.1f\t"
                     "%.2f\t%s\t%.3f\t%.3f\t%.3f"
                     % (result["pair_id"], result["query_gene"], result["subject_gene"],
                        result["sequence_identity"], result["alignment_length"],
                        result["mismatches"], result["gap_opens"],
                        result["query_start"], result["query_end"],
                        result["subject_start"], result["subject_end"],
                        result["e_value"], result["bit_score"],
                        result["overall"], result["category"],
                        result["codon_phase"], result["length_pattern"],
                        result["edit_distance"]))
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write("\n".join(lines) + "\n")
    return path


def _generate_reports(base_name, results):
    total_pairs = len(results)
    high_count = 0
    medium_count = 0
    low_count = 0
    total_similarity = 0.0
    for result in results:
        total_similarity += result["overall"]
        if result["category"] == "HIGH":
            high_count += 1
        elif result["category"] == "MEDIUM":
            medium_count += 1
        else:
            low_count += 1
    average_similarity = total_similarity / total_pairs if total_pairs else 0.0

    summary_path = base_name + "_summary.txt"
    summary_lines = [
        "Gene Annotation Quality Analysis - Summary Report",
        "================================================",
        "",
        "Total Pairs: %d" % total_pairs,
        "Average Similarity: %.2f%%" % average_similarity,
        "",
        "Quality Distribution:",
        "  High Quality Pairs: %d (%s%%)" % (
            high_count, _java_fmt1(_java_div(100.0 * high_count, total_pairs))),
        "  Medium Quality Pairs: %d (%s%%)" % (
            medium_count, _java_fmt1(_java_div(100.0 * medium_count, total_pairs))),
        "  Low Quality Pairs: %d (%s%%)" % (
            low_count, _java_fmt1(_java_div(100.0 * low_count, total_pairs))),
        "",
        "Configuration Parameters:",
        "  CDS as Exon Mode: Disabled",
        "  Minimum Sequence Identity: %.1f%%" % _MIN_SEQUENCE_IDENTITY,
        "  High Quality Threshold: %.1f%%" % _HIGH_QUALITY_THRESHOLD,
        "  Medium Quality Threshold: %.1f%%" % _MEDIUM_QUALITY_THRESHOLD,
    ]
    with open(summary_path, "w", encoding="utf-8", newline="") as handle:
        handle.write("\n".join(summary_lines) + "\n")

    detailed_path = base_name + "_detailed_results.txt"
    detailed_lines = [
        "Gene Annotation Quality Analysis - Detailed Report",
        "=================================================",
        "",
    ]
    for result in results:
        detailed_lines.extend([
            "Pair ID: %s" % result["pair_id"],
            "Gene Pair: %s <-> %s" % (result["query_gene"], result["subject_gene"]),
            "Overall Similarity: %.2f%% (%s Quality)" % (
                result["overall"], result["category"]),
            "Codon Phase Score: %.3f" % result["codon_phase"],
            "Length Pattern Score: %.3f" % result["length_pattern"],
            "Edit Distance Score: %.3f" % result["edit_distance"],
            "----------------------------------------",
        ])
    with open(detailed_path, "w", encoding="utf-8", newline="") as handle:
        handle.write("\n".join(detailed_lines) + "\n")

    high_path = base_name + "_high_quality_pairs.txt"
    high_results = [result for result in results if result["category"] == "HIGH"]
    high_results.sort(key=lambda item: item["overall"], reverse=True)
    high_lines = [
        "High Quality Gene Pairs Analysis",
        "===============================",
        "Total High Quality Pairs: %d" % len(high_results),
        "",
        "Top 20 Highest Quality Pairs:",
        "PairID\tQueryGene\tSubjectGene\tSimilarity",
        "-" * 60,
    ]
    for result in high_results[:20]:
        high_lines.append("%s\t%s\t%s\t%.2f%%" % (
            result["pair_id"], result["query_gene"], result["subject_gene"],
            result["overall"]))
    with open(high_path, "w", encoding="utf-8", newline="") as handle:
        handle.write("\n".join(high_lines) + "\n")

    return {
        "tab": base_name + "_quality_distribution.tab",
        "summary": summary_path,
        "detailed": detailed_path,
        "high_quality": high_path,
    }


# ---------------------------------------------------------------------------
# Scoring: GenePostProcessor + GeneQualityScorer
# ---------------------------------------------------------------------------

def _parse_e_value(text):
    if text == "N/A" or not text.strip():
        return 1.0
    try:
        value = float(text)
    except ValueError:
        return 1.0
    return 1.0e-300 if value == 0.0 else value


def _parse_quality_distribution_file(path):
    lines = _read_java_lines(path)
    if not lines:
        raise ValueError("Empty file: %s" % path)
    headers = lines[0].split("\t")
    if len(headers) < 15:
        raise ValueError(
            "Invalid header format. Expected at least 15 columns, found: %d"
            % len(headers))
    stats = []
    for line in lines[1:]:
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 15:
            continue
        stat = {
            "pair_id": parts[0],
            "query_gene": parts[1],
            "subject_gene": parts[2],
            "sequence_identity": _parse_double(parts[3], 0.0),
            "alignment_length": _parse_int(parts[4], 0),
            "mismatches": _parse_int(parts[5], 0),
            "gap_opens": _parse_int(parts[6], 0),
            "query_start": _parse_int(parts[7], 0),
            "query_end": _parse_int(parts[8], 0),
            "subject_start": _parse_int(parts[9], 0),
            "subject_end": _parse_int(parts[10], 0),
            "e_value": _parse_e_value(parts[11]),
            "bit_score": _parse_double(parts[12], 0.0),
            "overall": _parse_double(parts[13], 0.0),
            "category": parts[14],
            "codon_phase": _parse_double(parts[15], 0.0) if len(parts) > 15 else 0.0,
            "dtw": _parse_double(parts[16], 0.0) if len(parts) > 16 else 0.0,
            "cds_count": _parse_double(parts[17], 0.0) if len(parts) > 17 else 0.0,
            "total_length": _parse_double(parts[18], 0.0) if len(parts) > 18 else 0.0,
            "edit_distance": _parse_double(parts[19], 0.0) if len(parts) > 19 else 0.0,
        }
        stats.append(stat)
    return stats


def _parse_double(value, default):
    try:
        return float(value)
    except ValueError:
        return default


def _parse_int(value, default):
    try:
        return int(value)
    except ValueError:
        return default


def _average(values):
    if not values:
        return 0.0
    total = 0.0
    for value in values:
        total += value
    return total / len(values)


def _normalize_percentage(percentage):
    return min(percentage / 100.0, 1.0)


def _normalize_bit_score(bit_score):
    return min(bit_score / 1000.0, 1.0)


def _normalize_e_value(e_value):
    if e_value <= 1.0e-200:
        return 1.0
    if e_value >= 1.0e-10:
        return 0.0
    log_e_value = math.log10(e_value)
    log_min = math.log10(1.0e-200)
    log_max = math.log10(1.0e-10)
    return max(0.0, (log_max - log_e_value) / (log_max - log_min))


def _calculate_composite_score(pairs):
    if not pairs:
        return 0.0
    avg_identity = _average([pair["sequence_identity"] for pair in pairs])
    avg_bit_score = _average([pair["bit_score"] for pair in pairs])
    positive_e_values = [pair["e_value"] for pair in pairs if pair["e_value"] > 0.0]
    avg_e_value = _average(positive_e_values) if positive_e_values else 1.0e-10
    avg_overall = _average([pair["overall"] for pair in pairs])
    avg_codon = _average([pair["codon_phase"] for pair in pairs])
    avg_dtw = _average([pair["dtw"] for pair in pairs])
    avg_edit = _average([pair["edit_distance"] for pair in pairs])
    avg_cds_count = _average([pair["cds_count"] for pair in pairs])
    avg_total_length = _average([pair["total_length"] for pair in pairs])
    if positive_e_values:
        best_e_value = min(positive_e_values)
    else:
        best_e_value = 1.0e-10
    low_quality_count = 0
    for pair in pairs:
        if pair["category"] == "LOW":
            low_quality_count += 1
    quality_penalty = low_quality_count / float(len(pairs))

    seq_id_score = _normalize_percentage(avg_identity) * 0.15
    bit_score_norm = _normalize_bit_score(avg_bit_score) * 0.1
    e_value_norm = _normalize_e_value(best_e_value) * 0.1
    overall_sim_score = _normalize_percentage(avg_overall) * 0.15
    codon_phase_norm = avg_codon * 0.15
    dtw_score_norm = avg_dtw * 0.08
    edit_dist_norm = avg_edit * 0.12
    cds_count_norm = avg_cds_count * 0.08
    total_length_norm = avg_total_length * 0.07
    if len(pairs) < 5:
        hit_count_adjustment = -0.15
    elif len(pairs) < 10:
        hit_count_adjustment = -0.05
    else:
        hit_count_adjustment = min(len(pairs) / 20.0, 0.05)
    quality_adjustment = -quality_penalty * 0.1
    composite = (seq_id_score + bit_score_norm + e_value_norm + overall_sim_score
                 + codon_phase_norm + dtw_score_norm + edit_dist_norm
                 + cds_count_norm + total_length_norm + hit_count_adjustment
                 + quality_adjustment)
    return max(0.0, min(composite, 1.0))


def _calculate_gene_quality_scores(stats):
    groups = _JavaHashOrder()
    grouped = {}
    for stat in stats:
        gene = stat["query_gene"]
        if gene not in grouped:
            grouped[gene] = []
            groups.add(gene)
        grouped[gene].append(stat)
    results = []
    for gene in groups.keys():
        pairs = grouped[gene]
        results.append({
            "query_gene": gene,
            "quality_score": _calculate_composite_score(pairs),
            "pair_count": len(pairs),
            "pairs": pairs,
        })
    results.sort(key=lambda item: item["quality_score"], reverse=True)
    return results


def _write_gene_quality_results(path, results):
    lines = ["QueryGene\tQualityScore\tPairCount\tRank"]
    for index, result in enumerate(results):
        lines.append("%s\t%.6f\t%d\t%d" % (
            result["query_gene"], result["quality_score"],
            result["pair_count"], index + 1))
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# Summary text (GeneAnnotationScorer.ScoringResults.printComprehensiveSummary)
# ---------------------------------------------------------------------------

def _build_comprehensive_summary(results, total_genes, average_score,
                                 generated, output_path):
    lines = [
        "",
        "=== Comprehensive Gene Annotation Scoring Results ===",
        "Input Files: GFF3 + Diamond alignment results",
        "Total Query Genes Analyzed: %d" % total_genes,
        "Average Quality Score: %.4f" % average_score,
        "",
    ]
    if results:
        top = results[0]
        bottom = results[-1]
        high = 0
        medium = 0
        low = 0
        for result in results:
            score = result["quality_score"]
            if score >= 0.7:
                high += 1
            elif score >= 0.4:
                medium += 1
            else:
                low += 1
        lines.extend([
            "Highest Quality Gene: %s (Score: %.4f, Pairs: %d)" % (
                top["query_gene"], top["quality_score"], top["pair_count"]),
            "Lowest Quality Gene: %s (Score: %.4f, Pairs: %d)" % (
                bottom["query_gene"], bottom["quality_score"], bottom["pair_count"]),
            "",
            "Quality Distribution:",
            "  High Quality (\u22650.7): %d genes (%s%%)" % (
                high, _java_fmt1(100.0 * high / total_genes) if total_genes else "NaN"),
            "  Medium Quality (0.4-0.7): %d genes (%s%%)" % (
                medium, _java_fmt1(100.0 * medium / total_genes) if total_genes else "NaN"),
            "  Low Quality (<0.4): %d genes (%s%%)" % (
                low, _java_fmt1(100.0 * low / total_genes) if total_genes else "NaN"),
        ])
    lines.extend([
        "",
        "Generated Files:",
        "- Detailed similarity analysis: %s" % generated["tab"],
        "- Final gene quality rankings: %s" % output_path,
    ])
    if generated.get("summary"):
        lines.append("- Summary report: %s" % generated["summary"])
    if generated.get("detailed"):
        lines.append("- Detailed analysis report: %s" % generated["detailed"])
    return "\n".join(lines) + "\n"


def _build_results_summary_text(results):
    if not results:
        return "No results to display."
    lines = [
        "",
        "=== Gene Quality Scoring Results ===",
        "Total Query Genes: %d" % len(results),
        "Average Quality Score: %.4f" % _average(
            [result["quality_score"] for result in results]),
    ]
    best = results[0]
    worst = results[-1]
    lines.extend([
        "Highest Quality Gene: %s (Score: %.4f, Pairs: %d)" % (
            best["query_gene"], best["quality_score"], best["pair_count"]),
        "Lowest Quality Gene: %s (Score: %.4f, Pairs: %d)" % (
            worst["query_gene"], worst["quality_score"], worst["pair_count"]),
        "",
        "Score Distribution:",
    ])
    high = 0
    medium = 0
    low = 0
    for result in results:
        score = result["quality_score"]
        if score >= 0.7:
            high += 1
        elif score >= 0.4:
            medium += 1
        else:
            low += 1
    count = float(len(results))
    lines.extend([
        "  High (\u22650.7): %d genes (%.1f%%)" % (high, 100.0 * high / count),
        "  Medium (0.4-0.7): %d genes (%.1f%%)" % (medium, 100.0 * medium / count),
        "  Low (<0.4): %d genes (%.1f%%)" % (low, 100.0 * low / count),
        "",
        "Top 10 Quality Genes:",
        "Rank\tGene ID\t\tQuality Score\tPair Count",
        "-" * 55,
    ])
    for index, result in enumerate(results[:10]):
        lines.append("%d\t%s\t%.4f\t\t%d" % (
            index + 1, result["query_gene"], result["quality_score"],
            result["pair_count"]))
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

def assess_structure(gff_path, genome_path, cds_list_path=None, out_table=None,
                     threads=2, log=None):
    """Gene family gene-structure error detection (TBtools StructureAlnQualityUtils).

    Extracts per-transcript CDS from ``genome_path`` + ``gff_path`` (GFF3 or
    GTF), optionally restricts the extracted records to the whole-line IDs in
    ``cds_list_path``, translates them, runs a self-DIAMOND blastp comparison
    and scores the annotation.  The GSAQ table is written to ``out_table``;
    as in TBtools, the intermediate ``*_quality_distribution.tab``, summary,
    detailed and high-quality report files are written next to it.

    Returns a dict with ``table_path``, ``records``, ``high``, ``medium``,
    ``low``, ``top_quality_gene``, ``lowest_quality_gene`` and ``summary``.
    """
    def emit(message):
        if log is not None:
            log(message)

    if out_table is None:
        raise ValueError("An output GSAQ table path is required (out_table).")
    if not gff_path or not os.path.isfile(gff_path):
        raise ValueError("GFF3/GTF annotation file not found: %s" % (gff_path,))
    if not genome_path or not os.path.isfile(genome_path):
        raise ValueError("Genome FASTA file not found: %s" % (genome_path,))
    if cds_list_path is not None and not os.path.isfile(cds_list_path):
        raise ValueError("Input CDS list file not found: %s" % cds_list_path)
    try:
        threads = int(threads)
    except (TypeError, ValueError):
        raise ValueError("threads must be a positive integer") from None
    if threads < 1:
        raise ValueError("threads must be a positive integer")

    emit("Extracting CDS sequences from the annotation and genome...")
    records = _extract_cds_records(gff_path, genome_path)
    if not records:
        raise ValueError(
            "No CDS sequences could be extracted from the annotation and "
            "genome. Please check that the CDS Parent/transcript_id values "
            "and chromosome names match the genome.")
    cds_ids = _read_cds_id_set(cds_list_path) if cds_list_path is not None else None
    cds_text = _cds_fasta_text(records, cds_list_path, cds_ids)
    selected_count = (len(records) if cds_ids is None
                      else sum(1 for record in records if record[0] in cds_ids))
    emit("Extracted %d CDS sequence(s)." % selected_count)

    protein_text = _translate_fasta_text(cds_text)
    emit("Translated CDS sequences to protein.")

    emit("Running DIAMOND self comparison (blastp, outfmt 6, evalue 0.001, "
         "max target sequences %d)..." % _DIAMOND_HITS)
    with tempfile.TemporaryDirectory(prefix="gntools_gsaq_") as work_dir:
        protein_path = os.path.join(work_dir, "proteins.fasta")
        with open(protein_path, "w", encoding="utf-8", newline="") as handle:
            handle.write(protein_text)
        diamond_path = _run_diamond(protein_path, work_dir, threads)

        emit("DIAMOND search finished; scoring the gene annotation...")
        emit("=== Gene Annotation Quality Scoring Workflow ===")
        emit("GFF3 File: %s" % gff_path)
        emit("Diamond File: %s" % diamond_path)
        emit("Output File: %s" % out_table)
        emit("")

        genes, parsed_genes = _load_gene_structures(gff_path)
        emit("Parsed %d genes, %d contain CDS sequences." % (len(genes), len(parsed_genes)))
        pairs = _load_homologous_pairs(diamond_path, genes)
        emit("Successfully loaded %d homologous gene pairs." % len(pairs))
        analysis_results = _perform_similarity_analysis(pairs)

        table_dir = os.path.dirname(out_table)
        output_directory = table_dir if table_dir else "./"
        file_name = os.path.basename(out_table)
        dot_index = file_name.rfind(".")
        prefix = file_name[:dot_index] if dot_index > 0 else file_name
        base_name = output_directory + "/" + prefix
        generated = _generate_reports(base_name, analysis_results)
        _write_quality_distribution_tab(generated["tab"], analysis_results)

        stats = _parse_quality_distribution_file(generated["tab"])
        quality_results = _calculate_gene_quality_scores(stats)
        _write_gene_quality_results(out_table, quality_results)

    emit(_build_results_summary_text(quality_results))

    total_genes = len({result["query_gene"] for result in quality_results})
    average_score = _average([result["quality_score"] for result in quality_results])
    summary = _build_comprehensive_summary(
        quality_results, total_genes, average_score, generated, out_table)
    emit(summary)

    high = 0
    medium = 0
    low = 0
    for result in quality_results:
        score = result["quality_score"]
        if score >= 0.7:
            high += 1
        elif score >= 0.4:
            medium += 1
        else:
            low += 1

    return {
        "table_path": out_table,
        "records": len(quality_results),
        "high": high,
        "medium": medium,
        "low": low,
        "top_quality_gene": quality_results[0]["query_gene"] if quality_results else None,
        "lowest_quality_gene": quality_results[-1]["query_gene"] if quality_results else None,
        "summary": summary,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import run_process  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GeneFamilyStructureController(GxfPageController):
    def setup(self):
        self.gff_entry = self.builder.get_object("gff_entry")
        self.gff_btn = self.builder.get_object("gff_btn")
        self.genome_entry = self.builder.get_object("genome_entry")
        self.genome_btn = self.builder.get_object("genome_btn")
        self.list_entry = self.builder.get_object("cds_list_entry")
        self.list_btn = self.builder.get_object("cds_list_btn")
        self.output_entry = self.builder.get_object("output_table_entry")
        self.output_btn = self.builder.get_object("output_table_btn")

        for btn, entry, title in (
            (self.gff_btn, self.gff_entry, "Select GFF3/GTF File"),
            (self.genome_btn, self.genome_entry, "Select Genome FASTA File"),
            (self.list_btn, self.list_entry, "Select CDS ID List"),
        ):
            bind_file_chooser(
                btn, entry, self.window, mode="open", title=title
            )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save GSAQ Table",
        )
        for entry, is_output in (
            (self.gff_entry, False),
            (self.genome_entry, False),
            (self.list_entry, False),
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
        gff_path = self.gff_entry.get_text().strip()
        genome_path = self.genome_entry.get_text().strip()
        list_path = self.list_entry.get_text().strip() or None
        out_path = self.output_entry.get_text().strip()
        if not gff_path or not os.path.isfile(gff_path):
            self._append_log(
                f"[GeneFamilyAssess] Error: annotation file not found: "
                f"{gff_path or '(not set)'}"
            )
            return
        if not genome_path or not os.path.isfile(genome_path):
            self._append_log(
                f"[GeneFamilyAssess] Error: genome FASTA not found: "
                f"{genome_path or '(not set)'}"
            )
            return
        if list_path and not os.path.isfile(list_path):
            self._append_log(
                f"[GeneFamilyAssess] Error: CDS ID list not found: {list_path}"
            )
            return
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(gff_path) or ".",
                os.path.splitext(os.path.basename(gff_path))[0]
                + ".GSAQ.assess.txt",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(gff_path))[0]
                + ".GSAQ.assess.txt",
            )

        self._append_log(
            f"[GeneFamilyAssess] Starting: {gff_path} + {genome_path} -> "
            f"{out_path}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GeneFamilyAssess] Error: {error}")
                self._set_result(
                    f"# Gene Family Gene Structure Error Detect\n\nError:\n"
                    f"{error}\n"
                )
                return
            self._append_log(
                f"[GeneFamilyAssess] Finished: {stats['records']} gene(s), "
                f"high {stats['high']}, medium {stats['medium']}, "
                f"low {stats['low']}."
            )
            self._append_log(f"[GeneFamilyAssess] Table: {stats['table_path']}")
            summary = stats.get("summary") or ""
            self._set_result(
                "# Gene Family Gene Structure Error Detect\n"
                f"Annotation: {gff_path}\n"
                f"Genome: {genome_path}\n"
                f"CDS ID list: {list_path or '(all transcripts)'}\n"
                f"GSAQ table: {stats['table_path']}\n"
                f"Genes assessed: {stats['records']}\n"
                f"High quality: {stats['high']}\n"
                f"Medium quality: {stats['medium']}\n"
                f"Low quality: {stats['low']}\n"
                "\n" + summary + "\n"
            )

        self.run_in_background(
            lambda: assess_structure(
                gff_path, genome_path, cds_list_path=list_path,
                out_table=out_path, log=self._append_log,
            ),
            done,
        )

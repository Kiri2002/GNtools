# go_enrichment.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Python port of the TBtools "GO Enrichment" tool
# (biocjava.bioIO.GeneOntology.EnrichMent.GOTermEnrichment /
# GOTermEnrichmentGOslim / GOLevelGetter / Enricher) plus the two helpers it
# uses, toolsKit.PadjustBhMethod and toolsKit.RowSortAccordingToCols.
#
# The port reproduces TBtools' file names, header rows, row order and
# formatting (Java Double.toString, HashMap/HashSet iteration order).  See
# ``go_enrichment()`` for the public entry point.
#
# Deviations from the Java implementation (all documented in the report):
#   * The Java panel writes the selection IDs to a random temp file
#     (``TBtools<random>.enrich.temp``) and uses that name for the output
#     files.  This port uses a stable ``<out_dir>/<selection_name>.enrich.temp``
#     (default ``selection``), so the outputs are
#     ``selection.<NS>_EnrichResult.xls`` and
#     ``selection.GO.Enrichment.final.xls``.
#   * A malformed OBO relationship target or a missing background GO id makes
#     Java throw (NPE) / exit; this port raises a clear ValueError or skips the
#     dangling reference instead.
#   * Java's HashMap bucket-treeification (8+ keys in one bucket at capacity
#     >= 64) is not modelled; GO ids and typical gene ids never hit it.

import math
import os
import re
import tempfile
import threading
import urllib.request
from datetime import datetime
from email.utils import parsedate_to_datetime

try:  # scipy is an optional (but installed) dependency
    from scipy.stats import hypergeom as _scipy_hypergeom
except Exception:  # pragma: no cover - exercised only without scipy
    _scipy_hypergeom = None

from gntools.tools.blast_xml_tables import _java_double_to_string


# ---------------------------------------------------------------------------
# Java collection / number emulation
# ---------------------------------------------------------------------------

def _java_string_hash(text):
    """java.lang.String.hashCode over UTF-16 code units."""
    result = 0
    encoded = str(text).encode("utf-16-le", errors="surrogatepass")
    for index in range(0, len(encoded), 2):
        unit = encoded[index] | (encoded[index + 1] << 8)
        result = (31 * result + unit) & 0xFFFFFFFF
    return result


def _java_int_hash(value):
    """java.lang.Integer.hashCode (the value itself, 32-bit)."""
    return int(value) & 0xFFFFFFFF


def _java_spread(hash_code):
    return (hash_code ^ (hash_code >> 16)) & 0xFFFFFFFF


def _java_hash_iteration(keys, hash_func=_java_string_hash):
    """Iteration order of a default ``java.util.HashMap``/``HashSet``.

    ``keys`` must be in insertion order (duplicates are ignored).  Buckets are
    numbered by the spread hash; entries inside a bucket keep insertion order.
    """
    capacity = 16
    threshold = 12
    buckets = [[] for _ in range(capacity)]
    seen = set()
    size = 0
    for key in keys:
        if key in seen:
            continue
        seen.add(key)
        index = _java_spread(hash_func(key)) & (capacity - 1)
        buckets[index].append(key)
        size += 1
        if size > threshold:
            capacity *= 2
            threshold = capacity * 3 // 4
            new_buckets = [[] for _ in range(capacity)]
            for bucket in buckets:
                for entry in bucket:
                    new_index = _java_spread(hash_func(entry)) & (capacity - 1)
                    new_buckets[new_index].append(entry)
            buckets = new_buckets
    ordered = []
    for bucket in buckets:
        ordered.extend(bucket)
    return ordered


def _iter_int_keys(mapping):
    return _java_hash_iteration(mapping.keys(), _java_int_hash)


def _iter_str_keys(mapping):
    return _java_hash_iteration(mapping.keys(), _java_string_hash)


def _java_split(text, separator):
    """``String.split`` with a literal separator (trailing empties dropped)."""
    parts = text.split(separator)
    while parts and parts[-1] == "":
        parts.pop()
    return parts


# ---------------------------------------------------------------------------
# go-basic.obo status / download
# ---------------------------------------------------------------------------

_GO_BASIC_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"
_GO_BASIC_USER_AGENT = "GNtools/0.1.0"


def default_go_basic_path():
    """Default local path used when the OBO entry is empty."""
    return os.path.join(
        os.path.expanduser("~"), ".local", "share", "gntools", "go-basic.obo"
    )


def _go_data_version(text):
    match = re.search(r"^data-version:\s*(\S+)", text, re.MULTILINE)
    return match.group(1) if match else None


def _local_go_basic_info(path):
    if not os.path.isfile(path):
        return None
    version = None
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for index, line in enumerate(handle):
                if line.startswith("data-version:"):
                    version = line.split(":", 1)[1].strip()
                    break
                if index >= 200:
                    break
    except OSError:
        pass
    try:
        modified = os.path.getmtime(path)
        size = os.path.getsize(path)
    except OSError:
        modified = None
        size = None
    return {
        "path": path,
        "version": version,
        "mtime": modified,
        "size": size,
    }


def _http_timestamp(value):
    if not value:
        return None
    try:
        return parsedate_to_datetime(value).timestamp()
    except (TypeError, ValueError, OverflowError):
        return None


def fetch_remote_go_basic_info(url=_GO_BASIC_URL, timeout=20):
    """Read enough of the remote OBO to get its version and date.

    The range request keeps status checks cheap; servers that ignore it are
    still handled because only the first 64 KiB are read before closing.
    """
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": _GO_BASIC_USER_AGENT,
            "Range": "bytes=0-65535",
        },
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        prefix = response.read(65536)
        headers = response.headers
    text = prefix.decode("utf-8", errors="replace")
    total = None
    content_range = headers.get("Content-Range") or ""
    match = re.search(r"/(\d+)\s*$", content_range)
    if match:
        total = int(match.group(1))
    elif headers.get("Content-Length"):
        try:
            total = int(headers.get("Content-Length"))
        except ValueError:
            total = None
    last_modified = headers.get("Last-Modified")
    return {
        "url": url,
        "version": _go_data_version(text),
        "last_modified": last_modified,
        "last_modified_ts": _http_timestamp(last_modified),
        "size": total,
        "etag": headers.get("ETag"),
    }


def inspect_go_basic(path, include_remote=False):
    """Return local download status and, optionally, the upstream state."""
    path = os.path.abspath(os.path.expanduser(path))
    local = _local_go_basic_info(path)
    remote = None
    remote_error = None
    if include_remote:
        try:
            remote = fetch_remote_go_basic_info()
        except Exception as exc:  # noqa: BLE001 - displayed in the UI
            remote_error = str(exc)
    update_available = None
    if local and remote:
        if local.get("version") and remote.get("version"):
            update_available = local["version"] != remote["version"]
        elif local.get("mtime") and remote.get("last_modified_ts"):
            update_available = (
                local["mtime"] + 60 < remote["last_modified_ts"]
            )
    return {
        "path": path,
        "local": local,
        "remote": remote,
        "remote_error": remote_error,
        "update_available": update_available,
    }


def download_go_basic(destination, url=_GO_BASIC_URL, log=None):
    """Download the latest go-basic.obo atomically to ``destination``."""
    destination = os.path.abspath(os.path.expanduser(destination))
    parent = os.path.dirname(destination) or "."
    os.makedirs(parent, exist_ok=True)
    if log:
        log(f"[GOEnrich] Downloading latest go-basic.obo -> {destination}")
    request = urllib.request.Request(
        url, headers={"User-Agent": _GO_BASIC_USER_AGENT}
    )
    fd, temp_path = tempfile.mkstemp(
        prefix=".go-basic-", suffix=".part", dir=parent
    )
    try:
        with os.fdopen(fd, "wb") as output:
            with urllib.request.urlopen(request, timeout=60) as response:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    output.write(chunk)
        os.replace(temp_path, destination)
    except Exception:
        try:
            os.unlink(temp_path)
        except OSError:
            pass
        raise
    info = _local_go_basic_info(destination)
    if log:
        version = (info or {}).get("version") or "version unknown"
        log(f"[GOEnrich] Saved go-basic.obo ({version}) -> {destination}")
    return info


# ---------------------------------------------------------------------------
# OBO parsing (GObasicOboReader / GObasicOboDatabase)
# ---------------------------------------------------------------------------

_NAMESPACE_ROOTS = {
    "biological_process": 8150,
    "cellular_component": 5575,
    "molecular_function": 3674,
}

_NAMESPACE_SHORT = {
    "CC": "cellular_component",
    "BP": "biological_process",
    "MF": "molecular_function",
}

_NAMESPACE_CLASS_LABEL = {
    "CC": "Cellular component",
    "BP": "Biological process",
    "MF": "Molecular function",
}


class GoTerm:
    """One ``[Term]`` stanza of a go-basic.obo file."""

    __slots__ = (
        "id", "name", "namespace", "obsolete", "is_a", "alt_ids", "subsets",
        "part_of", "regulates", "positively_regulates", "negatively_regulates",
    )

    def __init__(self):
        self.id = 0
        self.name = ""
        self.namespace = ""
        self.obsolete = False
        self.is_a = []
        self.alt_ids = []
        self.subsets = []
        self.part_of = []
        self.regulates = []
        self.positively_regulates = []
        self.negatively_regulates = []

    def __repr__(self):
        return f"GoTerm(id={self.id!r}, name={self.name!r})"


def _split_once(line):
    parts = re.split(r"\s+", line, maxsplit=1)
    if len(parts) < 2:
        raise ValueError(f"Malformed OBO line: {line!r}")
    return parts[1]


def _obo_id(line):
    parts = _java_split(line, ":")
    if len(parts) < 3:
        raise ValueError(f"Malformed OBO line: {line!r}")
    return int(parts[2])


def _make_term(lines):
    term = GoTerm()
    seen_id = False
    for line in lines:
        if line.startswith("[Term]") or line == "":
            continue
        if line.startswith("id"):
            term.id = _obo_id(line)
            seen_id = True
            continue
        if line.startswith("name:"):
            term.name = _split_once(line)
            continue
        if line.startswith("namespace"):
            term.namespace = _split_once(line)
            continue
        if line.startswith("def") or line.startswith("comment"):
            continue
        if line.startswith("is_obsolete"):
            term.obsolete = True
            continue
        if line.startswith("consider") or line.startswith("replaced_by"):
            continue
        if line.startswith("is_a"):
            parts = re.split(r"\s+", line)
            if len(parts) < 2:
                raise ValueError(f"Malformed OBO line: {line!r}")
            term.is_a.append(int(_java_split(parts[1], ":")[1]))
            continue
        if line.startswith("alt_id"):
            term.alt_ids.append(_obo_id(line))
            continue
        if line.startswith("subset"):
            term.subsets.append(_split_once(line))
            continue
        if line.startswith("synonym") or line.startswith("xref"):
            continue
        if line.startswith("relationship"):
            parts = re.split(r"\s+", line)
            if len(parts) < 3:
                continue
            relation = parts[1]
            target = int(_java_split(parts[2], ":")[1])
            if relation == "part_of":
                term.part_of.append(target)
            elif relation == "regulates":
                term.regulates.append(target)
            elif relation == "positively_regulates":
                term.positively_regulates.append(target)
            elif relation == "negatively_regulates":
                term.negatively_regulates.append(target)
            continue
    if not seen_id:
        return None
    return term


def parse_obo(obo_path):
    """Parses a go-basic.obo file into ``{GO number: GoTerm}``.

    Mirrors ``GObasicOboReader``: reading starts at the first ``[Term]`` line
    and the whole file is abandoned at the first ``[Typedef]`` line, so any
    stanzas after the typedef block (as in the real go-basic.obo) are ignored.
    """
    if not os.path.isfile(obo_path):
        raise ValueError(f"go-basic.obo file not found: {obo_path}")
    terms = {}
    stanza = None
    with open(obo_path, "r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if re.search(r"\[Typedef\]", line):
                break
            if line.startswith("[Term]"):
                if stanza is not None:
                    term = _make_term(stanza)
                    if term is not None:
                        terms[term.id] = term
                stanza = []
                continue
            if stanza is None:
                continue
            stanza.append(line)
    if stanza is not None:
        term = _make_term(stanza)
        if term is not None:
            terms[term.id] = term
    return terms


# ---------------------------------------------------------------------------
# GOLevelGetter: levels and ancestors
# ---------------------------------------------------------------------------

class GoLevelGetter:
    """Port of ``GOLevelGetter`` (levels via is_a distance, ancestor closure)."""

    def __init__(self, db):
        self.db = db
        self._level_cache = {}

    # -- levels ---------------------------------------------------------
    def _direct_is_a_parents(self, go_num):
        term = self.db.get(go_num)
        if term is None:
            return []
        return [self.db.get(parent) for parent in term.is_a]

    def _count_distance(self, term, counts, out):
        for parent in self._direct_is_a_parents(term.id):
            if parent is None:
                raise ValueError(
                    f"OBO is_a target of GO:{term.id:07d} is missing from the "
                    "database"
                )
            if parent.obsolete:
                continue
            if not parent.is_a:
                out.append(counts)
            else:
                self._count_distance(parent, counts + 1, out)

    def get_level(self, go_num):
        if go_num in self._level_cache:
            return self._level_cache[go_num]
        term = self.db.get(go_num)
        if term is None:
            raise ValueError(f"GO:{go_num:07d} is not in the OBO database")
        distances = []
        self._count_distance(term, 2, distances)
        level = max(distances) if distances else 0
        self._level_cache[go_num] = level
        return level

    # -- ancestors ------------------------------------------------------
    @staticmethod
    def _direct_parent_ids(term):
        return (
            list(term.regulates)
            + list(term.negatively_regulates)
            + list(term.positively_regulates)
            + list(term.part_of)
            + list(term.is_a)
        )

    def _parse_ancestors(self, term, out):
        for parent_id in self._direct_parent_ids(term):
            parent = self.db.get(parent_id)
            if parent is None:
                # Java would NPE on a dangling relationship target.
                continue
            if parent.obsolete or not self._direct_parent_ids(parent):
                continue
            out.append(parent.id)
            self._parse_ancestors(parent, out)

    def get_ancestor(self, go_num):
        """Returns the GO id, its namespace root and every ancestor."""
        unique = [go_num]
        term = self.db.get(go_num)
        if term is not None:
            if not term.obsolete:
                root = _NAMESPACE_ROOTS.get(term.namespace)
                if root is not None:
                    unique.append(root)
            ancestors = []
            self._parse_ancestors(term, ancestors)
            seen = set()
            for ancestor in ancestors:
                if ancestor in seen:
                    continue
                seen.add(ancestor)
                unique.append(ancestor)
        else:
            for other_go in _iter_int_keys(self.db):
                if go_num in self.db[other_go].alt_ids:
                    return self.get_ancestor(other_go)
        return unique

    def get_ancestor_list(self, go_nums):
        result = []
        for go_num in go_nums:
            result.extend(self.get_ancestor(go_num))
        return result


# ---------------------------------------------------------------------------
# Hypergeometric test (Enricher)
# ---------------------------------------------------------------------------

def _hypergeom_survival(x, population, successes, sample):
    """``1 - HypergeometricDistribution.cumulativeProbability(x - 1)``."""
    if x <= 0:
        return 1.0
    if _scipy_hypergeom is not None:
        return float(_scipy_hypergeom.sf(x - 1, population, successes, sample))
    upper = min(successes, sample)
    denominator = math.comb(population, sample)
    total = 0
    for hits in range(x, upper + 1):
        failures = sample - hits
        if failures < 0 or failures > population - successes:
            continue
        total += math.comb(successes, hits) * math.comb(
            population - successes, failures
        )
    return total / denominator


def _java_divide(numerator, denominator):
    """Java ``double`` division (no ZeroDivisionError)."""
    numerator = float(numerator)
    denominator = float(denominator)
    if denominator == 0.0:
        if numerator == 0.0:
            return float("nan")
        return float("inf") if numerator > 0 else float("-inf")
    return numerator / denominator


class Enricher:
    """Port of ``Enricher.HyperGeometric``."""

    __slots__ = (
        "all_balls", "all_select_balls", "all_white_balls",
        "all_select_white_balls", "p_value", "enrichment",
    )

    def __init__(self, all_balls, all_select_balls, all_white_balls,
                 all_select_white_balls):
        self.all_balls = all_balls
        self.all_select_balls = all_select_balls
        self.all_white_balls = all_white_balls
        self.all_select_white_balls = all_select_white_balls
        self.p_value = 0.0
        self.enrichment = 0.0
        self.do_hypergeometric()

    def do_hypergeometric(self):
        # TBtools: p = 1 - cumulativeProbability(X - 1), clamped at 0.
        p_value = _hypergeom_survival(
            self.all_select_white_balls,
            self.all_balls,
            self.all_white_balls,
            self.all_select_balls,
        )
        if p_value < 0.0:
            p_value = 0.0
        self.p_value = p_value
        self.enrichment = _java_divide(
            _java_divide(self.all_select_white_balls, self.all_select_balls),
            _java_divide(self.all_white_balls, self.all_balls),
        )


# ---------------------------------------------------------------------------
# GOTermEnrichment
# ---------------------------------------------------------------------------

_ENRICH_HEADER = (
    "GO_Name\tGO_ID\tGO_Level\tP_value\tEnrichmentScore\t"
    "HitsGenesCountsInSelectedSet\tHitsGenesCountsInBackground\t"
    "AllGenesCountsInSelectedSet\tAllGenesCountsInBackground\t"
    "GenesOfSelectedSetInGOterm"
)

_PADJUST_HEADER = _ENRICH_HEADER + "\tcorrected p-value(BH method)"

_FINAL_HEADER = "Class\t" + _PADJUST_HEADER


def _go2gene_to_gene2go(go2genes, gene2go):
    for go_num in _iter_int_keys(go2genes):
        for gene_id in _iter_str_keys(go2genes[go_num]):
            gene2go.setdefault(gene_id, {})[go_num] = None


def _gene2go_to_go2gene(gene2go, go2genes):
    for gene_id in _iter_str_keys(gene2go):
        for go_num in _iter_int_keys(gene2go[gene_id]):
            go2genes.setdefault(go_num, {})[gene_id] = None


def format_go_num(go_num):
    """``GObasicOboDatabase.formatGoNum``: zero-padded ``GO:`` number."""
    digits = str(int(go_num))
    return "GO:" + "0" * (7 - len(digits)) + digits


class GoEnrichment:
    """Stateful port of ``GOTermEnrichment`` (default and GO slim modes)."""

    def __init__(self, go_levels):
        self.go_db = go_levels
        self.go2genes = {}
        self.gene2go = {}
        self.parsed_gene2go = {}
        self.parsed_go2genes = {}
        self.selection = []

    # -- helpers --------------------------------------------------------
    def _resolve_namespace(self, value):
        if value in _NAMESPACE_SHORT:
            return _NAMESPACE_SHORT[value]
        if value in _NAMESPACE_ROOTS:
            return value
        raise ValueError(f"Unknown GO namespace: {value!r}")

    def set_go2genes(self, go2genes):
        self.go2genes = go2genes
        self.gene2go = {}
        _go2gene_to_gene2go(self.go2genes, self.gene2go)

    def set_gene2go(self, gene2go):
        self.gene2go = gene2go
        _gene2go_to_go2gene(self.gene2go, self.go2genes)

    # -- parsing --------------------------------------------------------
    def read_gene2go(self, path, log=None):
        if log is None:
            log = lambda message: None  # noqa: E731
        if not os.path.isfile(path):
            raise ValueError(f"query2GO background file not found: {path}")
        go2genes = {}
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for raw in handle:
                line = raw.rstrip("\n")
                info = _java_split(line, "\t")
                if len(info) < 2 or info[1] == "":
                    log(f"[GOEnrich] Skip line with less than two columns: {line}")
                    continue
                gene_ids = _java_split(info[0], ",")
                go_ids = []
                if len(info) > 2:
                    for column in info[1:]:
                        if column:
                            go_ids.append(column)
                else:
                    separator = ";" if ";" in info[1] else ","
                    if separator == ";":
                        candidates = _java_split(info[1], ";")
                    else:
                        candidates = _java_split(info[1], ",")
                    go_ids = [value for value in candidates if value]
                for gene_id in gene_ids:
                    for go_text in go_ids:
                        cleaned = re.sub(r"[^GO:0-9]", "", go_text)
                        if not cleaned:
                            log(
                                "[GOEnrich] Seems not GO annotation info: "
                                f"{line}"
                            )
                            continue
                        if cleaned.startswith("GO:"):
                            pieces = _java_split(cleaned, ":")
                            if len(pieces) < 2:
                                log(
                                    "[GOEnrich] Seems not GO annotation info: "
                                    f"{line}"
                                )
                                continue
                            current = pieces[1]
                        else:
                            current = cleaned
                        if not current.isdigit():
                            log(
                                "[GOEnrich] Seems not GO annotation info: "
                                f"{line}"
                            )
                            continue
                        go_num = int(current)
                        go2genes.setdefault(go_num, {})[gene_id] = None
        self.set_go2genes(go2genes)
        log(
            f"[GOEnrich] Background: {len(self.gene2go)} genes, "
            f"{len(self.go2genes)} GO terms"
        )
        return self

    def parse_all_go(self, go_slim=None, log=None):
        if log is None:
            log = lambda message: None  # noqa: E731
        parsed = {}
        for gene_id in _iter_str_keys(self.gene2go):
            go_list = _iter_int_keys(self.gene2go[gene_id])
            ancestors = self.go_db.get_ancestor_list(go_list)
            gos = dict.fromkeys(ancestors)
            if go_slim:
                slim_gos = {}
                for go_num in _iter_int_keys(gos):
                    term = self.go_db.db.get(go_num)
                    if term is not None and go_slim in term.subsets:
                        slim_gos[go_num] = None
                if slim_gos:
                    parsed[gene_id] = slim_gos
                else:
                    log(f"[GOEnrich] Gene without slim GO annotation: {gene_id}")
            else:
                parsed[gene_id] = gos
        self.parsed_gene2go = parsed
        self.parsed_go2genes = {}
        _gene2go_to_go2gene(self.parsed_gene2go, self.parsed_go2genes)
        log(
            f"[GOEnrich] Parsed annotations: {len(self.parsed_gene2go)} genes, "
            f"{len(self.parsed_go2genes)} GO terms"
        )
        return self

    def write_parsed_go(self, path, log=None):
        if log is None:
            log = lambda message: None  # noqa: E731
        database = self.go_db.db
        with open(path, "w", encoding="utf-8", newline="\n") as writer:
            for go_num in _iter_int_keys(self.parsed_go2genes):
                term = database.get(go_num)
                if term is None:
                    log(
                        f"[GOEnrich] Skip GO:{go_num:07d}: not in the OBO file "
                        "(needed for GO slim only if it is a slim term)"
                    )
                    continue
                genes = "".join(
                    gene_id + ","
                    for gene_id in _iter_str_keys(self.parsed_go2genes[go_num])
                )
                writer.write(
                    f"{go_num}\t{term.namespace}\t{term.name}\t{genes}\n"
                )
        return path

    def prepare(self, obo_path, query2go_path, go_slim=None, log=None):
        """``prepareForEnrichMent``: OBO + background + ParsedAllGO file."""
        if log is None:
            log = lambda message: None  # noqa: E731
        log("[GOEnrich] Parsing GO obo database file ...")
        self.go_db = GoLevelGetter(parse_obo(obo_path))
        log("[GOEnrich] Parsing background file ...")
        self.read_gene2go(query2go_path, log=log)
        log("[GOEnrich] Parsing all GO terms ...")
        self.parse_all_go(go_slim=go_slim, log=log)
        parsed_path = os.path.abspath(query2go_path) + "_ParsedAllGO.xls"
        self.write_parsed_go(parsed_path, log=log)
        log(f"[GOEnrich] Wrote parsed GO map: {parsed_path}")
        return parsed_path

    # -- enrichment -----------------------------------------------------
    def split_to_part(self, go2genes, namespace_short_name, log=None):
        if log is None:
            log = lambda message: None  # noqa: E731
        namespace = self._resolve_namespace(namespace_short_name)
        database = self.go_db.db
        current_go2genes = {}
        for go_num in _iter_int_keys(go2genes):
            term = database.get(go_num)
            if term is None:
                log(
                    f"[GOEnrich] Skip GO:{go_num:07d}: not in the OBO file"
                )
                continue
            if term.namespace != namespace:
                continue
            current_go2genes[go_num] = go2genes[go_num]
        result = GoEnrichment(self.go_db)
        result.set_go2genes(current_go2genes)
        current_gene2go = {}
        _go2gene_to_gene2go(current_go2genes, current_gene2go)
        result.set_gene2go(current_gene2go)
        log(
            f"[GOEnrich] {namespace}: {len(current_gene2go)} genes in the "
            "selected namespace"
        )
        return result

    def do_enrichment(self, selected_genes, mode, log=None):
        if log is None:
            log = lambda message: None  # noqa: E731
        selected = list(selected_genes)
        current = GoEnrichment(self.go_db)
        current_gene2go = {}
        for gene_id in selected:
            if gene_id in self.parsed_gene2go:
                current_gene2go[gene_id] = self.parsed_gene2go[gene_id]
            else:
                log(f"[GOEnrich] Skip selected gene without GO annotation: {gene_id}")
        current.set_gene2go(current_gene2go)
        current.parse_all_go(log=log)
        results = {}
        if mode == "Mix":
            all_balls = len(self.parsed_gene2go)
            all_select_balls = len(current.parsed_gene2go)
            for go_num in _iter_int_keys(current.parsed_go2genes):
                all_white_balls = len(self.parsed_go2genes.get(go_num, {}))
                all_select_white_balls = len(current.parsed_go2genes[go_num])
                results[go_num] = Enricher(
                    all_balls, all_select_balls, all_white_balls,
                    all_select_white_balls,
                )
            return results
        all_with_mode = self.split_to_part(self.parsed_go2genes, mode, log=log)
        all_with_mode.parse_all_go(log=log)
        selected_with_mode = current.split_to_part(
            current.parsed_go2genes, mode, log=log
        )
        selected_with_mode.parse_all_go(log=log)
        all_balls = len(all_with_mode.parsed_gene2go)
        all_select_balls = len(selected_with_mode.parsed_gene2go)
        for go_num in _iter_int_keys(selected_with_mode.parsed_go2genes):
            background_genes = all_with_mode.parsed_go2genes.get(go_num)
            if background_genes is None:
                # Java would NPE here; treat a missing background GO as empty.
                background_genes = {}
            results[go_num] = Enricher(
                all_balls,
                all_select_balls,
                len(background_genes),
                len(selected_with_mode.parsed_go2genes[go_num]),
            )
        return results

    # -- output ---------------------------------------------------------
    def _write_enrich_result(self, path, results, log=None):
        if log is None:
            log = lambda message: None  # noqa: E731
        database = self.go_db.db
        rows = []
        for go_num in _iter_int_keys(results):
            enricher = results[go_num]
            genes = "".join(
                gene_id + ","
                for gene_id in self.selection
                if gene_id in self.parsed_gene2go
                and go_num in self.parsed_gene2go[gene_id]
            )
            if not genes:
                continue
            term = database.get(go_num)
            if term is None:
                continue
            rows.append([
                term.name,
                format_go_num(go_num),
                str(self.go_db.get_level(go_num)),
                _java_double_to_string(enricher.p_value),
                _java_double_to_string(enricher.enrichment),
                str(enricher.all_select_white_balls),
                str(enricher.all_white_balls),
                str(enricher.all_select_balls),
                str(enricher.all_balls),
                genes,
            ])
        with open(path, "w", encoding="utf-8", newline="\n") as writer:
            # TBtools writes the header field by field, so it ends in a tab;
            # data rows do not.
            writer.write(_ENRICH_HEADER + "\t\n")
            for row in rows:
                writer.write("\t".join(row) + "\n")
        log(f"[GOEnrich] Wrote {len(rows)} rows -> {path}")
        return rows

    @staticmethod
    def _sort_rows(rows):
        """``RowSortAccordingToCols`` on column 3 (P_value), ascending."""
        return sorted(rows, key=lambda row: float(row[3]))

    @staticmethod
    def _write_table(path, header, rows):
        with open(path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(header + "\n")
            for row in rows:
                writer.write("\t".join(row) + "\n")

    @staticmethod
    def _read_table(path):
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            lines = [line.rstrip("\n") for line in handle]
        if not lines:
            return [], []
        return _java_split(lines[0], "\t"), [
            _java_split(line, "\t") for line in lines[1:] if line != ""
        ]

    @staticmethod
    def _padjust(p_values):
        """``MathTools.Padjust`` (rank = 1-based position of the first value)."""
        ordered = sorted(p_values)
        rank = {}
        for index, value in enumerate(ordered, start=1):
            if value not in rank:
                rank[value] = index
        total = len(p_values)
        adjusted = []
        for value in p_values:
            current = value if value >= 0.0 else 0.0
            result = current * total / rank[current]
            if result < 0.0:
                result = 0.0
            adjusted.append(result)
        return adjusted

    def auto_enrich(self, selection_file, out_dir, namespaces=("MF", "CC", "BP"),
                    go_slim=None, clean_tmp=False, log=None):
        """``AutoEnrichMent``: per-namespace tables, padjust and merged table."""
        if log is None:
            log = lambda message: None  # noqa: E731
        with open(selection_file, "r", encoding="utf-8",
                  errors="replace") as handle:
            raw_ids = [line.strip() for line in handle]
        # Java keeps every line (trimmed), including blank ones, in a HashSet.
        self.selection = _java_hash_iteration(raw_ids, _java_string_hash)
        selection_name = os.path.basename(selection_file)
        class_files = {}
        temporary = []
        stats = {"namespaces": {}, "merged_rows": 0}
        for namespace in namespaces:
            log(f"[GOEnrich] Enriching in {namespace} ...")
            results = self.do_enrichment(self.selection, namespace, log=log)
            result_path = os.path.join(
                out_dir, f"{selection_name}.{namespace}_EnrichResult.xls"
            )
            rows = self._write_enrich_result(result_path, results, log=log)
            temporary.append(result_path)
            sorted_rows = self._sort_rows(rows)
            sorted_path = result_path + ".sorted.xls"
            self._write_table(sorted_path, _ENRICH_HEADER + "\t", sorted_rows)
            p_values = [float(row[3]) for row in sorted_rows]
            adjusted = self._padjust(p_values)
            padjust_path = result_path + ".sorted.padjust.xls"
            padjust_rows = [
                row + [_java_double_to_string(value)]
                for row, value in zip(sorted_rows, adjusted)
            ]
            self._write_table(padjust_path, _PADJUST_HEADER, padjust_rows)
            # fixNegativeValue: clamp P_value (index 3) and adjusted p (10).
            fixed_rows = []
            for row in padjust_rows:
                row = list(row)
                for index in (3, 10):
                    value = float(row[index])
                    if value < 0.0:
                        row[index] = "0"
                    elif value > 1.0:
                        row[index] = "1"
                fixed_rows.append(row)
            self._write_table(padjust_path, _PADJUST_HEADER, fixed_rows)
            os.remove(sorted_path)
            class_files[namespace] = padjust_path
            temporary.append(padjust_path)
            stats["namespaces"][namespace] = {
                "enrich_file": result_path,
                "padjust_file": padjust_path,
                "rows": len(rows),
            }
            log(
                f"[GOEnrich] {namespace}: {len(rows)} enriched terms, "
                f"{len(fixed_rows)} after sorting"
            )
        final_path = os.path.join(
            out_dir, f"{selection_name}.GO.Enrichment.final.xls"
        )
        merged_rows = []
        for namespace, path in class_files.items():
            _header, rows = self._read_table(path)
            label = _NAMESPACE_CLASS_LABEL.get(namespace, "NA")
            for row in rows:
                if len(row) < 6:
                    continue
                if float(row[3]) > 0.05 or float(row[5]) < 5.0:
                    continue
                merged_rows.append([label] + row)
        self._write_table(final_path, _FINAL_HEADER, merged_rows)
        stats["merged_rows"] = len(merged_rows)
        stats["final_file"] = final_path
        log(f"[GOEnrich] Merged final table: {len(merged_rows)} rows -> {final_path}")
        if clean_tmp:
            for path in temporary:
                try:
                    os.remove(path)
                except OSError:
                    pass
        stats["selection_file"] = selection_file
        stats["temporary"] = temporary
        return stats


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

def go_enrichment(obo_path, query2go_path, selection_ids, out_dir,
                  namespaces=("MF", "CC", "BP"), log=None, *,
                  go_slim=None, selection_name="selection", clean_tmp=False):
    """Runs the TBtools GO Enrichment pipeline natively.

    Parameters
    ----------
    obo_path : str
        ``go-basic.obo`` file.
    query2go_path : str
        Background ``gene<TAB>GO:...,GO:...`` file.  TBtools also writes
        ``<query2go_path>_ParsedAllGO.xls`` next to it.
    selection_ids : iterable of str
        Selected gene IDs (one per line, the panel text area).  Blank entries
        are ignored.
    out_dir : str
        Output directory.  The selection IDs are written to
        ``<out_dir>/<selection_name>.enrich.temp`` and the outputs are named
        after that file exactly like TBtools names them after its temp file.
    namespaces : tuple of str
        Namespaces to enrich, in output order (default ``MF``, ``CC``, ``BP``).
    log : callable, optional
        Receives progress strings.
    go_slim : str, optional
        A ``subset`` name from the OBO file (e.g. ``goslim_plant``), or
        ``None`` for the default (non-slim) enrichment.
    selection_name : str
        Base name of the selection temp file (default ``selection``).
    clean_tmp : bool
        Delete the per-namespace result/padjust tables and ParsedAllGO when
        done (TBtools ``cleanMode``); the merged final table is always kept.

    Returns
    -------
    dict
        Counters and written file paths.
    """
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(obo_path):
        raise ValueError(f"go-basic.obo file not found: {obo_path}")
    if not os.path.isfile(query2go_path):
        raise ValueError(f"query2GO background file not found: {query2go_path}")
    ids = []
    for value in selection_ids:
        value = str(value).strip()
        if value:
            ids.append(value)
    if not ids:
        raise ValueError("selection set is empty (one gene ID per line)")
    if os.path.isfile(out_dir):
        raise ValueError(f"output path is a file, not a directory: {out_dir}")
    os.makedirs(out_dir, exist_ok=True)

    selection_file = os.path.join(
        out_dir, f"{selection_name}.enrich.temp"
    )
    with open(selection_file, "w", encoding="utf-8", newline="\n") as writer:
        for gene_id in ids:
            writer.write(gene_id + "\n")

    enrichment = GoEnrichment(None)
    parsed_path = enrichment.prepare(
        obo_path, query2go_path, go_slim=go_slim, log=log
    )
    stats = enrichment.auto_enrich(
        selection_file,
        out_dir,
        namespaces=namespaces,
        go_slim=go_slim,
        clean_tmp=clean_tmp,
        log=log,
    )
    stats.update({
        "obo_file": obo_path,
        "query2go_file": query2go_path,
        "parsed_go_file": parsed_path,
        "background_genes": len(enrichment.gene2go),
        "background_terms": len(enrichment.go2genes),
        "selected_genes": len(ids),
        "annotated_selected": sum(
            1 for gene_id in ids if gene_id in enrichment.parsed_gene2go
        ),
        "go_slim": go_slim,
    })
    if clean_tmp:
        try:
            os.remove(parsed_path)
        except OSError:
            pass
        try:
            os.remove(selection_file)
        except OSError:
            pass
        stats["temporary"].append(parsed_path)
    return stats


# ==================== GTK page controller ====================

import gi  # noqa: E402

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_RESULT_PREVIEW_LIMIT = 200000

_GO_SLIM_OPTIONS = (
    "default",
    "goslim_plant",
    "goslim_generic",
    "goslim_pir",
    "goslim_goa",
    "goslim_yeast",
    "goslim_aspergillus",
    "goslim_candida",
    "goslim_chembl",
    "goslim_metagenomics",
    "goslim_pombe",
    "goslim_synapse",
    "goslim_virus",
)


class GoEnrichmentController(GxfPageController):
    def setup(self):
        self.obo_entry = self.builder.get_object("obo_entry")
        self.obo_btn = self.builder.get_object("obo_btn")
        self.obo_check_btn = self.builder.get_object("obo_check_btn")
        self.obo_download_btn = self.builder.get_object("obo_download_btn")
        self.obo_status_label = self.builder.get_object("obo_status_label")
        self.query2go_entry = self.builder.get_object("query2go_entry")
        self.query2go_btn = self.builder.get_object("query2go_btn")
        self.selection_textview = self.builder.get_object("selection_textview")
        self.selection_btn = self.builder.get_object("selection_btn")
        self.output_dir_entry = self.builder.get_object("output_dir_entry")
        self.output_dir_btn = self.builder.get_object("output_dir_btn")
        self.clean_check = self.builder.get_object("clean_check")
        self.slim_combo = self.builder.get_object("slim_combo")
        if self.slim_combo.get_active() < 0:
            self.slim_combo.set_active(0)

        bind_file_chooser(
            self.obo_btn, self.obo_entry, self.window,
            mode="open", title="Select go-basic.obo File",
        )
        bind_file_chooser(
            self.query2go_btn, self.query2go_entry, self.window,
            mode="open", title="Select query2GO Background File",
        )
        bind_file_chooser(
            self.output_dir_btn, self.output_dir_entry, self.window,
            mode="folder", title="Select Output Directory",
        )
        self._auto_output_dir = ""
        self._updating_output = False
        self._status_generation = 0
        self._status_timeout_id = None
        default_obo = default_go_basic_path()
        if (
            not self.obo_entry.get_text().strip()
            and os.path.isfile(default_obo)
        ):
            self.obo_entry.set_text(default_obo)
        self.obo_entry.connect("changed", self._on_obo_changed)
        self.obo_check_btn.connect("clicked", self._on_obo_check_clicked)
        self.obo_download_btn.connect(
            "clicked", self._on_obo_download_clicked
        )
        self.query2go_entry.connect("changed", self._on_query2go_changed)
        self.output_dir_entry.connect(
            "changed", self._on_output_dir_changed
        )
        self.selection_btn.connect("clicked", self._on_load_selection_clicked)
        self.run_btn.connect("clicked", self._on_run_clicked)
        self._setup_dnd()
        self._refresh_obo_status_async(include_remote=True)

    # ---------- drag and drop ----------
    def _setup_dnd(self):
        for entry in (self.obo_entry, self.query2go_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_entry_drop, entry)
            entry.add_controller(target)

        dir_target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        dir_target.connect("drop", self._on_dir_drop)
        self.output_dir_entry.add_controller(dir_target)

        file_target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        file_target.connect("drop", self._on_selection_drop)
        self.selection_textview.add_controller(file_target)

        text_target = Gtk.DropTarget.new(str, Gdk.DragAction.COPY)
        text_target.connect("drop", self._on_text_drop)
        self.selection_textview.add_controller(text_target)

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

    def _on_dir_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        if not os.path.isdir(path):
            path = os.path.dirname(path)
        self.output_dir_entry.set_text(path)
        return True

    def _on_selection_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path or not os.path.isfile(path):
            return False
        self._load_selection_file(path)
        return True

    def _on_text_drop(self, target, value, x, y):
        text = value.strip()
        if not text:
            return False
        buffer = self.selection_textview.get_buffer()
        buffer.set_text(text)
        return True

    # ---------- go-basic.obo status / download ----------
    @staticmethod
    def _set_label(label, text, color=None):
        if label is None:
            return
        if color:
            escaped = GLib.markup_escape_text(text)
            label.set_markup(
                f'<span foreground="{color}">{escaped}</span>'
            )
        else:
            label.set_text(text)

    @staticmethod
    def _format_timestamp(timestamp):
        if not timestamp:
            return None
        try:
            return datetime.fromtimestamp(timestamp).strftime("%Y-%m-%d")
        except (OSError, OverflowError, ValueError):
            return None

    def _on_obo_changed(self, _entry):
        if self._status_timeout_id is not None:
            GLib.source_remove(self._status_timeout_id)
        self._status_timeout_id = GLib.timeout_add(
            600, self._debounced_obo_status
        )

    def _debounced_obo_status(self):
        self._status_timeout_id = None
        self._refresh_obo_status_async(include_remote=True)
        return False

    def _refresh_obo_status_async(self, include_remote=False):
        path = self.obo_entry.get_text().strip() or default_go_basic_path()
        self._status_generation += 1
        generation = self._status_generation
        if include_remote:
            self._set_label(
                self.obo_status_label, "GO basic: checking local and upstream…"
            )
        else:
            self._set_label(self.obo_status_label, "GO basic: checking…")

        def worker():
            try:
                status = inspect_go_basic(
                    path, include_remote=include_remote
                )
            except Exception as exc:  # noqa: BLE001 - displayed in the UI
                status = {"error": str(exc)}
            GLib.idle_add(self._apply_obo_status, generation, status)

        threading.Thread(target=worker, daemon=True).start()

    def _apply_obo_status(self, generation, status):
        if generation != self._status_generation:
            return False
        if "error" in status:
            self._set_label(
                self.obo_status_label,
                f"GO basic: status error — {status['error']}",
                "#c01c28",
            )
            return False
        self._render_obo_status(status)
        return False

    def _render_obo_status(self, status):
        path = status.get("path", "")
        local = status.get("local")
        remote = status.get("remote")
        remote_error = status.get("remote_error")
        latest = None
        if remote:
            latest = remote.get("version") or "version unknown"
            remote_date = self._format_timestamp(
                remote.get("last_modified_ts")
            )
            if remote_date:
                latest += f" ({remote_date})"

        if not local:
            text = f"GO basic: not downloaded — {path}"
            if latest:
                text += f". Latest upstream: {latest}"
            if remote_error:
                text += f". Upstream check failed: {remote_error}"
            self._set_label(self.obo_status_label, text, "#c01c28")
            return

        text = f"GO basic: downloaded at {path} — {local.get('version') or 'version unknown'}"
        if local.get("size"):
            text += f", {local['size'] / 1024 / 1024:.1f} MB"
        saved = self._format_timestamp(local.get("mtime"))
        if saved:
            text += f", saved {saved}"

        update = status.get("update_available")
        color = None
        if update is True:
            text += "; update available"
            if latest:
                text += f" (latest upstream {latest})"
            color = "#c08a00"
        elif update is False:
            text += "; up to date"
            color = "#26a269"
        elif remote:
            if latest:
                text += f"; latest upstream {latest}"
        elif remote_error:
            text += f"; upstream check failed: {remote_error}"
        else:
            text += "; click Check Status to compare upstream"
        self._set_label(self.obo_status_label, text, color)

    def _on_obo_check_clicked(self, _button):
        self._refresh_obo_status_async(include_remote=True)

    def _on_obo_download_clicked(self, _button):
        if self._busy:
            return
        raw = self.obo_entry.get_text().strip()
        update_entry = not raw
        if raw:
            destination = os.path.abspath(os.path.expanduser(raw))
            if os.path.isdir(destination) or raw.endswith(("/", os.sep)):
                destination = os.path.join(destination, "go-basic.obo")
                update_entry = True
        else:
            destination = default_go_basic_path()
        self._status_generation += 1
        self.obo_check_btn.set_sensitive(False)
        self.obo_download_btn.set_sensitive(False)
        self._set_label(
            self.obo_status_label,
            f"GO basic: downloading latest go-basic.obo to {destination}…",
        )

        def work():
            return download_go_basic(destination, log=self._append_log)

        def done(info, error):
            self.obo_check_btn.set_sensitive(True)
            self.obo_download_btn.set_sensitive(True)
            if error is not None:
                self._append_log(f"[GOEnrich] Error: {error}")
                self._set_label(
                    self.obo_status_label,
                    f"GO basic: download failed — {error}",
                    "#c01c28",
                )
                return
            if update_entry:
                self.obo_entry.set_text(destination)
                if self._status_timeout_id is not None:
                    GLib.source_remove(self._status_timeout_id)
                    self._status_timeout_id = None
            self._append_log(
                f"[GOEnrich] go-basic.obo ready: {destination}"
            )
            self._refresh_obo_status_async(include_remote=True)

        self.run_in_background(work, done)

    # ---------- automatic output directory ----------
    def _on_query2go_changed(self, _entry):
        path = self.query2go_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            return
        default_dir = os.path.dirname(
            os.path.abspath(os.path.expanduser(path))
        )
        current = self.output_dir_entry.get_text().strip()
        if not current or current == self._auto_output_dir:
            self._updating_output = True
            try:
                self.output_dir_entry.set_text(default_dir)
            finally:
                self._updating_output = False
            self._auto_output_dir = default_dir

    def _on_output_dir_changed(self, _entry):
        if self._updating_output:
            return
        self._auto_output_dir = ""

    # ---------- actions ----------
    def _load_selection_file(self, path):
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as handle:
                content = handle.read()
        except OSError as error:
            self._append_log(f"[GOEnrich] Cannot read selection file: {error}")
            return
        self.selection_textview.get_buffer().set_text(content)
        self._append_log(f"[GOEnrich] Loaded selection set: {path}")

    def _on_load_selection_clicked(self, button):
        dialog = Gtk.FileDialog(title="Select Selection Set File")
        dialog.open(
            self.window, None,
            lambda d, res: self._on_selection_dialog(d, res),
        )

    def _on_selection_dialog(self, dialog, result):
        try:
            file = dialog.open_finish(result)
        except GLib.Error:
            return
        if file is not None and file.get_path():
            self._load_selection_file(file.get_path())

    def _selection_ids(self):
        buffer = self.selection_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), False
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_run_clicked(self, button):
        obo_path = self.obo_entry.get_text().strip()
        query2go_path = self.query2go_entry.get_text().strip()
        out_dir = self.output_dir_entry.get_text().strip()
        selection_ids = self._selection_ids()
        slim = self.slim_combo.get_active_id() or "default"
        go_slim = None if slim == "default" else slim
        clean_tmp = self.clean_check.get_active()

        if not obo_path or not os.path.isfile(obo_path):
            self._append_log("[GOEnrich] Error: set a valid go-basic.obo file.")
            return
        if not query2go_path or not os.path.isfile(query2go_path):
            self._append_log("[GOEnrich] Error: set a valid query2GO file.")
            return
        if not selection_ids:
            self._append_log(
                "[GOEnrich] Error: paste at least one gene ID (one per line)."
            )
            return
        if not out_dir:
            self._append_log("[GOEnrich] Error: set an output directory.")
            return
        if os.path.exists(out_dir) and not os.path.isdir(out_dir):
            self._append_log(
                f"[GOEnrich] Error: output path is a file: {out_dir}"
            )
            return

        self._append_log(
            f"[GOEnrich] Start: {len(selection_ids)} selected genes, "
            f"namespace order MF, CC, BP"
            + (f", GO slim {go_slim}" if go_slim else "")
        )

        def work():
            return go_enrichment(
                obo_path,
                query2go_path,
                selection_ids,
                out_dir,
                log=self._append_log,
                go_slim=go_slim,
                clean_tmp=clean_tmp,
            )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GOEnrich] Error: {error}")
                self._set_result(f"# GO Enrichment\n\nError:\n{error}\n")
                return
            lines = [
                "# GO Enrichment",
                f"Background genes: {stats['background_genes']}",
                f"Background GO terms: {stats['background_terms']}",
                f"Selected genes: {stats['selected_genes']} "
                f"(annotated: {stats['annotated_selected']})",
            ]
            if stats.get("go_slim"):
                lines.append(f"GO slim: {stats['go_slim']}")
            lines.append("")
            lines.append("Namespace results:")
            for namespace, info in stats["namespaces"].items():
                lines.append(
                    f"  {namespace}: {info['rows']} enriched terms"
                )
            lines.append(f"Merged rows: {stats['merged_rows']}")
            lines.append("")
            lines.append("Files:")
            lines.append(f"  {stats['parsed_go_file']}")
            for namespace, info in stats["namespaces"].items():
                lines.append(f"  {info['enrich_file']}")
                lines.append(f"  {info['padjust_file']}")
            lines.append(f"  {stats['final_file']}")
            lines.append("")
            preview = ""
            try:
                with open(stats["final_file"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(_RESULT_PREVIEW_LIMIT + 1)
            except OSError:
                pass
            if len(preview) > _RESULT_PREVIEW_LIMIT:
                preview = preview[:_RESULT_PREVIEW_LIMIT]
                preview += (
                    "\n[Preview truncated at 200000 characters; open the "
                    "output file for the full table.]"
                )
            self._set_result("\n".join(lines) + "\n\n" + preview)
            self._append_log(
                f"[GOEnrich] Done: {stats['merged_rows']} merged rows -> "
                f"{stats['final_file']}"
            )

        self.run_in_background(work, done)

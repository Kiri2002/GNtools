# go_annotation.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GO Annotation through a local eggNOG-mapper v3 (eggNOG 7) installation.

import gzip
import os
import re
import shlex
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import threading
import urllib.request
from pathlib import Path
from urllib.parse import quote

from gntools.tools.blast_defaults import (
    detect_fasta_type, head_lines, max_threads, run_cancellable, run_process,
)
from gntools.tools.fasta_id_utils import (
    format_fasta_record, iter_fasta_headers,
)
from gntools.tools.fasta_stats import detect_seq_type
from gntools.tools.orf_utils import translate_sequence

_EMAPPER_ENV = "EGGNOG_MAPPER_BIN"
_DOWNLOADER_ENV = "EGGNOG_DOWNLOADER_BIN"
_DEFAULT_EMAPPER = Path.home() / "Env" / "python" / "bio" / "bin" / "emapper.py"
_VERSION_URL = (
    "https://raw.githubusercontent.com/eggnogdb/eggnog-mapper/main/"
    "eggnogmapper/version.py"
)
_DB_REQUIRED_FILES = (
    "eggnog.db",
    "eggnog_proteins.dmnd",
    "eggnog.taxa.db",
    "eggnog.taxa.db.traverse.pkl",
    "go-basic.obo",
)
_DB_OPTIONAL_FILES = (
    "eggnog.db.annotcache",
    "eggnog.db.taxids.bin",
    "eggnog.db.fieldpresence.bin",
)
_OUTPUT_SUFFIXES = {
    "tsv": ".emapper.annotations",
    "gff": ".emapper.gff",
    "bg": ".query2GO.tsv",
}
_RECOGNIZED_SUFFIXES = (
    ".emapper.annotations",
    ".emapper.decorated.gff",
    ".emapper.gff",
    ".query2go.tsv",
    ".query2go.xls",
    ".annotations",
    ".gff",
    ".tsv",
)
_INSTALL_FREE_GB = 50.0


def default_eggnog_db_dir():
    return str(Path.home() / ".local" / "share" / "gntools" / "eggnog-mapper")


def find_emapper_executable():
    candidates = []
    env_path = os.environ.get(_EMAPPER_ENV)
    if env_path:
        candidates.append(env_path)
    # In the portable builds the bundled environment is on PATH; prefer it
    # over a separately installed ~/Env/python/bio copy.
    candidates.extend([
        shutil.which("emapper.py"),
        shutil.which("emapper"),
        shutil.which("eggnog-mapper"),
        str(_DEFAULT_EMAPPER),
    ])
    for candidate in candidates:
        if candidate and os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return os.path.realpath(candidate)
    for candidate in candidates:
        if candidate and os.path.isfile(candidate):
            return os.path.realpath(candidate)
    return None


def find_downloader_executable(emapper_bin):
    candidates = []
    env_path = os.environ.get(_DOWNLOADER_ENV)
    if env_path:
        candidates.append(env_path)
    if emapper_bin:
        candidates.append(
            os.path.join(os.path.dirname(os.path.realpath(emapper_bin)),
                         "download_eggnog_data.py")
        )
    candidates.append(shutil.which("download_eggnog_data.py"))
    for candidate in candidates:
        if candidate and os.path.isfile(candidate):
            return os.path.realpath(candidate)
    return None


def _python_for_emapper(emapper_bin):
    script = Path(emapper_bin).resolve()
    for name in ("python", "python3"):
        candidate = script.parent / name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
    return sys.executable


def _emapper_command(emapper_bin):
    if os.access(emapper_bin, os.X_OK):
        return [emapper_bin]
    return [_python_for_emapper(emapper_bin), emapper_bin]


def _downloader_command(downloader):
    if os.access(downloader, os.X_OK):
        return [downloader]
    return [_python_for_emapper(downloader), downloader]


def _parse_versions_from_text(text):
    mapper = None
    db_version = None
    match = re.search(r"emapper-+v?([0-9][^\s/]*)", text or "")
    if match:
        mapper = match.group(1)
    match = re.search(r"eggNOG DB version:\s*([^\s/]+)", text or "")
    if match and match.group(1).lower() != "unknown":
        db_version = match.group(1)
    return mapper, db_version


def read_mapper_versions(emapper_bin):
    """Return the installed mapper version and its expected DB version."""
    if not emapper_bin or not os.path.isfile(emapper_bin):
        return {}
    script_dir = os.path.dirname(os.path.realpath(emapper_bin))
    python = _python_for_emapper(emapper_bin)
    env = os.environ.copy()
    if os.path.isdir(os.path.join(script_dir, "eggnogmapper")):
        existing = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = script_dir + (
            os.pathsep + existing if existing else ""
        )
    code = (
        "from eggnogmapper.version import __VERSION__, __DB_VERSION__; "
        "print(__VERSION__); print(__DB_VERSION__)"
    )
    try:
        completed = subprocess.run(
            [python, "-c", code], cwd=script_dir, env=env,
            capture_output=True, text=True, timeout=15,
        )
    except (OSError, subprocess.SubprocessError):
        completed = None
    if completed is not None and completed.returncode == 0:
        lines = [line.strip() for line in completed.stdout.splitlines()
                 if line.strip()]
        if len(lines) >= 2:
            return {
                "mapper_version": lines[0],
                "db_version": lines[1],
                "version_text": " / ".join(lines),
            }
    try:
        completed = subprocess.run(
            _emapper_command(emapper_bin) + ["--version"],
            capture_output=True, text=True, timeout=20,
        )
    except (OSError, subprocess.SubprocessError):
        return {}
    text = (completed.stdout or "") + "\n" + (completed.stderr or "")
    mapper, db_version = _parse_versions_from_text(text)
    result = {"version_text": text.strip()}
    if mapper:
        result["mapper_version"] = mapper
    if db_version:
        result["db_version"] = db_version
    return result


def fetch_latest_versions(timeout=5):
    url = os.environ.get("EGGNOG_VERSION_URL", _VERSION_URL)
    request = urllib.request.Request(
        url, headers={"User-Agent": "GNtools/0.1.0"}
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        text = response.read(128 * 1024).decode("utf-8", "replace")
    version = re.search(
        r"__VERSION__\s*=\s*['\"]([^'\"]+)['\"]", text
    )
    db_version = re.search(
        r"__DB_VERSION__\s*=\s*['\"]([^'\"]+)['\"]", text
    )
    if not version or not db_version:
        raise ValueError("could not parse upstream eggNOG-mapper version")
    return {
        "mapper_version": version.group(1),
        "db_version": db_version.group(1),
    }


def read_local_db_version(db_dir):
    db_path = os.path.join(db_dir, "eggnog.db")
    if not os.path.isfile(db_path):
        return None
    uri = "file:" + quote(os.path.abspath(db_path)) + "?mode=ro"
    try:
        connection = sqlite3.connect(uri, uri=True)
        try:
            cursor = connection.cursor()
            cursor.execute("SELECT * FROM version LIMIT 1")
            row = cursor.fetchone()
            return str(row[0]) if row else None
        finally:
            connection.close()
    except (sqlite3.Error, OSError):
        return None


def inspect_database(db_dir, expected_db_version=None):
    db_dir = os.path.abspath(os.path.expanduser(db_dir or ""))
    info = {
        "path": db_dir,
        "exists": os.path.isdir(db_dir),
        "missing": [],
        "optional_missing": [],
        "version": None,
        "expected_version": expected_db_version,
        "compatible": None,
        "status": "not_installed",
    }
    if not info["exists"]:
        info["missing"] = list(_DB_REQUIRED_FILES)
        return info
    info["missing"] = [
        name for name in _DB_REQUIRED_FILES
        if not os.path.isfile(os.path.join(db_dir, name))
    ]
    info["optional_missing"] = [
        name for name in _DB_OPTIONAL_FILES
        if not os.path.isfile(os.path.join(db_dir, name))
    ]
    info["version"] = read_local_db_version(db_dir)
    if info["missing"]:
        info["status"] = "incomplete"
    else:
        info["status"] = "installed"
    if expected_db_version and info["version"]:
        info["compatible"] = info["version"] == expected_db_version
    return info


def compute_status(db_dir, include_remote=False):
    emapper_bin = find_emapper_executable()
    mapper_info = read_mapper_versions(emapper_bin) if emapper_bin else {}
    expected = mapper_info.get("db_version")
    db_info = inspect_database(db_dir, expected)
    status = {
        "db_dir": os.path.abspath(os.path.expanduser(db_dir or "")),
        "emapper_bin": emapper_bin,
        "mapper_version": mapper_info.get("mapper_version"),
        "expected_db_version": expected,
        "db": db_info,
        "latest": None,
        "remote_checked": False,
        "remote_error": None,
    }
    if include_remote:
        status["remote_checked"] = True
        if os.environ.get("GNTOOLS_EGGNOG_NO_REMOTE"):
            status["remote_error"] = "remote check disabled"
        else:
            try:
                status["latest"] = fetch_latest_versions()
            except Exception as exc:  # noqa: BLE001 - shown as unavailable
                status["remote_error"] = str(exc)
    return status


def _free_disk_bytes(path):
    target = Path(path).expanduser()
    while not target.exists():
        parent = target.parent
        if parent == target:
            break
        target = parent
    try:
        return shutil.disk_usage(str(target)).free
    except OSError:
        return None


def _log_process_output(stdout, stderr, log, max_lines=800):
    for stream in (stdout, stderr):
        lines = (stream or "").splitlines()
        for line in lines[:max_lines]:
            if line.strip():
                log("[eggNOG-mapper] " + line.rstrip())
        if len(lines) > max_lines:
            log(
                f"[eggNOG-mapper] … {len(lines) - max_lines} more line(s); "
                "see the terminal output."
            )


def install_eggnog_database(db_dir, emapper_bin, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    downloader = find_downloader_executable(emapper_bin)
    if not downloader:
        raise ValueError(
            "download_eggnog_data.py was not found next to eggNOG-mapper or "
            "on PATH; install the eggNOG-mapper package completely."
        )
    db_dir = os.path.abspath(os.path.expanduser(db_dir))
    os.makedirs(db_dir, exist_ok=True)
    command = _downloader_command(downloader) + [
        "-y", "--data_dir", db_dir,
    ]
    log(f"[GOAnno] Installing eggNOG database into {db_dir}")
    log("[GOAnno] " + shlex.join(command))
    completed = run_process(
        command, capture_output=True, text=True, cwd=db_dir,
    )
    _log_process_output(completed.stdout, completed.stderr, log)
    if completed.returncode != 0:
        raise RuntimeError(
            f"Database installation failed with exit code "
            f"{completed.returncode}. See the Log tab."
        )
    info = inspect_database(db_dir)
    if info["status"] != "installed":
        missing = ", ".join(info["missing"]) or "unknown files"
        raise RuntimeError(
            "The downloader finished but the database is incomplete; "
            f"missing: {missing}"
        )
    log(
        f"[GOAnno] Database installed: {db_dir} "
        f"(version {info['version'] or 'unknown'})"
    )
    return info


def _iter_fasta_stream(handle):
    header = None
    chunks = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header = line[1:].strip()
            chunks = []
        else:
            if header is None:
                header = "Query"
            chunks.append("".join(line.split()))
    if header is not None:
        yield header, "".join(chunks)


def _iter_fasta_records_any(path):
    if str(path).lower().endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as handle:
            yield from _iter_fasta_stream(handle)
    else:
        yield from iter_fasta_headers(path=path)


def _combine_types(types):
    types = {found for found in types if found != "Unknown"}
    if not types:
        return "Unknown"
    if types <= {"DNA", "RNA"}:
        return types.pop() if len(types) == 1 else "Nucleic"
    if len(types) == 1:
        return types.pop()
    return "Mixed"


def _detect_input_type(path):
    if not str(path).lower().endswith(".gz"):
        return detect_fasta_type(path)
    types = set()
    seen = 0
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as handle:
            for _header, sequence in _iter_fasta_stream(handle):
                chunk = sequence[:max(0, 200000 - seen)]
                found = detect_seq_type(chunk)
                if found != "Unknown":
                    types.add(found)
                seen += len(chunk)
                if seen >= 200000:
                    break
    except OSError:
        return "Unknown"
    return _combine_types(types)


def prepare_emapper_input(input_path, temp_root, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    input_type = _detect_input_type(input_path)
    if input_type not in ("DNA", "RNA", "Nucleic", "Mixed"):
        log(
            f"[GOAnno] Input detected as {input_type}; using it directly as "
            "protein FASTA."
        )
        return input_path, {
            "input_type": input_type,
            "translated": 0,
            "kept": 0,
            "skipped": 0,
            "internal_stops": 0,
        }
    translated_path = os.path.join(temp_root, "translated_proteins.faa")
    translated = 0
    kept = 0
    skipped = 0
    internal_stops = 0
    with open(translated_path, "w", encoding="utf-8", newline="\n") as out:
        for header, sequence in _iter_fasta_records_any(input_path):
            kind = detect_seq_type(sequence)
            translate = input_type != "Mixed" or kind in ("DNA", "RNA")
            if translate:
                protein = translate_sequence(sequence)
                protein = protein.rstrip("*")
                stops = protein.count("*")
                if stops:
                    internal_stops += stops
                    protein = protein.replace("*", "X")
                if not protein:
                    skipped += 1
                    continue
                out.write(format_fasta_record(header, protein))
                translated += 1
            else:
                out.write(format_fasta_record(header, sequence))
                kept += 1
    if translated + kept == 0:
        raise ValueError("No protein sequences could be prepared from the input.")
    log(
        f"[GOAnno] Input detected as {input_type}; translated {translated} "
        f"nucleotide/CDS record(s) with the standard genetic code table "
        f"({kept} protein record(s) kept, {skipped} skipped)."
    )
    if internal_stops:
        log(
            f"[GOAnno] {internal_stops} internal stop codon(s) were replaced "
            "with X after translation. Use protein input for reliable results."
        )
    return translated_path, {
        "input_type": input_type,
        "translated": translated,
        "kept": kept,
        "skipped": skipped,
        "internal_stops": internal_stops,
    }


def _count_data_lines(path):
    count = 0
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.strip() and not line.startswith("#"):
                    count += 1
    except OSError:
        pass
    return count


def _sequence_lengths(protein_fasta):
    lengths = {}
    for header, sequence in _iter_fasta_records_any(protein_fasta):
        query = (header.split() or ["Query"])[0]
        lengths[query] = len(sequence)
    return lengths


def _gff_escape(value):
    text = str(value if value is not None else "")
    replacements = (
        ("%", "%25"),
        (";", "%3B"),
        ("=", "%3D"),
        ("&", "%26"),
        ("\t", "%09"),
        ("\n", "%0A"),
        ("\r", "%0D"),
    )
    for old, new in replacements:
        text = text.replace(old, new)
    return text


def _annotation_rows(annotations_path):
    columns = None
    rows = []
    with open(annotations_path, "r", encoding="utf-8",
              errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                header = line.lstrip("#")
                parts = [part.strip() for part in header.split("\t")]
                if (columns is None and parts
                        and parts[0].lower() == "query"):
                    columns = parts
                continue
            parts = line.split("\t")
            if columns is None:
                continue
            row = {}
            for index, name in enumerate(columns):
                row[name] = parts[index] if index < len(parts) else ""
            rows.append(row)
    return rows


def annotations_to_gff(annotations_path, gff_path, sequence_lengths,
                       log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    rows = _annotation_rows(annotations_path)
    if not rows:
        raise ValueError(
            "The .emapper.annotations file contains no data rows to convert "
            "to GFF."
        )
    fields = (
        ("em_target", "seed_ortholog"),
        ("em_evalue", "evalue"),
        ("em_score", "score"),
        ("em_OGs", "eggNOG_OGs"),
        ("em_tax_ceiling", "tax_ceiling"),
        ("em_farthest_donor_lineage", "farthest_donor_lineage"),
        ("em_COG_cat", "COG_category"),
        ("em_GOs", "GOs"),
        ("em_EC", "EC"),
        ("em_KEGG_ko", "KEGG_ko"),
        ("em_KEGG_Pathway", "KEGG_Pathway"),
        ("em_KEGG_Module", "KEGG_Module"),
        ("em_KEGG_Reaction", "KEGG_Reaction"),
        ("em_KEGG_rclass", "KEGG_rclass"),
        ("em_BRITE", "BRITE"),
        ("em_KEGG_TC", "KEGG_TC"),
        ("em_CAZy", "CAZy"),
        ("em_BiGG_Reaction", "BiGG_Reaction"),
        ("em_PFAMs", "PFAMs"),
        ("em_annotation_confidence", "annotation_confidence"),
    )
    missing_lengths = set()
    with open(gff_path, "w", encoding="utf-8", newline="\n") as out:
        out.write("##gff-version 3\n")
        out.write("## created by GNtools from the eggNOG-mapper annotations "
                  "table\n")
        for row in rows:
            query = row.get("query", "").strip()
            if not query:
                continue
            length = sequence_lengths.get(query)
            if not length:
                missing_lengths.add(query)
                length = 1
            attrs = ["ID=" + _gff_escape(query)]
            preferred = row.get("Preferred_name", "").strip()
            if preferred and preferred != "-":
                attrs.append("Name=" + _gff_escape(preferred))
            for tag, column in fields:
                value = row.get(column, "").strip()
                if value and value not in ("-", "NA"):
                    attrs.append(
                        tag + "=" + _gff_escape(value)
                    )
            score = row.get("score", "").strip()
            if not score:
                score = "."
            out.write(
                "\t".join((
                    query, "eggNOG-mapper", "CDS",
                    "1", str(length), score, ".", ".",
                    ";".join(attrs),
                )) + "\n"
            )
    if missing_lengths:
        log(
            "[GOAnno] Warning: no protein length found for "
            + ", ".join(sorted(missing_lengths)[:10])
            + "; used end=1 for those GFF rows."
        )
    log(
        f"[GOAnno] Converted annotations to GFF: {len(rows)} row(s) -> "
        f"{gff_path}"
    )
    return len(rows)


def annotations_to_query2go(annotations_path, query2go_path, log=None):
    """Write a two-column gene->GO table for GO Enrichment."""
    if log is None:
        log = lambda message: None  # noqa: E731
    rows = _annotation_rows(annotations_path)
    genes = {}
    for row in rows:
        query = row.get("query", "").strip()
        if not query:
            continue
        go_ids = re.findall(r"GO:\d+", row.get("GOs", ""))
        if not go_ids:
            continue
        target = genes.setdefault(query, [])
        for go_id in go_ids:
            if go_id not in target:
                target.append(go_id)
    with open(query2go_path, "w", encoding="utf-8", newline="\n") as out:
        for query, go_ids in genes.items():
            out.write(query + "\t" + ",".join(go_ids) + "\n")
    if not genes:
        log(
            "[GOAnno] Warning: no GO annotations were found; "
            f"background file is empty: {query2go_path}"
        )
    log(
        f"[GOAnno] Wrote GO Enrichment background: {len(genes)} gene(s) -> "
        f"{query2go_path}"
    )
    return len(genes)


def run_eggnog_annotation(input_path, output_base, formats, db_dir,
                          emapper_bin, log=None, cpu=None, evalue=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(input_path):
        raise ValueError(f"Input FASTA not found: {input_path}")
    if not emapper_bin or not os.path.isfile(emapper_bin):
        raise ValueError(
            "eggNOG-mapper was not found. Expected "
            f"{_DEFAULT_EMAPPER} or emapper.py on PATH."
        )
    formats = [name for name in formats if name in _OUTPUT_SUFFIXES]
    if not formats:
        raise ValueError(
            "Select at least one output format: TSV, GFF, or background."
        )
    mapper_info = read_mapper_versions(emapper_bin)
    expected = mapper_info.get("db_version")
    db_info = inspect_database(db_dir, expected)
    if db_info["status"] != "installed":
        missing = ", ".join(db_info["missing"]) or "required database files"
        raise ValueError(
            "The eggNOG database is not installed completely. Missing: "
            f"{missing}. Click Install Database first."
        )
    if db_info["compatible"] is False:
        raise ValueError(
            f"Database version {db_info['version']} does not match "
            f"eggNOG-mapper's expected version {expected}. Reinstall the "
            "database with the installed eggNOG-mapper."
        )
    temp_root = tempfile.mkdtemp(prefix="gntools_eggnog_")
    try:
        emapper_input, prep = prepare_emapper_input(
            input_path, temp_root, log=log
        )
        work_dir = os.path.join(temp_root, "work")
        out_dir = os.path.join(temp_root, "out")
        tmp_dir = os.path.join(temp_root, "tmp")
        for directory in (work_dir, out_dir, tmp_dir):
            os.makedirs(directory, exist_ok=True)
        prefix = "eggnog_run"
        command = _emapper_command(emapper_bin) + [
            "-i", os.path.abspath(emapper_input),
            "--itype", "proteins",
            "-o", prefix,
            "--output_dir", out_dir,
            "--data_dir", os.path.abspath(db_dir),
            "--cpu", str(cpu if cpu and cpu > 0 else max_threads()),
        ]
        if evalue is not None:
            command.extend(["--evalue", str(evalue)])
        command.extend([
            "--temp_dir", tmp_dir,
            "--override",
        ])
        log("[GOAnno] " + shlex.join(command))
        completed = run_process(
            command, capture_output=True, text=True, cwd=work_dir,
        )
        _log_process_output(completed.stdout, completed.stderr, log)
        if completed.returncode != 0:
            raise RuntimeError(
                f"eggNOG-mapper failed with exit code {completed.returncode}. "
                "See the Log tab."
            )
        annotations_src = os.path.join(
            out_dir, f"{prefix}.emapper.annotations"
        )
        if not os.path.isfile(annotations_src):
            raise RuntimeError(
                "eggNOG-mapper finished but did not write the annotations "
                "TSV file."
            )
        gff_src = None
        if "gff" in formats:
            gff_src = os.path.join(out_dir, f"{prefix}.emapper.gff")
            annotations_to_gff(
                annotations_src, gff_src,
                _sequence_lengths(emapper_input), log=log,
            )
        bg_src = None
        if "bg" in formats:
            bg_src = os.path.join(out_dir, f"{prefix}.query2GO.tsv")
            annotations_to_query2go(annotations_src, bg_src, log=log)
        rows = _count_data_lines(annotations_src)
        gff_rows = _count_data_lines(gff_src) if gff_src else 0
        bg_rows = _count_data_lines(bg_src) if bg_src else 0
        output_base = os.path.abspath(os.path.expanduser(output_base))
        os.makedirs(os.path.dirname(output_base) or ".", exist_ok=True)
        outputs = []
        annotations_dest = output_base + _OUTPUT_SUFFIXES["tsv"]
        gff_dest = output_base + _OUTPUT_SUFFIXES["gff"]
        bg_dest = output_base + _OUTPUT_SUFFIXES["bg"]
        if "tsv" in formats:
            shutil.move(annotations_src, annotations_dest)
            outputs.append(annotations_dest)
            annotations_path = annotations_dest
        else:
            annotations_path = None
        if "gff" in formats:
            shutil.move(gff_src, gff_dest)
            outputs.append(gff_dest)
            gff_path = gff_dest
        else:
            gff_path = None
        if "bg" in formats:
            shutil.move(bg_src, bg_dest)
            outputs.append(bg_dest)
            bg_path = bg_dest
        else:
            bg_path = None
        preview_path = annotations_path or gff_path or bg_path
        for path in outputs:
            log(f"[GOAnno] Output: {path}")
        log(
            f"[GOAnno] Annotated {rows} query row(s)"
            + (f", {gff_rows} GFF row(s)" if gff_path else "")
            + (f", {bg_rows} background gene(s)" if bg_path else "")
            + "."
        )
        return {
            "outputs": outputs,
            "out_path": outputs[0],
            "annotations_path": annotations_path,
            "gff_path": gff_path,
            "bg_path": bg_path,
            "preview_path": preview_path,
            "rows": rows,
            "gff_rows": gff_rows,
            "bg_rows": bg_rows,
            "db_path": os.path.abspath(db_dir),
            "db_version": db_info["version"],
            "expected_db_version": expected,
            "mapper_version": mapper_info.get("mapper_version"),
            "input_type": prep["input_type"],
            "translated": prep["translated"],
            "kept": prep["kept"],
            "internal_stops": prep["internal_stops"],
            "formats": formats,
        }
    finally:
        shutil.rmtree(temp_root, ignore_errors=True)


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.config import config  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


def _input_output_base(input_path):
    path = Path(input_path)
    if path.suffix.lower() in (".gz", ".bz2"):
        path = path.with_suffix("")
    if path.suffix:
        path = path.with_suffix("")
    return str(path)


class GoAnnotationController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.db_dir_entry = self.builder.get_object("db_dir_entry")
        self.db_dir_btn = self.builder.get_object("db_dir_btn")
        self.install_btn = self.builder.get_object("install_db_button")
        self.check_status_btn = self.builder.get_object("check_status_button")
        self.mapper_status_label = self.builder.get_object(
            "mapper_status_label"
        )
        self.db_status_label = self.builder.get_object("db_status_label")
        self.db_version_label = self.builder.get_object("db_version_label")
        self.latest_label = self.builder.get_object("latest_label")
        self.stop_btn = self.builder.get_object("stop_button")
        self.outfmt_tsv_check = self.builder.get_object("outfmt_tsv_check")
        self.outfmt_gff_check = self.builder.get_object("outfmt_gff_check")
        self.outfmt_bg_check = self.builder.get_object("outfmt_bg_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.output_suffix_label = self.builder.get_object(
            "output_suffix_label"
        )

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Protein FASTA",
        )
        bind_file_chooser(
            self.db_dir_btn, self.db_dir_entry, self.window,
            mode="folder", title="Select eggNOG Database Folder",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save GO Annotation",
        )
        self._auto_output_base = ""
        self._updating_output = False
        self._status_generation = 0
        self._status_timeout_id = None
        self.input_entry.connect("changed", self._on_input_changed)
        self.output_entry.connect("changed", self._on_output_changed)
        self.db_dir_entry.connect("changed", self._on_db_dir_changed)
        for check in (
            self.outfmt_tsv_check,
            self.outfmt_gff_check,
            self.outfmt_bg_check,
        ):
            if check is not None:
                check.connect("toggled", self._update_suffix_preview)
        for entry, is_output in (
            (self.input_entry, False),
            (self.output_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)
        if self.stop_btn is not None:
            self.stop_btn.set_sensitive(False)
        self.install_btn.connect("clicked", self._on_install_clicked)
        self.check_status_btn.connect("clicked", self._on_check_status_clicked)
        self.run_btn.connect("clicked", self._on_run_clicked)
        self.db_dir_entry.set_text(str(config.eggnog_db_dir))
        if self._status_timeout_id is not None:
            GLib.source_remove(self._status_timeout_id)
            self._status_timeout_id = None
        self._update_suffix_preview()
        self._refresh_status_async(include_remote=True)

    # ---------- Output name / format handling ----------
    def _selected_formats(self):
        formats = []
        if self.outfmt_tsv_check is not None and self.outfmt_tsv_check.get_active():
            formats.append("tsv")
        if self.outfmt_gff_check is not None and self.outfmt_gff_check.get_active():
            formats.append("gff")
        if self.outfmt_bg_check is not None and self.outfmt_bg_check.get_active():
            formats.append("bg")
        return formats

    def _split_output_text(self, text):
        text = (text or "").strip()
        if not text:
            return "", "", "empty"
        if text == self._auto_output_base:
            return text, "", "none"
        expanded = os.path.expanduser(text)
        if os.path.isdir(expanded):
            return expanded, "", "directory"
        low = text.lower()
        for suffix in _RECOGNIZED_SUFFIXES:
            if low.endswith(suffix):
                return text[:-len(suffix)], text[-len(suffix):], "recognized"
        _base, ext = os.path.splitext(text)
        if ext:
            return text, ext, "unsupported"
        return text, "", "none"

    def _update_suffix_preview(self, *_args):
        if self.output_suffix_label is None:
            return
        _base, typed_suffix, typed_state = self._split_output_text(
            self.output_entry.get_text()
        )
        formats = self._selected_formats()
        text = " ".join(_OUTPUT_SUFFIXES[name] for name in formats) \
            or "(no output selected)"
        if typed_suffix and typed_state == "recognized":
            color = "#26a269"
        elif typed_suffix and typed_state == "unsupported":
            color = "#c01c28"
        else:
            color = "#3584e4"
        self.output_suffix_label.set_markup(
            f'<span foreground="{color}">{text}</span>'
        )

    def _on_input_changed(self, _entry):
        input_path = self.input_entry.get_text().strip()
        if not input_path or not os.path.isfile(input_path):
            return
        default_base = _input_output_base(input_path)
        current = self.output_entry.get_text().strip()
        if not current or current == self._auto_output_base:
            self._updating_output = True
            try:
                self.output_entry.set_text(default_base)
            finally:
                self._updating_output = False
            self._auto_output_base = default_base
        self._update_suffix_preview()

    def _on_output_changed(self, _entry):
        if self._updating_output:
            return
        self._auto_output_base = ""
        self._update_suffix_preview()

    def _on_drop(self, target, value, x, y, entry, is_output):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files or not files[0].get_path():
            return False
        path = files[0].get_path()
        if os.path.isdir(path) and not is_output:
            return False
        entry.set_text(path)
        return True

    def _output_base(self, input_path):
        typed_base, _suffix, state = self._split_output_text(
            self.output_entry.get_text()
        )
        default_base = _input_output_base(input_path)
        if not typed_base:
            base = default_base
        elif state == "directory":
            base = os.path.join(typed_base, os.path.basename(default_base))
        else:
            base = typed_base
        return os.path.abspath(os.path.expanduser(base))

    # ---------- Status ----------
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

    def _refresh_status_async(self, include_remote=False):
        db_dir = self.db_dir_entry.get_text().strip()
        self._status_generation += 1
        generation = self._status_generation
        self._set_label(self.db_status_label, "Database: checking…")
        if include_remote:
            self._set_label(self.latest_label, "Latest upstream: checking…")

        def worker():
            try:
                status = compute_status(
                    db_dir, include_remote=include_remote
                )
            except Exception as exc:  # noqa: BLE001 - displayed in the UI
                status = {"error": str(exc)}
            GLib.idle_add(self._apply_status, generation, status)

        threading.Thread(target=worker, daemon=True).start()

    def _apply_status(self, generation, status):
        if generation != self._status_generation:
            return False
        if "error" in status:
            self._set_label(
                self.mapper_status_label,
                f"Status error: {status['error']}", "#c01c28",
            )
            return False
        self._render_status(status)
        return False

    def _render_status(self, status):
        emapper_bin = status.get("emapper_bin")
        mapper_version = status.get("mapper_version")
        expected = status.get("expected_db_version")
        if emapper_bin:
            text = (
                f"eggNOG-mapper: {mapper_version or 'version unknown'} "
                f"at {emapper_bin}"
            )
            if expected:
                text += f" (expects eggNOG DB {expected})"
            self._set_label(
                self.mapper_status_label, text,
                "#26a269" if mapper_version else None,
            )
        else:
            self._set_label(
                self.mapper_status_label,
                "eggNOG-mapper: not found. Expected "
                f"{_DEFAULT_EMAPPER} or emapper.py on PATH.",
                "#c01c28",
            )

        db = status.get("db") or {}
        db_state = db.get("status", "not_installed")
        if db_state == "not_installed":
            self._set_label(
                self.db_status_label,
                "Database: not installed. Click Install Database to fetch the "
                "eggNOG 7 core data (~45 GB).",
                "#c01c28",
            )
            self._set_label(self.db_version_label, "Database version: —")
        elif db_state == "incomplete":
            missing = db.get("missing") or []
            shown = ", ".join(missing[:6])
            if len(missing) > 6:
                shown += f", … (+{len(missing) - 6})"
            self._set_label(
                self.db_status_label,
                f"Database: incomplete — missing {shown}",
                "#c01c28",
            )
            version_text = f"Database version: {db.get('version') or 'unknown'}"
            self._set_label(self.db_version_label, version_text)
        else:
            self._set_label(
                self.db_status_label,
                f"Database: installed at {db.get('path', '')}",
                "#26a269",
            )
            version = db.get("version")
            if version:
                text = f"Database version: {version}"
                if expected:
                    if db.get("compatible") is True:
                        text += f" — compatible with mapper (expects {expected})"
                        color = "#26a269"
                    else:
                        text += (
                            f" — incompatible; mapper expects {expected}. "
                            "Reinstall the database."
                        )
                        color = "#c01c28"
                else:
                    color = None
                self._set_label(self.db_version_label, text, color)
            else:
                self._set_label(
                    self.db_version_label,
                    "Database version: could not be read from eggnog.db",
                    "#c01c28",
                )

        if status.get("remote_checked"):
            latest = status.get("latest")
            if latest:
                latest_mapper = latest.get("mapper_version")
                latest_db = latest.get("db_version")
                text = (
                    f"Latest upstream: eggNOG-mapper {latest_mapper} / "
                    f"eggNOG DB {latest_db}"
                )
                local_mapper = status.get("mapper_version")
                local_db = db.get("version")
                if local_mapper and latest_mapper:
                    if local_mapper == latest_mapper:
                        text += " (mapper up to date"
                    else:
                        text += " (mapper update available"
                    if local_db and latest_db:
                        text += "; database up to date)" if local_db == latest_db \
                            else "; database update available)"
                    else:
                        text += ")"
                    color = "#26a269" if (
                        local_mapper == latest_mapper
                        and (not local_db or local_db == latest_db)
                    ) else "#c08a00"
                else:
                    color = None
                self._set_label(self.latest_label, text, color)
            else:
                self._set_label(
                    self.latest_label,
                    "Latest upstream: check unavailable"
                    + (f" ({status.get('remote_error')})"
                       if status.get("remote_error") else ""),
                )

    def _on_db_dir_changed(self, _entry):
        if self._status_timeout_id is not None:
            GLib.source_remove(self._status_timeout_id)
        self._status_timeout_id = GLib.timeout_add(
            600, self._debounced_status_refresh
        )

    def _debounced_status_refresh(self):
        self._status_timeout_id = None
        self._refresh_status_async(include_remote=False)
        return False

    def _on_check_status_clicked(self, _button):
        self._refresh_status_async(include_remote=True)

    def _persist_db_dir(self, db_dir):
        try:
            if str(config.eggnog_db_dir) != db_dir:
                config.set_eggnog_db_dir(db_dir)
        except OSError as error:
            self._append_log(
                f"[GOAnno] Could not save database folder in config: {error}"
            )

    # ---------- Background operations ----------
    def _run_task(self, work, done):
        if self._busy:
            return
        for button in (self.install_btn, self.check_status_btn):
            if button is not None:
                button.set_sensitive(False)

        def wrapped_done(result, error):
            for button in (self.install_btn, self.check_status_btn):
                if button is not None:
                    button.set_sensitive(True)
            done(result, error)

        run_cancellable(self, work, wrapped_done)

    def _on_install_clicked(self, _button):
        if self._busy:
            return
        db_dir = os.path.abspath(
            os.path.expanduser(self.db_dir_entry.get_text().strip() or "")
        )
        if not db_dir:
            self._append_log("[GOAnno] Error: database folder is not set.")
            return
        emapper_bin = find_emapper_executable()
        if not emapper_bin:
            self._append_log(
                "[GOAnno] Error: eggNOG-mapper was not found. Expected "
                f"{_DEFAULT_EMAPPER} or emapper.py on PATH."
            )
            return
        downloader = find_downloader_executable(emapper_bin)
        if not downloader:
            self._append_log(
                "[GOAnno] Error: download_eggnog_data.py was not found next "
                "to eggNOG-mapper or on PATH."
            )
            return
        try:
            os.makedirs(db_dir, exist_ok=True)
        except OSError as error:
            self._append_log(
                f"[GOAnno] Error: cannot create database folder: {error}"
            )
            return
        free = _free_disk_bytes(db_dir)
        if free is not None and free < _INSTALL_FREE_GB * 1024 ** 3:
            message = (
                f"Not enough free disk space at {db_dir}: "
                f"{free / 1024 ** 3:.1f} GB free, but the eggNOG 7 core "
                f"database needs about 45 GB (at least {_INSTALL_FREE_GB:.0f} "
                "GB free are required). Installation was not started."
            )
            self._append_log(f"[GOAnno] Error: {message}")
            self._set_label(self.db_status_label, message, "#c01c28")
            return
        self._persist_db_dir(db_dir)
        if free is not None:
            self._append_log(
                f"[GOAnno] Free disk at database folder: "
                f"{free / 1024 ** 3:.1f} GB. The eggNOG 7 core database is "
                "about 45 GB."
            )
        self._append_log(
            "[GOAnno] Warning: annotation is RAM-heavy. The ~22 GB eggnog.db "
            "annotcache/annotation phase can run out of memory even without "
            "--dbmem; 16 GB RAM is not sufficient for large runs."
        )

        def worker():
            return install_eggnog_database(
                db_dir, emapper_bin, log=self._append_log
            )

        def done(info, error):
            if error is not None:
                self._append_log(f"[GOAnno] Error: {error}")
                self._set_result(
                    "# GO Annotation — database installation\n\n"
                    f"Error:\n{error}\n"
                )
                self._refresh_status_async(include_remote=False)
                return
            self._append_log(
                f"[GOAnno] Database ready at {db_dir} "
                f"(version {info.get('version') or 'unknown'})."
            )
            self._set_result(
                "# GO Annotation — database installation\n\n"
                f"Database folder: {db_dir}\n"
                f"Database version: {info.get('version') or 'unknown'}\n"
                "Status: installed\n"
            )
            self._refresh_status_async(include_remote=True)

        self._run_task(worker, done)

    def _on_run_clicked(self, _button):
        if self._busy:
            return
        input_path = self.input_entry.get_text().strip()
        if not input_path or not os.path.isfile(input_path):
            self._append_log(
                f"[GOAnno] Error: input FASTA file not found: "
                f"{input_path or '(not set)'}"
            )
            return
        formats = self._selected_formats()
        if not formats:
            self._append_log(
                "[GOAnno] Error: select at least one output format: "
                "TSV, GFF, or background."
            )
            return
        db_dir = os.path.abspath(
            os.path.expanduser(self.db_dir_entry.get_text().strip() or "")
        )
        if not db_dir:
            self._append_log("[GOAnno] Error: database folder is not set.")
            return
        emapper_bin = find_emapper_executable()
        if not emapper_bin:
            self._append_log(
                "[GOAnno] Error: eggNOG-mapper was not found. Expected "
                f"{_DEFAULT_EMAPPER} or emapper.py on PATH."
            )
            return
        db_info = inspect_database(db_dir)
        if db_info["status"] != "installed":
            missing = ", ".join(db_info["missing"]) or "required files"
            self._append_log(
                "[GOAnno] Error: database is not completely installed; "
                f"missing: {missing}. Click Install Database first."
            )
            return
        base = self._output_base(input_path)
        self._persist_db_dir(db_dir)
        self._append_log(
            f"[GOAnno] Starting: {input_path} -> "
            + ", ".join(base + _OUTPUT_SUFFIXES[name] for name in formats)
        )

        def worker():
            return run_eggnog_annotation(
                input_path, base, formats, db_dir, emapper_bin,
                log=self._append_log,
            )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GOAnno] Error: {error}")
                self._set_result(f"# GO Annotation\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GOAnno] Finished: {stats['rows']} annotated query row(s)."
            )
            for path in stats.get("outputs", []):
                self._append_log(f"[GOAnno] Output: {path}")
            input_type = stats.get("input_type", "Unknown")
            translated = stats.get("translated", 0)
            lines = [
                "# GO Annotation (eggNOG-mapper)",
                f"Input: {input_path}",
                f"Input type: {input_type}",
            ]
            if translated:
                lines.append(
                    f"Translated nucleotide/CDS records: {translated} "
                    "(standard genetic code table). Translation may be "
                    "incorrect; use protein FASTA for reliable results."
                )
            if stats.get("internal_stops"):
                lines.append(
                    "Internal stop codons replaced with X: "
                    f"{stats['internal_stops']}"
                )
            lines.append(
                f"Database: {stats['db_path']} "
                f"(version {stats.get('db_version') or 'unknown'})"
            )
            if stats.get("mapper_version"):
                lines.append(
                    f"eggNOG-mapper: {stats['mapper_version']}"
                )
            format_labels = {
                "tsv": "TSV", "gff": "GFF", "bg": "Background"
            }
            lines.append(
                "Output formats: "
                + ", ".join(
                    format_labels.get(name, name.upper())
                    for name in stats.get("formats", [])
                )
            )
            for path in stats.get("outputs", []):
                lines.append(f"Output: {path}")
            lines.append(f"Annotation rows: {stats.get('rows', 0)}")
            if stats.get("gff_path"):
                lines.append(f"GFF rows: {stats.get('gff_rows', 0)}")
            if stats.get("bg_path"):
                lines.append(
                    f"Background genes: {stats.get('bg_rows', 0)}"
                )
            lines.append("")
            if stats.get("preview_path"):
                try:
                    with open(
                        stats["preview_path"], "r", encoding="utf-8",
                        errors="replace",
                    ) as reader:
                        preview = reader.read(200000)
                except OSError as exc:
                    preview = f"(could not read preview: {exc})"
                lines.append(preview)
            self._set_result("\n".join(lines))

        self._run_task(worker, done)

import io
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request

from Bio import SeqIO

from gntools.config import config

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL_NAME = "GNtools"
USER_AGENT = "GNtools/GTK4 NCBI fetch"

_NUCLEOTIDE_PREFIXES = ("NM_", "NR_", "NC_", "NG_", "NT_", "NW_", "NZ_", "XM_", "XR_", "AC_")
_PROTEIN_PREFIXES = ("NP_", "XP_", "WP_", "YP_", "AP_")


class NcbiError(RuntimeError):
    pass


def parse_id_list(text):
    """Parse IDs from a text area/list file.

    One ID per line is expected; commas/whitespace also separate IDs on a line.
    Blank lines and lines starting with '#' are ignored; inline '#' comments
    are stripped. Duplicate IDs are dropped and counted.
    """
    ids = []
    seen = set()
    duplicates = 0
    for raw in (text or "").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        for token in re.split(r"[\s,;]+", line):
            token = token.strip()
            if not token:
                continue
            if token in seen:
                duplicates += 1
                continue
            seen.add(token)
            ids.append(token)
    return ids, duplicates


def detect_id_kind(raw_id):
    """Classify a mixed NCBI ID.

    Returns (kind, value) where kind is one of: gene, gi, nucleotide, protein,
    accession, text.
    """
    value = (raw_id or "").strip()
    match = re.match(r"(?i)^geneid\s*[:=]\s*(\S+)$", value)
    if match:
        return "gene", match.group(1)
    match = re.match(r"(?i)^gi\s*[:=]?\s*(\d+)$", value)
    if match:
        return "gi", match.group(1)
    if value.isdigit():
        return "gi", value
    base = re.sub(r"\.\d+$", "", value)
    if base.upper().startswith(_NUCLEOTIDE_PREFIXES):
        return "nucleotide", value
    if base.upper().startswith(_PROTEIN_PREFIXES):
        return "protein", value
    if re.match(r"^[A-Za-z]{1,4}\d{5,}(\.\d+)?$", value):
        return "accession", value
    return "text", value


def extract_record_ids(text, seq_format):
    """Extract record IDs from fetched FASTA or GenBank/GenPept text."""
    fmt = (seq_format or "").lower()
    if fmt in ("fasta", "fa", "fna", "faa"):
        return re.findall(r"^>(\S+)", text, re.MULTILINE)
    try:
        records = list(SeqIO.parse(io.StringIO(text), "genbank"))
        ids = [record.id for record in records]
        if ids:
            return ids
    except Exception:
        pass
    return re.findall(r"^LOCUS\s+(\S+)", text, re.MULTILINE)


def sequence_rettype(db, seq_format):
    fmt = (seq_format or "").lower()
    if fmt in ("fasta", "fa", "fna", "faa"):
        return "fasta"
    if db == "protein":
        return "gp"
    return "gb"


class NcbiClient:
    def __init__(self, email=None, api_key=None, timeout=40):
        settings = config.settings
        self.email = (email if email is not None else settings.get("ncbi_email", "")) or ""
        self.api_key = (
            api_key if api_key is not None else settings.get("ncbi_api_key", "")
        ) or ""
        self.timeout = timeout
        self._last_request = 0.0

    def _throttle(self):
        interval = 0.11 if self.api_key else 0.35
        wait = interval - (time.monotonic() - self._last_request)
        if wait > 0:
            time.sleep(wait)
        self._last_request = time.monotonic()

    def _request(self, endpoint, params, retmode="json", retries=2):
        data = dict(params)
        data.setdefault("tool", TOOL_NAME)
        if self.email:
            data.setdefault("email", self.email)
        if self.api_key:
            data.setdefault("api_key", self.api_key)
        if retmode:
            data.setdefault("retmode", retmode)
        url = EUTILS_BASE + endpoint
        encoded = urllib.parse.urlencode(data).encode("utf-8")

        last_error = None
        for attempt in range(retries + 1):
            self._throttle()
            request = urllib.request.Request(
                url,
                data=encoded,
                headers={
                    "User-Agent": USER_AGENT,
                    "Content-Type": "application/x-www-form-urlencoded",
                },
            )
            try:
                with urllib.request.urlopen(request, timeout=self.timeout) as response:
                    raw = response.read()
                text = raw.decode("utf-8", errors="replace")
                if retmode == "json":
                    return json.loads(text)
                return text
            except urllib.error.HTTPError as exc:
                try:
                    body = exc.read().decode("utf-8", errors="replace")[:400]
                except Exception:
                    body = ""
                last_error = f"NCBI HTTP {exc.code}: {body}"
                if exc.code in (429, 500, 502, 503, 504) and attempt < retries:
                    time.sleep(1.5 * (attempt + 1))
                    continue
                raise NcbiError(last_error)
            except Exception as exc:
                last_error = str(exc)
                if attempt < retries:
                    time.sleep(1.0 * (attempt + 1))
                    continue
                raise NcbiError(last_error)
        raise NcbiError(last_error or "Unknown NCBI request error")

    def esearch(self, db, term, retmax=20, retstart=0):
        data = self._request(
            "esearch.fcgi",
            {
                "db": db,
                "term": term,
                "retmax": retmax,
                "retstart": retstart,
            },
        )
        result = data.get("esearchresult", {})
        if result.get("ERROR"):
            raise NcbiError(str(result["ERROR"]))
        ids = result.get("idlist", []) or []
        try:
            count = int(result.get("count", "0"))
        except (TypeError, ValueError):
            count = len(ids)
        return ids, count, result.get("querytranslation", "")

    def elink(self, dbfrom, db, ids):
        if not ids:
            return []
        data = self._request(
            "elink.fcgi",
            {
                "dbfrom": dbfrom,
                "db": db,
                "id": ",".join(str(i) for i in ids),
            },
        )
        linked = []
        seen = set()
        for linkset in data.get("linksets", []) or []:
            for linksetdb in linkset.get("linksetdbs", []) or []:
                for item in linksetdb.get("links", []) or []:
                    item = str(item)
                    if item not in seen:
                        seen.add(item)
                        linked.append(item)
        return linked

    def efetch(self, db, ids, rettype="fasta"):
        if not ids:
            return ""
        chunks = []
        chunk_size = 200
        for start in range(0, len(ids), chunk_size):
            chunk = ids[start:start + chunk_size]
            text = self._request(
                "efetch.fcgi",
                {
                    "db": db,
                    "id": ",".join(str(i) for i in chunk),
                    "rettype": rettype,
                    "retmode": "text",
                },
                retmode="text",
            )
            if text:
                chunks.append(text)
        return "\n".join(chunks)


def _search_accession(client, db, raw_id, retmax, queries):
    """Search an accession in a database, retrying without .version if needed."""
    term = f"{raw_id}[ACCN]"
    queries.append((db, term))
    ids, _count, _translation = client.esearch(db, term, retmax=retmax)
    if not ids:
        base = re.sub(r"\.\d+$", "", raw_id)
        if base != raw_id:
            term = f"{base}[ACCN]"
            queries.append((db, term))
            ids, _count, _translation = client.esearch(db, term, retmax=retmax)
    return ids


def search_sequence_id(client, db, raw_id, greedy=False, retmax=20):
    """Resolve a GI/accession in a fixed sequence database.

    Returns (uids, queries). Exact accession/GI queries are tried first; a
    version-stripped accession fallback is tried before giving up. When
    greedy is true, a raw free-text query is used as a last resort.
    """
    kind, value = detect_id_kind(raw_id)
    queries = []
    ids = []
    if kind == "gi":
        term = f"{value}[GI]"
        queries.append((db, term))
        ids, _count, _translation = client.esearch(db, term, retmax=retmax)
    elif kind in ("nucleotide", "protein", "accession"):
        ids = _search_accession(client, db, value, retmax, queries)
    else:
        term = raw_id
        queries.append((db, term))
        ids, _count, _translation = client.esearch(db, term, retmax=retmax)
    if not ids and greedy:
        if not queries or queries[-1] != (db, raw_id):
            queries.append((db, raw_id))
            ids, _count, _translation = client.esearch(db, raw_id, retmax=retmax)
    return ids, queries


def smart_resolve_id(client, raw_id, target_db, max_records=10, retmax=20):
    """Resolve one mixed NCBI ID to UIDs in target_db.

    Returns a dict with: input, detected, source_db, target_db, target_uids,
    status (OK/NO_HIT/NO_LINK), message and queries.
    """
    kind, value = detect_id_kind(raw_id)
    queries = []
    target_uids = []
    result = {
        "input": raw_id,
        "detected": kind,
        "source_db": "",
        "target_db": target_db,
        "target_uids": [],
        "status": "NO_HIT",
        "message": "",
        "queries": queries,
    }
    other_db = "nuccore" if target_db == "protein" else "protein"

    def finish(status, message=""):
        result["status"] = status
        result["message"] = message
        clean = []
        seen = set()
        for uid in target_uids:
            uid = str(uid)
            if uid not in seen:
                seen.add(uid)
                clean.append(uid)
        result["target_uids"] = clean[:max_records]
        return result

    if kind == "gene":
        term = f"{value}[UID]"
        queries.append(("gene", term))
        gene_ids, _count, _translation = client.esearch("gene", term, retmax=retmax)
        if not gene_ids and not value.isdigit():
            queries.append(("gene", value))
            gene_ids, _count, _translation = client.esearch(
                "gene", value, retmax=retmax
            )
        if not gene_ids:
            return finish("NO_HIT", "No gene record found.")
        result["source_db"] = "gene"
        if target_db == "gene":
            target_uids = gene_ids
        else:
            target_uids = client.elink("gene", target_db, gene_ids[:max_records])
        if not target_uids:
            return finish("NO_LINK", f"No linked {target_db} records found for this gene.")
        return finish("OK")

    if kind in ("nucleotide", "protein"):
        source_db = "nuccore" if kind == "nucleotide" else "protein"
        if source_db == target_db:
            ids = _search_accession(client, target_db, value, retmax, queries)
            if not ids:
                return finish("NO_HIT", f"No record found in {target_db}.")
            result["source_db"] = source_db
            target_uids = ids
            return finish("OK")
        ids = _search_accession(client, source_db, value, retmax, queries)
        if not ids:
            return finish("NO_HIT", f"No record found in {source_db}.")
        result["source_db"] = source_db
        target_uids = client.elink(source_db, target_db, ids[:max_records])
        if not target_uids:
            return finish(
                "NO_LINK",
                f"No linked {target_db} records found for this {source_db} accession.",
            )
        return finish("OK")

    if kind == "gi":
        for src_db in (target_db, other_db):
            term = f"{value}[GI]"
            queries.append((src_db, term))
            ids, _count, _translation = client.esearch(src_db, term, retmax=retmax)
            if not ids:
                continue
            result["source_db"] = src_db
            if src_db == target_db:
                target_uids = ids
                return finish("OK")
            target_uids = client.elink(src_db, target_db, ids[:max_records])
            if target_uids:
                return finish("OK")
            return finish("NO_LINK", f"No linked {target_db} records found for this GI.")
        return finish("NO_HIT", "No record found for this GI in nuccore or protein.")

    # Unknown accession or free text: try the target DB first, then the other DB.
    for src_db in (target_db, other_db):
        if kind == "accession":
            ids = _search_accession(client, src_db, value, retmax, queries)
        else:
            queries.append((src_db, value))
            ids, _count, _translation = client.esearch(
                src_db, value, retmax=retmax
            )
        if not ids:
            continue
        result["source_db"] = src_db
        if src_db == target_db:
            target_uids = ids
            return finish("OK")
        target_uids = client.elink(src_db, target_db, ids[:max_records])
        if target_uids:
            return finish("OK")
        return finish("NO_LINK", f"No linked {target_db} records found.")
    return finish("NO_HIT", "No NCBI record found.")


def smart_fetch_one(client, raw_id, target_db, seq_format, max_records=10):
    """Resolve and fetch one mixed ID. Returns (info_dict, fetched_text)."""
    info = smart_resolve_id(
        client, raw_id, target_db, max_records=max_records
    )
    if info["status"] != "OK":
        return info, ""
    rettype = sequence_rettype(target_db, seq_format)
    try:
        text = client.efetch(target_db, info["target_uids"], rettype=rettype)
    except NcbiError as exc:
        info["status"] = "FETCH_ERROR"
        info["message"] = str(exc)
        return info, ""
    record_ids = extract_record_ids(text, seq_format)
    if not text.strip() or not record_ids:
        info["status"] = "EMPTY"
        info["message"] = "NCBI returned no sequence records."
        return info, ""
    info["fetched_ids"] = record_ids
    return info, text

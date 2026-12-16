import re


def iter_fasta_headers(path=None, text=None):
    """Yield (header, sequence) from a FASTA file or pasted text.

    The header is the complete text after '>'. A raw sequence without a
    header is yielded with header "Query".
    """
    if path is not None:
        lines = open(path, "r", encoding="utf-8", errors="ignore")
        close_lines = True
    else:
        lines = (text or "").splitlines()
        close_lines = False
    header = None
    chunks = []
    try:
        for raw in lines:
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
    finally:
        if close_lines:
            lines.close()


def split_header(header):
    """Split a header into (id, rest), preserving whitespace before the description."""
    header = header.strip()
    if not header:
        return "Unnamed", ""
    match = re.match(r"(\S+)(.*)", header, re.DOTALL)
    if match:
        return match.group(1), match.group(2)
    return header, ""


def format_fasta_record(header, sequence, width=60):
    lines = [f">{header}"]
    lines.extend(sequence[i:i + width] for i in range(0, len(sequence), width))
    return "\n".join(lines) + "\n"


def detect_file_format(path):
    """Return 'fasta' or 'table' based on the first meaningful line of a file."""
    with open(path, "r", encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            return "fasta" if line.startswith(">") else "table"
    return "fasta"


def detect_text_format(text):
    for raw in (text or "").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        return "fasta" if line.startswith(">") else "table"
    return "fasta"


def parse_table_records(text):
    """Parse a table where the first column is the ID and the last column the sequence.

    Returns (records, errors) with records as (id_cell, sequence).
    """
    records = []
    errors = []
    for lineno, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if "\t" in raw:
            parts = raw.split("\t")
        elif "," in raw:
            parts = raw.split(",")
        else:
            parts = line.split()
        parts = [part.strip() for part in parts]
        if len(parts) < 2:
            errors.append(
                f"Line {lineno}: table row needs at least 2 columns "
                f"(ID ... sequence), got: {raw!r}"
            )
            continue
        record_id = parts[0]
        sequence = "".join(parts[-1].split())
        if not record_id or not sequence:
            errors.append(
                f"Line {lineno}: ID and sequence columns must not be empty."
            )
            continue
        records.append((record_id, sequence))
    return records, errors


def simplify_header(header, remove_from="", remove_version=False):
    """Simplify a FASTA header into an ID.

    * Default: keep the ID up to the first whitespace (NCBI accession style).
    * remove_from: cut the header at the first occurrence of this text. If the
      text matches at position 0 it is treated as a removable prefix.
    * remove_version: strip a trailing .<number> suffix (e.g. .1, .3).
    """
    text = header.strip()
    if remove_from:
        index = text.find(remove_from)
        if index > 0:
            text = text[:index]
        elif index == 0:
            text = text[len(remove_from):]
    text = text.strip()
    if not text:
        text = header.strip()
    parts = text.split()
    simplified = parts[0] if parts else ""
    if not simplified:
        return ""
    if remove_version:
        stripped = re.sub(r"\.\d+$", "", simplified)
        if stripped:
            simplified = stripped
    return simplified


def parse_rename_map(text):
    """Parse OldName<TAB>NewName lines. Returns (mapping, errors)."""
    mapping = {}
    errors = []
    for lineno, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if "\t" in line:
            parts = line.split("\t")
            old_name = parts[0].strip()
            new_name = parts[1].strip() if len(parts) > 1 else ""
        else:
            parts = line.split(None, 1)
            old_name = parts[0].strip() if parts else ""
            new_name = parts[1].strip() if len(parts) > 1 else ""
        if not old_name or not new_name:
            errors.append(
                f"Line {lineno}: expected OldName<TAB>NewName, got: {raw!r}"
            )
            continue
        mapping[old_name] = new_name
    return mapping, errors

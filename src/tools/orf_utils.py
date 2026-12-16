import bisect

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvnUu",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbnAa",
)

_FRAME_ORDER = {1: 0, 2: 1, 3: 2, -1: 3, -2: 4, -3: 5}


def normalize_sequence(sequence):
    return (sequence or "").upper().replace("U", "T")


def reverse_complement(sequence):
    return normalize_sequence(sequence).translate(_COMPLEMENT)[::-1]


def translate_codons(codons):
    return "".join(CODON_TABLE.get(codon, "X") for codon in codons)


def translate_sequence(sequence):
    """Translate complete codons in frame 1 using the standard codon table."""
    normalized = normalize_sequence(sequence)
    codons = [normalized[i:i + 3] for i in range(0, len(normalized) - 2, 3)]
    return translate_codons(codons)


def wrap_sequence(sequence, width=60):
    return "\n".join(
        sequence[i:i + width] for i in range(0, len(sequence), width)
    )


def six_frame_translations(sequence, include_reverse=True):
    """Translate all three forward frames and optionally three reverse frames."""
    normalized = normalize_sequence(sequence)
    frames = []
    strands = [("+", normalized)]
    if include_reverse:
        strands.append(("-", reverse_complement(normalized)))
    for strand, oriented in strands:
        for offset in range(3):
            codons = [
                oriented[i:i + 3]
                for i in range(offset, len(oriented) - 2, 3)
            ]
            frame = offset + 1 if strand == "+" else -(offset + 1)
            frames.append({"frame": frame, "protein": translate_codons(codons)})
    frames.sort(key=lambda item: _FRAME_ORDER.get(item["frame"], 99))
    return frames


def longest_orf_from_frames(frames):
    """Return (frame, peptide) for the longest stop-free translation segment."""
    best_frame = frames[0]["frame"] if frames else 1
    best_peptide = ""
    for frame in frames:
        for segment in frame["protein"].split("*"):
            if len(segment) > len(best_peptide):
                best_peptide = segment
                best_frame = frame["frame"]
    return best_frame, best_peptide


def find_orfs(
    sequence,
    require_start=True,
    require_stop=True,
    min_pep_len=30,
    include_reverse=True,
):
    """Find ORFs in six reading frames.

    Each result is a dict with start/end (0-based, end exclusive, original
    sequence coordinates), frame, length, info, pep and nt. Peptides and
    nucleotide sequences include a terminal stop codon when require_stop is
    true; min_pep_len is compared against the peptide length without a
    terminal stop.
    """
    normalized = normalize_sequence(sequence)
    if not normalized:
        return []
    results = []
    strands = [("+", normalized)]
    if include_reverse:
        strands.append(("-", reverse_complement(normalized)))
    for strand, oriented in strands:
        oriented_length = len(oriented)
        for offset in range(3):
            codons = [
                oriented[i:i + 3]
                for i in range(offset, oriented_length - 2, 3)
            ]
            if not codons:
                continue
            amino_acids = [CODON_TABLE.get(codon, "X") for codon in codons]
            stop_indices = [
                index for index, aa in enumerate(amino_acids) if aa == "*"
            ]
            starts = set()
            if require_start:
                starts.update(
                    index for index, codon in enumerate(codons) if codon == "ATG"
                )
            else:
                if amino_acids[0] != "*":
                    starts.add(0)
                for stop_index in stop_indices:
                    next_index = stop_index + 1
                    if (
                        next_index < len(amino_acids)
                        and amino_acids[next_index] != "*"
                    ):
                        starts.add(next_index)
                starts.update(
                    index for index, codon in enumerate(codons) if codon == "ATG"
                )

            for start in sorted(starts):
                if amino_acids[start] == "*":
                    continue
                position = bisect.bisect_right(stop_indices, start)
                next_stop = (
                    stop_indices[position] if position < len(stop_indices) else None
                )
                if require_stop:
                    if next_stop is None:
                        continue
                    end_exclusive = next_stop + 1
                    peptide = "".join(amino_acids[start:end_exclusive])
                    partial_3 = False
                else:
                    if next_stop is None:
                        end_exclusive = len(amino_acids)
                        partial_3 = True
                    else:
                        end_exclusive = next_stop
                        partial_3 = False
                    peptide = "".join(amino_acids[start:end_exclusive])
                partial_5 = codons[start] != "ATG"
                peptide_no_stop = (
                    peptide[:-1] if peptide.endswith("*") else peptide
                )
                if len(peptide_no_stop) < min_pep_len:
                    continue

                oriented_start = offset + start * 3
                oriented_end = offset + end_exclusive * 3
                if strand == "+":
                    start_original = oriented_start
                    end_original = oriented_end
                    frame = offset + 1
                else:
                    start_original = oriented_length - oriented_end
                    end_original = oriented_length - oriented_start
                    frame = -(offset + 1)
                infos = []
                if partial_5:
                    infos.append("Partial 5'")
                if partial_3:
                    infos.append("Partial 3'")
                results.append(
                    {
                        "start": start_original,
                        "end": end_original,
                        "frame": frame,
                        "length": end_original - start_original,
                        "info": ", ".join(infos),
                        "pep": peptide,
                        "nt": oriented[oriented_start:oriented_end],
                    }
                )
    results.sort(
        key=lambda orf: (
            _FRAME_ORDER.get(orf["frame"], 99),
            orf["start"],
            orf["end"],
        )
    )
    return results

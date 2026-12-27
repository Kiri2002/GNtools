use std::collections::BTreeSet;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct FrameTranslation {
    pub(crate) frame: i32,
    pub(crate) protein: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Orf {
    pub(crate) start: usize,
    pub(crate) end: usize,
    pub(crate) frame: i32,
    pub(crate) length: usize,
    pub(crate) info: String,
    pub(crate) pep: String,
    pub(crate) nt: String,
}

pub(crate) fn normalize_sequence(sequence: &str) -> String {
    sequence.to_uppercase().replace('U', "T")
}

pub(crate) fn clean_sequence(sequence: &str) -> String {
    normalize_sequence(sequence)
        .chars()
        .filter(|character| character.is_ascii_alphabetic())
        .collect()
}

fn complement(character: char) -> char {
    match character {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        'R' => 'Y',
        'Y' => 'R',
        'S' => 'S',
        'W' => 'W',
        'K' => 'M',
        'M' => 'K',
        'B' => 'V',
        'D' => 'H',
        'H' => 'D',
        'V' => 'B',
        'N' => 'N',
        'U' => 'A',
        other => other,
    }
}

pub(crate) fn reverse_complement(sequence: &str) -> String {
    normalize_sequence(sequence)
        .chars()
        .rev()
        .map(complement)
        .collect()
}

pub(crate) fn translate_codon(codon: &str) -> char {
    match codon {
        "TTT" | "TTC" => 'F',
        "TTA" | "TTG" | "CTT" | "CTC" | "CTA" | "CTG" => 'L',
        "ATT" | "ATC" | "ATA" => 'I',
        "ATG" => 'M',
        "GTT" | "GTC" | "GTA" | "GTG" => 'V',
        "TCT" | "TCC" | "TCA" | "TCG" | "AGT" | "AGC" => 'S',
        "CCT" | "CCC" | "CCA" | "CCG" => 'P',
        "ACT" | "ACC" | "ACA" | "ACG" => 'T',
        "GCT" | "GCC" | "GCA" | "GCG" => 'A',
        "TAT" | "TAC" => 'Y',
        "TAA" | "TAG" | "TGA" => '*',
        "CAT" | "CAC" => 'H',
        "CAA" | "CAG" => 'Q',
        "AAT" | "AAC" => 'N',
        "AAA" | "AAG" => 'K',
        "GAT" | "GAC" => 'D',
        "GAA" | "GAG" => 'E',
        "TGT" | "TGC" => 'C',
        "TGG" => 'W',
        "CGT" | "CGC" | "CGA" | "CGG" | "AGA" | "AGG" => 'R',
        "GGT" | "GGC" | "GGA" | "GGG" => 'G',
        _ => 'X',
    }
}

pub(crate) fn translate_sequence(sequence: &str) -> String {
    let normalized = normalize_sequence(sequence);
    let characters: Vec<char> = normalized.chars().collect();
    let mut protein = String::new();
    let mut index = 0usize;
    while index + 2 < characters.len() {
        let codon: String = characters[index..index + 3].iter().collect();
        protein.push(translate_codon(&codon));
        index += 3;
    }
    protein
}

pub(crate) fn wrap_sequence(sequence: &str, width: usize) -> String {
    let characters: Vec<char> = sequence.chars().collect();
    characters
        .chunks(width.max(1))
        .map(|chunk| chunk.iter().collect::<String>())
        .collect::<Vec<String>>()
        .join("\n")
}

fn frame_order(frame: i32) -> i32 {
    match frame {
        1 => 0,
        2 => 1,
        3 => 2,
        -1 => 3,
        -2 => 4,
        -3 => 5,
        _ => 99,
    }
}

fn frame_translation(oriented: &[char], offset: usize, frame: i32) -> FrameTranslation {
    let mut protein = String::new();
    let mut index = offset;
    while index + 2 < oriented.len() {
        let codon: String = oriented[index..index + 3].iter().collect();
        protein.push(translate_codon(&codon));
        index += 3;
    }
    FrameTranslation { frame, protein }
}

pub(crate) fn six_frame_translations(
    sequence: &str,
    include_reverse: bool,
) -> Vec<FrameTranslation> {
    let normalized = normalize_sequence(sequence);
    let forward: Vec<char> = normalized.chars().collect();
    let reverse: Vec<char> = if include_reverse {
        reverse_complement(&normalized).chars().collect()
    } else {
        Vec::new()
    };
    let mut frames = Vec::new();
    for offset in 0..3 {
        frames.push(frame_translation(&forward, offset, offset as i32 + 1));
    }
    if include_reverse {
        for offset in 0..3 {
            frames.push(frame_translation(&reverse, offset, -(offset as i32 + 1)));
        }
    }
    frames.sort_by_key(|frame| frame_order(frame.frame));
    frames
}

pub(crate) fn longest_orf_from_frames(frames: &[FrameTranslation]) -> (i32, String) {
    let mut best_frame = frames.first().map(|frame| frame.frame).unwrap_or(1);
    let mut best_peptide = String::new();
    for frame in frames {
        for segment in frame.protein.split('*') {
            if segment.chars().count() > best_peptide.chars().count() {
                best_peptide = segment.to_string();
                best_frame = frame.frame;
            }
        }
    }
    (best_frame, best_peptide)
}

pub(crate) fn find_orfs(
    sequence: &str,
    require_start: bool,
    require_stop: bool,
    min_pep_len: usize,
    include_reverse: bool,
) -> Vec<Orf> {
    let normalized = normalize_sequence(sequence);
    if normalized.is_empty() {
        return Vec::new();
    }
    let mut strands: Vec<(bool, Vec<char>)> = vec![(true, normalized.chars().collect())];
    if include_reverse {
        strands.push((false, reverse_complement(&normalized).chars().collect()));
    }
    let mut results = Vec::new();
    for (forward, oriented) in strands {
        let oriented_length = oriented.len();
        for offset in 0..3 {
            let mut codons = Vec::new();
            let mut index = offset;
            while index + 2 < oriented_length {
                codons.push(oriented[index..index + 3].iter().collect::<String>());
                index += 3;
            }
            if codons.is_empty() {
                continue;
            }
            let amino_acids: Vec<char> =
                codons.iter().map(|codon| translate_codon(codon)).collect();
            let stop_indices: Vec<usize> = amino_acids
                .iter()
                .enumerate()
                .filter_map(|(index, amino_acid)| (*amino_acid == '*').then_some(index))
                .collect();
            let mut starts = BTreeSet::new();
            for (index, codon) in codons.iter().enumerate() {
                if codon == "ATG" {
                    starts.insert(index);
                }
            }
            if !require_start {
                if amino_acids.first() != Some(&'*') {
                    starts.insert(0);
                }
                for stop_index in &stop_indices {
                    let next_index = stop_index + 1;
                    if next_index < amino_acids.len() && amino_acids[next_index] != '*' {
                        starts.insert(next_index);
                    }
                }
            }

            for start in starts {
                if amino_acids[start] == '*' {
                    continue;
                }
                let position = stop_indices.partition_point(|index| *index <= start);
                let next_stop = stop_indices.get(position).copied();
                let (end_exclusive, peptide, partial_3) = if require_stop {
                    let Some(stop_index) = next_stop else {
                        continue;
                    };
                    let end_exclusive = stop_index + 1;
                    (
                        end_exclusive,
                        amino_acids[start..end_exclusive].iter().collect::<String>(),
                        false,
                    )
                } else {
                    match next_stop {
                        Some(stop_index) => (
                            stop_index,
                            amino_acids[start..stop_index].iter().collect::<String>(),
                            false,
                        ),
                        None => (
                            amino_acids.len(),
                            amino_acids[start..].iter().collect::<String>(),
                            true,
                        ),
                    }
                };
                let partial_5 = codons[start] != "ATG";
                let peptide_no_stop = peptide.strip_suffix('*').unwrap_or(&peptide);
                if peptide_no_stop.chars().count() < min_pep_len {
                    continue;
                }

                let oriented_start = offset + start * 3;
                let oriented_end = offset + end_exclusive * 3;
                let (start_original, end_original, frame) = if forward {
                    (oriented_start, oriented_end, offset as i32 + 1)
                } else {
                    (
                        oriented_length - oriented_end,
                        oriented_length - oriented_start,
                        -(offset as i32 + 1),
                    )
                };
                let mut infos = Vec::new();
                if partial_5 {
                    infos.push("Partial 5'");
                }
                if partial_3 {
                    infos.push("Partial 3'");
                }
                results.push(Orf {
                    start: start_original,
                    end: end_original,
                    frame,
                    length: end_original - start_original,
                    info: infos.join(", "),
                    pep: peptide,
                    nt: oriented[oriented_start..oriented_end].iter().collect(),
                });
            }
        }
    }
    results.sort_by_key(|orf| (frame_order(orf.frame), orf.start, orf.end));
    results
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translation_helpers_match_python() {
        let sequence = "ATGGCCACCGGTTAA";
        assert_eq!(normalize_sequence("augccu"), "ATGCCT");
        assert_eq!(reverse_complement(sequence), "TTAACCGGTGGCCAT");
        assert_eq!(translate_sequence(sequence), "MATG*");
        assert_eq!(wrap_sequence("ABCDEFGHIJ", 4), "ABCD\nEFGH\nIJ");
        assert_eq!(wrap_sequence("", 60), "");
        assert_eq!(translate_codon("TAA"), '*');
        assert_eq!(translate_codon("NNN"), 'X');
    }

    #[test]
    fn six_frames_and_longest_match_python() {
        let frames = six_frame_translations("ATGGCCACCGGTTAA", true);
        let observed: Vec<(i32, &str)> = frames
            .iter()
            .map(|frame| (frame.frame, frame.protein.as_str()))
            .collect();
        assert_eq!(
            observed,
            vec![
                (1, "MATG*"),
                (2, "WPPV"),
                (3, "GHRL"),
                (-1, "LTGGH"),
                (-2, "*PVA"),
                (-3, "NRWP")
            ]
        );
        assert_eq!(longest_orf_from_frames(&frames), (-1, "LTGGH".to_string()));
        assert_eq!(longest_orf_from_frames(&[]), (1, String::new()));
    }

    fn orf_tuple(orf: &Orf) -> (usize, usize, i32, usize, &str, &str, &str) {
        (
            orf.start,
            orf.end,
            orf.frame,
            orf.length,
            orf.info.as_str(),
            orf.pep.as_str(),
            orf.nt.as_str(),
        )
    }

    #[test]
    fn find_orfs_modes_match_python() {
        let sequence = "ATGGCCACCGGTTAA";
        let orfs = find_orfs(sequence, true, true, 3, true);
        assert_eq!(orfs.len(), 1);
        assert_eq!(
            orf_tuple(&orfs[0]),
            (0, 15, 1, 15, "", "MATG*", "ATGGCCACCGGTTAA")
        );

        let orfs = find_orfs(sequence, true, false, 3, true);
        assert_eq!(orfs.len(), 1);
        assert_eq!(
            orf_tuple(&orfs[0]),
            (0, 12, 1, 12, "", "MATG", "ATGGCCACCGGT")
        );

        let orfs = find_orfs(sequence, false, true, 3, true);
        assert_eq!(orfs.len(), 1);
        assert_eq!(
            orf_tuple(&orfs[0]),
            (0, 15, 1, 15, "", "MATG*", "ATGGCCACCGGTTAA")
        );

        let orfs = find_orfs(sequence, false, false, 3, true);
        let observed: Vec<_> = orfs.iter().map(orf_tuple).collect();
        assert_eq!(
            observed,
            vec![
                (0, 12, 1, 12, "", "MATG", "ATGGCCACCGGT"),
                (
                    1,
                    13,
                    2,
                    12,
                    "Partial 5', Partial 3'",
                    "WPPV",
                    "TGGCCACCGGTT"
                ),
                (
                    2,
                    14,
                    3,
                    12,
                    "Partial 5', Partial 3'",
                    "GHRL",
                    "GGCCACCGGTTA"
                ),
                (
                    0,
                    15,
                    -1,
                    15,
                    "Partial 5', Partial 3'",
                    "LTGGH",
                    "TTAACCGGTGGCCAT"
                ),
                (2, 11, -2, 9, "Partial 5', Partial 3'", "PVA", "CCGGTGGCC"),
                (
                    1,
                    13,
                    -3,
                    12,
                    "Partial 5', Partial 3'",
                    "NRWP",
                    "AACCGGTGGCCA"
                )
            ]
        );
        assert!(find_orfs(sequence, true, true, 30, true).is_empty());
    }
}

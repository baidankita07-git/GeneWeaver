"""Detect PAM sites on both DNA strands."""

from typing import Dict, List

from crispr_scoring.reverse_complement import reverse_complement


def detect_bidirectional_pam_sites(
    sequence: str,
    pam_pattern: str = "NGG",
) -> List[Dict]:
    """Find PAM sites on forward and reverse DNA strands.

    N in the PAM pattern represents any DNA nucleotide.

    Coordinates are zero-based and end-exclusive, relative to
    the original forward-strand sequence.

    Reverse-strand coordinates are mapped back to the original
    sequence using the reverse-complement coordinate system.
    """

    if not isinstance(sequence, str):
        raise TypeError("Sequence must be a string.")

    if not isinstance(pam_pattern, str):
        raise TypeError("PAM pattern must be a string.")

    dna = "".join(sequence.upper().split())
    pattern = "".join(pam_pattern.upper().split())

    if not dna or not pattern:
        raise ValueError("Sequence and PAM pattern cannot be empty.")

    valid_bases = {"A", "T", "G", "C"}

    if set(dna) - valid_bases:
        raise ValueError("Sequence must contain only A, T, G and C.")

    if set(pattern) - (valid_bases | {"N"}):
        raise ValueError("PAM pattern supports only A, T, G, C and N.")

    reverse_dna = reverse_complement(dna)
    pam_sites = []

    def scan_strand(
        strand_sequence: str,
        strand_name: str,
    ) -> None:
        for start in range(len(strand_sequence) - len(pattern) + 1):
            candidate = strand_sequence[start:start + len(pattern)]

            is_match = all(
                expected == "N" or expected == actual
                for actual, expected in zip(candidate, pattern)
            )

            if not is_match:
                continue

            end = start + len(pattern)

            if strand_name == "forward":
                original_start = start
                original_end = end
            else:
                original_start = len(dna) - end
                original_end = len(dna) - start

            pam_sites.append({
                "pam_sequence": candidate,
                "pam_pattern": pattern,
                "strand": strand_name,
                "start": original_start,
                "end": original_end,
            })

    scan_strand(dna, "forward")
    scan_strand(reverse_dna, "reverse")

    return sorted(
        pam_sites,
        key=lambda site: (site["start"], site["strand"])
    )


if __name__ == "__main__":
    sample = "ATGCCAGGTTACCAT"

    results = detect_bidirectional_pam_sites(sample)

    for site in results:
        print(site)

CODON_TABLE = {
    "ATG": "Methionine",
    "TTT": "Phenylalanine",
    "TTC": "Phenylalanine",
    "TAA": "STOP",
    "TAG": "STOP",
    "TGA": "STOP",
    "GCT": "Alanine",
    "GCC": "Alanine",
    "GCA": "Alanine",
    "GCG": "Alanine"
}


class CodonAnalyzer:

    def analyze(self, sequence):
        sequence = sequence.upper()
        codons = [
            sequence[i:i + 3]
            for i in range(0, len(sequence) - 2, 3)
        ]

        results = []

        for codon in codons:
            results.append({
                "codon": codon,
                "amino_acid": CODON_TABLE.get(
                    codon, "Unknown"
                )
            })

        return results
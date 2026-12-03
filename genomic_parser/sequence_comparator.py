class SequenceComparator:

    def compare(self, sequence1, sequence2):
        sequence1 = sequence1.upper()
        sequence2 = sequence2.upper()

        if len(sequence1) != len(sequence2):
            raise ValueError("Sequences must have equal lengths")

        differences = []
        matches = 0

        for index, (base1, base2) in enumerate(
            zip(sequence1, sequence2)
        ):
            if base1 == base2:
                matches += 1
            else:
                differences.append({
                    "position": index,
                    "base1": base1,
                    "base2": base2
                })

        total = len(sequence1)

        return {
            "total_positions": total,
            "matching_positions": matches,
            "mismatches": len(differences),
            "similarity_percentage": round(
                (matches / total) * 100, 2
            ) if total else 0,
            "differences": differences
        }
import random


class SequenceMutator:

    BASES = ['A', 'T', 'G', 'C']

    def mutate(self, sequence, number_of_mutations=1):
        sequence = sequence.upper()

        if set(sequence) - set(self.BASES):
            raise ValueError("Invalid DNA sequence")

        if number_of_mutations < 0:
            raise ValueError("Mutation count cannot be negative")

        if number_of_mutations > len(sequence):
            raise ValueError("Too many mutations requested")

        mutated = list(sequence)

        positions = random.sample(
            range(len(sequence)),
            number_of_mutations
        )

        mutation_details = []

        for position in positions:
            original = mutated[position]

            alternatives = [
                base for base in self.BASES
                if base != original
            ]

            replacement = random.choice(alternatives)
            mutated[position] = replacement

            mutation_details.append({
                "position": position,
                "original": original,
                "replacement": replacement
            })

        return {
            "original_sequence": sequence,
            "mutated_sequence": ''.join(mutated),
            "mutations": mutation_details
        }
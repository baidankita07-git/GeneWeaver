class SequenceEncoder:

    ENCODING = {
        'A': 0,
        'C': 1,
        'G': 2,
        'T': 3
    }

    DECODING = {
        0: 'A',
        1: 'C',
        2: 'G',
        3: 'T'
    }

    def encode(self, sequence):
        sequence = sequence.upper()

        invalid = set(sequence) - set(self.ENCODING)

        if invalid:
            raise ValueError(f"Invalid DNA bases: {invalid}")

        return [self.ENCODING[base] for base in sequence]

    def decode(self, encoded_sequence):
        try:
            return ''.join(
                self.DECODING[value]
                for value in encoded_sequence
            )
        except KeyError as error:
            raise ValueError("Invalid encoded nucleotide") from error

    def verify(self, original, encoded):
        return self.encode(original) == encoded
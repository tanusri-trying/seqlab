"""Basic sequence utilities: FASTA reading, validation, and similarity measures."""

DNA_ALPHABET = set("ACGTN")
PROTEIN_ALPHABET = set("ACDEFGHIKLMNPQRSTVWYXBZUO")


def read_fasta(path):
    """Read a FASTA file and return a dict {id: sequence} (sequences uppercased)."""
    records = {}
    current_id = None
    chunks = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    records[current_id] = "".join(chunks).upper()
                current_id = line[1:].split()[0]
                chunks = []
            else:
                if current_id is None:
                    raise ValueError("FASTA file must start with a '>' header line")
                chunks.append(line)
    if current_id is not None:
        records[current_id] = "".join(chunks).upper()
    return records


def validate_sequence(seq, kind="dna"):
    """Return True if every character belongs to the DNA or protein alphabet."""
    alphabet = DNA_ALPHABET if kind == "dna" else PROTEIN_ALPHABET
    return len(seq) > 0 and set(seq.upper()) <= alphabet


def hamming_distance(a, b):
    """Number of positions at which two equal-length sequences differ."""
    if len(a) != len(b):
        raise ValueError("Hamming distance requires sequences of equal length")
    return sum(x != y for x, y in zip(a, b))


def percent_identity(a, b):
    """Percent identical positions between two equal-length (aligned) sequences."""
    if len(a) != len(b):
        raise ValueError("Percent identity requires sequences of equal length")
    if len(a) == 0:
        raise ValueError("Sequences must not be empty")
    matches = sum(x == y for x, y in zip(a, b))
    return 100.0 * matches / len(a)


def kmers(seq, k):
    """Return the set of all k-mers in a sequence."""
    if k <= 0:
        raise ValueError("k must be positive")
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def kmer_similarity(a, b, k=3):
    """Jaccard similarity (0 to 1) of the k-mer sets of two sequences."""
    set_a, set_b = kmers(a, k), kmers(b, k)
    if not set_a and not set_b:
        return 0.0
    return len(set_a & set_b) / len(set_a | set_b)

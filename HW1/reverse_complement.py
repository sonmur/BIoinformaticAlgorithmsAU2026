def reverse_complement(pattern: str) -> str:
    """Вернуть обратный комплемент строки из символов A, C, G и T."""
    complement = {"A": "T", "C": "G", "G": "C", "T": "A"}
    return "".join(complement[base] for base in reversed(pattern))

def hamming_distance(first: str, second: str) -> int:
    """Посчитать число несовпадений в двух строках одинаковой длины."""
    if len(first) != len(second):
        raise ValueError("Hamming distance requires strings of equal length")
    return sum(left != right for left, right in zip(first, second))


def neighbors(pattern: str, d: int) -> set[str]:
    """Вернуть все ДНК-строки, отличающиеся от pattern не более чем на d позиций."""
    if d < 0:
        raise ValueError("d must be non-negative")
    if d == 0 or not pattern:
        return {pattern}

    first_base = pattern[0]
    suffix = pattern[1:]
    result = set()
    for suffix_neighbor in neighbors(suffix, d):
        if hamming_distance(suffix, suffix_neighbor) < d:
            result.update(base + suffix_neighbor for base in "ACGT")
        else:
            result.add(first_base + suffix_neighbor)
    return result

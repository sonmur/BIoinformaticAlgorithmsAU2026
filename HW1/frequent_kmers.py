def frequent_words_with_mismatches_and_reverse_complements(
    text: str, k: int, d: int
) -> set[str]:
    """Найти все k-меры с максимальной суммой частот прямой и обратной форм."""
    from collections import Counter

    if __package__:
        from .neighbors import neighbors
        from .reverse_complement import reverse_complement
    else:
        from neighbors import neighbors
        from reverse_complement import reverse_complement

    if k <= 0:
        raise ValueError("k must be positive")
    if d < 0:
        raise ValueError("d must be non-negative")
    if k > len(text):
        return set()

    windows = Counter(text[start : start + k] for start in range(len(text) - k + 1))
    counts = Counter()
    for window, occurrences in windows.items():
        for candidate in neighbors(window, d):
            counts[candidate] += occurrences

    scores = {}
    for candidate, count in counts.items():
        complement = reverse_complement(candidate)
        score = count + counts[complement]
        scores[candidate] = score
        scores[complement] = score

    best_score = max(scores.values())
    return {candidate for candidate, score in scores.items() if score == best_score}

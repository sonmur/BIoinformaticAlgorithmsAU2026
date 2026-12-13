import sys

BASE_PARTNER = {"A": "U", "U": "A", "C": "G", "G": "C"}
MIN_HAIRPIN_SIZE = 3


def nussinov(sequence: str) -> list[tuple[int, int]]:
    sequence = sequence.strip().upper()
    if any(base not in BASE_PARTNER for base in sequence):
        raise ValueError("Use only A, C, G, and U in the RNA sequence.")

    size = len(sequence)
    best = [[0] * (size + 1) for _ in range(size + 1)]
    partner = [[None] * (size + 1) for _ in range(size + 1)]

    for left in range(size - 1, -1, -1):
        first_partner = left + MIN_HAIRPIN_SIZE + 1
        for end in range(first_partner + 1, size + 1):
            best[left][end] = best[left + 1][end]
            for right in range(first_partner, end):
                if sequence[right] != BASE_PARTNER[sequence[left]]:
                    continue

                score = 1 + best[left + 1][right] + best[right + 1][end]
                if score > best[left][end]:
                    best[left][end] = score
                    partner[left][end] = right

    pairs = []
    intervals = [(0, size)]
    while intervals:
        left, end = intervals.pop()
        if end - left <= MIN_HAIRPIN_SIZE + 1:
            continue

        right = partner[left][end]
        if right is None:
            intervals.append((left + 1, end))
        else:
            pairs.append((left + 1, right + 1))
            intervals.append((right + 1, end))
            intervals.append((left + 1, right))

    return pairs


def main() -> int:
    try:
        pairs = nussinov(sys.stdin.readline())
    except ValueError as error:
        print(error, file=sys.stderr)
        return 1

    print(" ".join(str(position) for pair in pairs for position in pair))
    return 0

if __name__ == "__main__":
    sys.exit(main())
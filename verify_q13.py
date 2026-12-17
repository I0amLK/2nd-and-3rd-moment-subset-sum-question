"""Check all second-moment targets over F_13 for k = 4, 5, 6."""

from collections import Counter
from itertools import combinations


def main():
    q = 13
    squares = [x * x % q for x in range(q)]
    for k in (4, 5, 6):
        counts = Counter(
            (sum(subset) % q, sum(squares[x] for x in subset) % q)
            for subset in combinations(range(q), k)
        )
        if len(counts) != q * q:
            missing = next(
                (a, b)
                for a in range(q)
                for b in range(q)
                if (a, b) not in counts
            )
            raise SystemExit(f"FAIL q={q} k={k}: missing target {missing}")
        print(
            f"q={q} k={k}: {len(counts)}/{q * q} targets, "
            f"{sum(counts.values())} subsets, minimum count {min(counts.values())}"
        )
    print("PASS: all three second-moment cases")


if __name__ == "__main__":
    main()

"""Reproduce (MC) by exact subset DP over finite fields."""

import argparse
from itertools import product
from math import isqrt


def fields():
    """Generate (q, p, degree) for the field orders in (MC)."""
    for p in range(5, 179):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        q, degree = p, 1
        while q <= 178:
            if q >= 19:
                yield q, p, degree
            q *= p
            degree += 1


def digits(x, p, width):
    return tuple(x // p**i % p for i in range(width))


def irreducible(p, degree):
    """Return the lower coefficients of a monic irreducible modulus."""
    if degree not in (2, 3):
        raise ValueError("The root test applies only in degrees 2 and 3.")
    for coeffs in product(range(p), repeat=degree):
        if coeffs[0] and all(
            (r**degree + sum(c * r**i for i, c in enumerate(coeffs))) % p
            for r in range(p)
        ):
            return coeffs
    raise RuntimeError("No irreducible modulus found")


def moments(q, p, degree):
    """Yield the packed field digits of (x, x^2, x^3) for every x."""
    if degree == 1:
        for x in range(q):
            yield x, x * x % p, x**3 % p
        return

    modulus = irreducible(p, degree)
    words = [digits(x, p, degree) for x in range(q)]

    def multiply(a, b):
        coeffs = [0] * (2 * degree - 1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                coeffs[i + j] += u * v
        for i in range(2 * degree - 2, degree - 1, -1):
            for j, c in enumerate(modulus):
                coeffs[i - degree + j] -= coeffs[i] * c
        return tuple(c % p for c in coeffs[:degree])

    for x in words:
        square = multiply(x, x)
        yield x + square + multiply(square, x)


def repeat_bits(pattern, width, repetitions):
    """Concatenate equal fixed-width patterns without a large division."""
    result = 0
    while repetitions:
        if repetitions & 1:
            result = (result << width) | pattern
        repetitions >>= 1
        if repetitions:
            pattern = (pattern << width) | pattern
            width *= 2
    return result


def coverage(q, p, degree, max_k):
    """Return bitsets of attainable triples for all sizes through max_k."""
    size = q**3
    full = (1 << size) - 1
    strides = [p**i for i in range(3 * degree)]
    patterns = [
        repeat_bits(1, p * stride, size // (p * stride))
        for stride in strides
    ]
    # The bit index of (s1, s2, s3) is s1 + q*s2 + q^2*s3.
    # Field addition translates each base-p digit independently.
    dp = [1] + [0] * max_k
    for seen, delta in enumerate(moments(q, p, degree), 1):
        rotations = []
        for digit, stride, pattern in zip(delta, strides, patterns):
            if digit:
                low = ((1 << ((p - digit) * stride)) - 1) * pattern
                rotations.append((digit * stride, (p - digit) * stride, low, full ^ low))

        # Descending sizes ensure the current field element is used at most once.
        for k in range(min(seen, max_k), 0, -1):
            if dp[k] == full:
                continue
            bits = dp[k - 1]
            if bits not in (0, full):
                for shift, wrap, low, high in rotations:
                    bits = ((bits & low) << shift) | ((bits & high) >> wrap)
            dp[k] |= bits

    return dp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int, metavar="Q", help="check just one field in (MC)")
    args = parser.parse_args()

    selected = sorted(entry for entry in fields() if args.field in (None, entry[0]))
    total = sum(q // 2 - 5 for q, _, _ in selected)
    if not selected:
        parser.error("--field must be a field order in (MC)")
    if args.field is None and (len(selected), total) != (38, 1550):
        raise SystemExit("FAIL: unexpected (MC) field or parameter count")

    for q, p, degree in selected:
        full = (1 << q**3) - 1
        dp = coverage(q, p, degree, q // 2)
        for k in range(6, q // 2 + 1):
            if dp[k] != full:
                i = (full ^ dp[k]).bit_length() - 1
                target = (i % q, i // q % q, i // q**2)
                raise SystemExit(f"FAIL q={q} k={k}: missing target {target}")
        basis = ""
        if degree > 1:
            coeffs = irreducible(p, degree) + (1,)
            basis = f"; modulus coefficients (constant first): {coeffs}"
        print(f"q={q} p={p} k=6..{q // 2}: all {q**3} targets per size{basis}", flush=True)

    print(f"PASS (MC): {len(selected)} fields, {total} pairs (q,k)")


if __name__ == "__main__":
    main()

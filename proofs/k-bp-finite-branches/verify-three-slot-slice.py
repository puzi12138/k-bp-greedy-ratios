"""Exact certificate for the three-slot slice at alpha=9/10. Standard library."""

from fractions import Fraction as F


def linear_cut(prices, start, last, alpha):
    counts = (1, 1, 4, 1, 1, 1)
    e = start - 1
    linear = sum(counts[i] * (prices[e] - prices[i]) for i in range(start, last))
    capped = sum(counts[i] * prices[i] for i in range(last, len(prices)))
    return alpha * sum(prices[:e]) + linear + alpha * capped / (1 - alpha)


def coefficient(prices, beta, sharing):
    total = sum(prices)
    return (total + 3 * prices[2] - beta * prices[0] + (1 - beta / ALPHA) * sharing) / total


ALPHA = F(9, 10)
CUTS = [(e, k) for e in range(1, 7) for k in range(e, 7)]
KNOTS = (F(0), F(63, 248), F(24, 29), ALPHA)
PROFILES = (
    (1, F(17, 20), F(17, 20), F(1, 10), F(17, 200), F(13, 1000)),
    (1, 1, 1, F(1, 10), F(1, 10), F(1, 10)),
    (1, 1, 1, 0, 0, 0),
)
LINES = ((F(190, 69), F(5720, 4347)), (F(30, 11), F(40, 33)), (F(2), F(1, 3)))
CERTIFICATES = (
    {(1, 3): F(4, 69), (1, 4): F(25, 207), (2, 4): F(20, 207), (4, 6): F(50, 69)},
    {(1, 3): F(31, 356), (1, 4): F(75, 356), (4, 6): F(125, 178)},
    {(1, 3): F(1)},
    {(1, 3): F(1)},
)


def main():
    shares = [min(linear_cut(p, e, k, ALPHA) for e, k in CUTS) for p in PROFILES]
    assert shares == [F(633, 250), F(27, 10), 0]
    for i, beta in enumerate(KNOTS):
        upper = max(a - c * beta for a, c in LINES)
        weights = CERTIFICATES[i]
        assert sum(weights.values()) == 1 and min(weights.values()) >= 0
        for j in range(1, 7):
            step = [int(t <= j) for t in range(1, 7)]
            cut_bound = sum(w * linear_cut(step, e, k, ALPHA) for (e, k), w in weights.items())
            assert coefficient(step, beta, cut_bound) <= upper
        for branch in range(max(0, i - 1), min(2, i) + 1):
            assert coefficient(PROFILES[branch], beta, shares[branch]) == upper
        print(f"beta={beta}, sharp inverse coefficient={upper}")
    ratio = (1 - F(1, 5)) / coefficient(PROFILES[0], F(1, 5), shares[0])
    assert ratio == F(8694, 27065)
    print(f"Gamma(3,3,3;9/10,1/5)={ratio}")


if __name__ == "__main__":
    main()

"""Check the height cut, right derivative, and row cut using exact arithmetic."""

from fractions import Fraction
from random import Random


ZERO = Fraction(0)
ONE = Fraction(1)


def verify_table(prices, capacity, alpha):
    q = ONE - alpha
    costs = sum(prices, ZERO) / capacity
    cutoff_rows = tuple(range(capacity - 1, len(prices) - 1, capacity))

    def share(height, price):
        return min(max(height - price, ZERO), alpha * price / q)

    def call(height):
        return sum((max(price - height, ZERO) for price in prices), ZERO) / capacity

    levels = sorted({ZERO, ONE, *prices, *(price / q for price in prices if price <= q)})
    heights = levels + [(low + high) / 2 for low, high in zip(levels, levels[1:])]
    height_cuts = []
    for height in heights:
        high_prices = [price for price in prices if price > height]
        prefix = alpha * sum(high_prices, ZERO) / capacity
        ordinary = sum((share(height, price) for price in prices), ZERO) / capacity
        extra = sum(share(height, prices[row]) for row in cutoff_rows)
        cut = prefix + ordinary + extra
        right_slope = -Fraction(len(high_prices), capacity)
        from_call = (
            (1 + alpha) * call(height)
            - alpha * height * right_slope
            - call(q * height) / q
            + alpha * costs / q
            + extra
        )
        assert cut == from_call, (capacity, alpha, prices, height, cut, from_call)
        height_cuts.append(cut)

    row_cuts = []
    for row, height in enumerate(prices):
        prefix = alpha * sum(prices[:row], ZERO) / capacity
        ordinary = sum((share(height, price) for price in prices[row + 1 :]), ZERO) / capacity
        extra = sum(share(height, prices[cutoff]) for cutoff in cutoff_rows if cutoff > row)
        row_cuts.append(prefix + ordinary + extra)
    assert min(height_cuts) == min(row_cuts), (capacity, alpha, prices)
    return len(heights)


def main():
    random = Random(1001)
    tables = 64
    checks = 0
    for _ in range(tables):
        alpha = Fraction(random.randrange(1, 19), 20)
        capacity = random.randrange(1, 8)
        stages = random.randrange(2, 5)
        prices = sorted(
            (Fraction(random.randrange(21), 20) for _ in range(stages * capacity)),
            reverse=True,
        )
        checks += verify_table(prices, capacity, alpha)

    print(f"Passed {checks:,} exact height checks and {tables} row-cut minimum checks.")


if __name__ == "__main__":
    main()

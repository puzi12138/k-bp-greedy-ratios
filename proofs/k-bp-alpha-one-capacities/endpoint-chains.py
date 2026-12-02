#!/usr/bin/env python3
"""Exact finite evaluator for the alpha=1 deadline-chain formula.

The program uses exact rational arithmetic and has no external dependencies.  It
enumerates label orders, admissible serial deadline tables, and every positive
price-drop support.  Each support is reduced by the scalar recurrence in
general.en.md, then scored by (B - beta + r W) / H.

Examples
--------
    python endpoint-chains.py 1,1,1 1/5
    python endpoint-chains.py 2,2,2,2 1/5
    python endpoint-chains.py --self-test
"""

from __future__ import annotations

import argparse
import itertools
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable, Sequence


ZERO = Fraction(0)
ONE = Fraction(1)


def as_fraction(value: str | int | Fraction) -> Fraction:
    """Parse an integer, decimal, or ``p/q`` as an exact Fraction."""
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    text = str(value).strip()
    if "/" in text:
        numerator, denominator = text.split("/", 1)
        return Fraction(int(numerator), int(denominator))
    return Fraction(text)


@dataclass(frozen=True)
class DeadlineTable:
    """One serial deadline table and the range on which positive prices live."""

    order: tuple[int, ...]
    capacities: tuple[int, ...]
    deadlines: tuple[int, ...]
    prefix_count: tuple[int, ...]
    last_deadline: int
    price_length: int
    admissible: bool
    moved_large_label: bool

    def M(self, step: int) -> int:
        """Return the number of deadlines at or before ``step``."""
        if step <= 0:
            return 0
        if step >= self.last_deadline:
            return len(self.deadlines)
        # ``prefix_count`` has one entry for each integer step 1,...,D.
        return self.prefix_count[step - 1]


@dataclass(frozen=True)
class Candidate:
    table: DeadlineTable
    support: tuple[int, ...]
    prices: tuple[Fraction, ...]
    H: Fraction
    B: Fraction
    W: Fraction

    def score(self, beta: Fraction) -> Fraction:
        return (self.B - beta + (ONE - beta) * self.W) / self.H


def _deadline_data(order: Sequence[int]) -> tuple[tuple[int, ...], tuple[int, ...], int]:
    """Build the earliest-P deadline multiset for one serial order."""
    capacities = tuple(order)
    total = sum(capacities)
    cumulative = 0
    raw: list[int] = []
    for capacity in capacities:
        for step in range(cumulative + 1, cumulative + capacity + 1):
            raw.append(step)
            if step == cumulative + capacity:
                raw.extend([step] * capacity)
        cumulative += capacity
    deadlines = tuple(raw[:total])
    last = deadlines[-1]
    multiplicities = Counter(deadlines)
    prefix = tuple(itertools.accumulate(multiplicities[step] for step in range(1, last + 1)))
    return deadlines, prefix, last


def order_admissible(order: Sequence[int], last_deadline: int) -> bool:
    """Apply condition (S2) from the finite serial theorem."""
    total = sum(order)
    cumulative = 0
    for capacity in order:
        if cumulative < last_deadline <= cumulative + capacity:
            c = capacity
            m = cumulative
            after = total - cumulative - capacity
            t = min(c, total - 2 * m)
            if t < c:
                return after >= t
            return after >= c - 1
        cumulative += capacity
    raise AssertionError("last deadline is outside the serial stages")


def distinct_orders(capacities: Sequence[int]) -> Iterable[tuple[int, ...]]:
    """Yield each distinct order once even when several capacities are equal."""
    if not capacities:
        yield ()
        return
    for value in sorted(set(capacities)):
        j = capacities.index(value)
        for suffix in distinct_orders(capacities[:j] + capacities[j + 1 :]):
            yield (value,) + suffix


def build_tables(capacities: Sequence[int]) -> list[DeadlineTable]:
    """Enumerate the tables retained by the theorem for a capacity vector."""
    capacities = tuple(capacities)
    if len(capacities) < 2 or any(type(c) is not int or c <= 0 for c in capacities):
        raise ValueError("give at least two positive integer capacities")
    total = sum(capacities)
    largest = max(capacities)
    tables: list[DeadlineTable] = []

    if 2 * largest <= total:
        orders: Iterable[tuple[int, ...]] = distinct_orders(capacities)
        for order in orders:
            deadlines, prefix, last = _deadline_data(order)
            if not order_admissible(order, last):
                continue
            tables.append(
                DeadlineTable(
                    order=order,
                    capacities=capacities,
                    deadlines=deadlines,
                    prefix_count=prefix,
                    last_deadline=last,
                    price_length=last,
                    admissible=True,
                    moved_large_label=False,
                )
            )
        return tables

    # A capacity strictly larger than half the total is unique.  The theorem
    # moves it to the last stage and allows prices only on the first P-c rows.
    large_index = capacities.index(largest)
    rest = capacities[:large_index] + capacities[large_index + 1 :]
    for rest_order in distinct_orders(rest):
        order = rest_order + (largest,)
        deadlines, prefix, last = _deadline_data(order)
        tables.append(
            DeadlineTable(
                order=order,
                capacities=capacities,
                deadlines=deadlines,
                prefix_count=prefix,
                last_deadline=last,
                price_length=total - largest,
                admissible=order_admissible(order, last),
                moved_large_label=True,
            )
        )
    return tables


def chain_candidate(table: DeadlineTable, support: Sequence[int]) -> Candidate | None:
    """Compute one scalar-recursion candidate for a support ``T``."""
    points = tuple(int(point) for point in support)
    if not points or any(point < 1 or point > table.price_length for point in points):
        return None
    if any(left >= right for left, right in zip(points, points[1:])):
        return None

    previous = 0
    widths: list[int] = []
    remaining: list[int] = []
    for point in points:
        widths.append(point - previous)
        remaining.append(len(table.deadlines) - table.M(point))
        previous = point

    prices = [ONE]
    if len(points) >= 2:
        for index in range(len(points) - 2):
            width = widths[index]
            count = remaining[index]
            if count <= 0:
                return None
            next_price = Fraction(count - width, count) * prices[-1]
            prices.append(next_price)
        width = widths[-2]
        count = remaining[-2]
        final_count = remaining[-1]
        final_width = widths[-1]
        denominator = count - max(final_count - final_width, 0)
        if denominator <= 0:
            return None
        final_price = Fraction(count - width, denominator) * prices[-1]
        prices.append(final_price)

    if not (prices[0] == ONE and all(prices[i] > prices[i + 1] > ZERO for i in range(len(prices) - 1))):
        return None

    H = sum(Fraction(width * price) for width, price in zip(widths, prices))
    if H <= 0:
        return None
    B = ZERO
    previous_count = 0
    for point, price in zip(points, prices):
        count = table.M(point)
        B += (count - previous_count) * price
        previous_count = count
    W = H - max(widths[-1] - remaining[-1], 0) * prices[-1]
    if W < 0:
        return None
    return Candidate(table, points, tuple(prices), H, B, W)


def candidates_for_table(table: DeadlineTable) -> Iterable[Candidate]:
    """Enumerate every nonempty price-drop support for one table."""
    for size in range(1, table.price_length + 1):
        for support in itertools.combinations(range(1, table.price_length + 1), size):
            candidate = chain_candidate(table, support)
            if candidate is not None:
                yield candidate


def solve(capacities: Sequence[int], beta: Fraction = ZERO) -> tuple[Fraction, Candidate]:
    """Return ``(r/Gamma, maximizing candidate)`` exactly."""
    beta = as_fraction(beta)
    if not (ZERO <= beta < ONE):
        raise ValueError("beta must satisfy 0 <= beta < 1")
    tables = build_tables(capacities)
    if not tables:
        raise ValueError("no admissible serial table was generated")
    best: tuple[Fraction, Candidate] | None = None
    for table in tables:
        for candidate in candidates_for_table(table):
            score = candidate.score(beta)
            if best is None or score > best[0]:
                best = score, candidate
    assert best is not None
    return best


def _four_lines(n: int, beta: Fraction) -> Fraction:
    """Four-equal-capacity closed form used for independent checks."""
    A = 3 - Fraction(n + 1, n) * beta
    B = Fraction(2 * n - 1, 6 * n * n - 4 * n + 1) * (8 * n - (2 * n + 3) * beta)
    C = Fraction(8, 3) - Fraction(2 * (n + 1), 3 * n) * beta
    D = 2 - Fraction(1, 2 * n) * beta
    return max(A, B, C, D) if n >= 2 else max(A, C, D)


def self_test() -> None:
    for beta in (ZERO, Fraction(1, 5), Fraction(4, 5)):
        for n in range(1, 5):
            score, _ = solve((n,) * 3, beta)
            assert score == 3 - beta - beta / n

    for n in range(1, 6):
        for beta in (ZERO, Fraction(1, 5), Fraction(2, 3), Fraction(3, 4), Fraction(4, 5), Fraction(99, 100)):
            score, _ = solve((n,) * 4, beta)
            assert score == _four_lines(n, beta), (n, beta, score)

    # For these unequal capacities both the envelope and a realizing profile
    # have an independent four-coordinate dual certificate in the supplement.
    for beta in (ZERO, Fraction(2, 7), Fraction(1, 2), Fraction(15, 22), Fraction(9, 10), Fraction(99, 100)):
        score, winner = solve((2, 2, 5), beta)
        expected = max(3 - 3 * beta / 2, (180 - 81 * beta) / 61,
                       (45 - 18 * beta) / 16, (9 - 2 * beta) / 4)
        assert score == expected and winner.table.moved_large_label
    assert _deadline_data((2, 5))[1][:2] == (1, 4)

    checked = 0
    for capacities in ((1, 2), (1, 3, 3), (2, 2, 5), (2, 3, 4), (3, 3, 3, 3)):
        for table in build_tables(capacities):
            for candidate in candidates_for_table(table):
                prices = [ZERO] * table.last_deadline
                previous = 0
                for end, level in zip(candidate.support, candidate.prices):
                    prices[previous:end] = [level] * (end - previous)
                    previous = end
                quotes = [prices[d - 1] for d in table.deadlines]
                cuts = [sum(prices[:e]) + sum(max(ZERO, b - p) for p in quotes)
                        for e, b in enumerate(prices)]
                assert min(cuts) == candidate.W
                checked += 1
    print(f"{checked} supports checked against direct prefix cuts")


def format_fraction(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capacities", nargs="?", help="comma-separated positive capacities")
    parser.add_argument("beta", nargs="?", default="0", help="beta as p/q or decimal")
    parser.add_argument("--self-test", action="store_true", help="run exact internal checks")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        print("self-test passed")
        return
    if args.capacities is None:
        parser.error("capacities is required unless --self-test is used")
    try:
        capacities = tuple(int(item.strip()) for item in args.capacities.split(","))
        beta = as_fraction(args.beta)
        if len(capacities) < 2 or min(capacities) < 1:
            raise ValueError("give at least two positive integer capacities")
        if beta == ONE:
            print("Gamma = 0 (pure pair reward)")
            return
        coefficient, candidate = solve(capacities, beta)
    except (ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    gamma = (ONE - beta) / coefficient
    print(f"r/Gamma = {format_fraction(coefficient)}")
    print(f"Gamma = {format_fraction(gamma)}")
    print(f"order = {candidate.table.order}")
    print(f"price length = {candidate.table.price_length}")
    print(f"support = {candidate.support}")
    print("prices = (" + ", ".join(format_fraction(x) for x in candidate.prices) + ")")
    print(f"H = {format_fraction(candidate.H)}")
    print(f"B = {format_fraction(candidate.B)}")
    print(f"W = {format_fraction(candidate.W)}")


if __name__ == "__main__":
    main()

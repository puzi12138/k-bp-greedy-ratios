"""Exact capacity-one-curvature coefficients for prescribed integer label capacities.

Examples
    python capacity_dp.py 2,2,5 1/2
    python capacity_dp.py 3,3,3,3 3/4 --method crossing
The rational bisection method is the default. Both methods return a realizing
chain. Price at every step after the last reported platform is zero.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from typing import Callable, Iterator


@dataclass(frozen=True)
class Line:
    intercept: F
    slope: F

    def scale(self, weight: F):
        return Line(self.intercept * weight, self.slope * weight)

    def __add__(self, other: Line):
        return Line(self.intercept + other.intercept, self.slope + other.slope)

    def at(self, level: F) -> F:
        return self.intercept + self.slope * level


@dataclass(frozen=True)
class Table:
    total: int
    counts: tuple[int, ...]  # M(0), ..., M(L), including all columns in the count law
    order: tuple[int, ...]


def unique_orders(values: tuple[int, ...]) -> Iterator[tuple[int, ...]]:
    counts = Counter(values)
    labels = sorted(counts)
    current = []

    def visit():
        if len(current) == len(values):
            yield tuple(current)
            return
        for value in labels:
            if counts[value]:
                counts[value] -= 1
                current.append(value)
                yield from visit()
                current.pop()
                counts[value] += 1
    yield from visit()


def tables(capacities: tuple[int, ...]) -> Iterator[Table]:
    if len(capacities) < 2 or any(type(c) is not int or c <= 0 for c in capacities):
        raise ValueError("give at least two positive integer capacities")
    total = sum(capacities)
    largest = max(capacities)
    majority = 2 * largest > total
    others = list(capacities)
    if majority:
        others.remove(largest)
    for part in unique_orders(tuple(others)):
        order = part + (largest,) if majority else part
        counts = [0]
        prior = 0
        for cap in order:
            if majority and cap == largest:
                yield Table(total, tuple(counts), order)
                break
            end = prior + cap
            for j in range(prior + 1, end + 1):
                completed = end if j == end else prior
                counts.append(min(total, j + completed))
                if counts[-1] == total:
                    used = j - prior
                    later = total - end
                    if later >= (used if used < cap else cap - 1):
                        yield Table(total, tuple(counts), order)
                    break
            if counts[-1] == total:
                break
            prior = end


def _plan(table: Table, beta: F, higher: Callable[[Line, Line], bool]):
    """Optimize affine margins with comparisons at one (possibly unknown) level."""
    M, P = table.counts, table.total
    r = 1 - beta
    L = len(M) - 1
    live = [P - value for value in M]
    suffix = [None] * (L + 1)
    choices = [None] * (L + 1)

    def segment(start, end):
        length = end - start
        return Line(M[end] - M[start] + r * length, -length)

    # By the time w is processed, suffix[w] already includes every permitted
    # continuation. The arrays of terminal choices are discarded after this w.
    for w in range(L - 1, 0, -1):
        ends = [None] * (L + 1)
        tail = None
        for z in range(L, w, -1):
            width = z - w
            spare = max(0, live[z] - width)
            deficit = max(0, width - live[z])
            last = segment(w, z) + Line(-r * deficit, 0)
            candidate = last.scale(F(1, live[w] - spare))
            if tail is None or higher(candidate, tail[0]):
                tail = (candidate, z)
            ends[z] = tail
        first = w + 1
        for v in range(w):
            width = w - v
            if width >= live[w]:
                continue
            while first <= L and max(0, live[first] - (first - w)) >= width:
                first += 1
            initial = segment(v, w)
            head = live[w] - width  # positive, so it preserves comparisons
            if first <= L:
                terminal, z = ends[first]
                candidate = initial + terminal.scale(head)
                if suffix[v] is None or higher(candidate, suffix[v]):
                    suffix[v], choices[v] = candidate, (w, z)
            if suffix[w] is not None:
                candidate = initial + suffix[w].scale(F(head, live[w]))
                if suffix[v] is None or higher(candidate, suffix[v]):
                    suffix[v], choices[v] = candidate, (w, None)

    best = None
    stop = None
    for end in range(1, L + 1):
        candidate = segment(0, end) + Line(-beta - r * max(0, end - live[end]), 0)
        if best is None or higher(candidate, best):
            best, stop = candidate, end
    if suffix[0] is None:
        return best, (stop,)
    multi = suffix[0] + Line(-beta, 0)
    if not higher(multi, best):
        return best, (stop,)
    path = []
    v = 0
    while True:
        w, z = choices[v]
        path.append(w)
        if z is not None:
            path.append(z)
            return multi, tuple(path)
        v = w


def at_level(table: Table, beta: F, level: F):
    return _plan(table, beta, lambda a, b: a.at(level) > b.at(level))


def exact_table(table: Table, beta: F, method: str = "bisection"):
    if method == "bisection":
        bound = beta.denominator * table.total ** (len(table.counts) - 1)
        lo, hi = F(0), F(3)
        while (hi - lo) * bound * bound >= 1:
            mid = (lo + hi) / 2
            line, path = at_level(table, beta, mid)
            residual = line.at(mid)
            if residual == 0:
                return mid, path
            if residual > 0:
                lo = mid
            else:
                hi = mid
        optimum = ((lo + hi) / 2).limit_denominator(bound)
        line, path = at_level(table, beta, optimum)
        assert line.at(optimum) == 0
        return optimum, path
    if method != "crossing":
        raise ValueError("unknown evaluation method")
    known = None

    def higher(a: Line, b: Line) -> bool:
        nonlocal known
        if known is not None:
            return a.at(known) > b.at(known)
        diff = a.slope - b.slope
        if not diff:
            return a.intercept > b.intercept
        cross = F(b.intercept - a.intercept, diff)
        fixed, _ = at_level(table, beta, cross)
        sign = fixed.at(cross)
        if sign == 0:
            known = cross
            return False
        return (sign > 0) == (diff > 0)

    line, path = _plan(table, beta, higher)
    return F(-line.intercept, line.slope), path


def profile(table: Table, path: tuple[int, ...], beta: F):
    """Recover prices and verify the reported objective on the returned chain."""
    starts = (0,) + path[:-1]
    widths = [end - start for start, end in zip(starts, path)]
    remaining = [table.total - table.counts[i] for i in path]
    prices = [F(1)]
    for i in range(len(path) - 1):
        denominator = remaining[i]
        if i == len(path) - 2:
            denominator -= max(0, remaining[-1] - widths[-1])
        factor = F(remaining[i] - widths[i], denominator)
        assert 0 < factor < 1
        prices.append(prices[-1] * factor)
    H = sum(w * a for w, a in zip(widths, prices))
    B = sum((table.counts[end] - table.counts[start]) * price
            for start, end, price in zip(starts, path, prices))
    W = H - prices[-1] * max(0, widths[-1] - remaining[-1])
    return tuple(prices), (B - beta + (1 - beta) * W) / H


def solve(capacities: tuple[int, ...], beta: F, method: str = "bisection"):
    beta = F(beta)
    if not 0 <= beta < 1:
        raise ValueError("the inverse coefficient requires 0 <= beta < 1")
    winner = None
    for table in tables(capacities):
        value, path = exact_table(table, beta, method)
        if winner is None or value > winner[0]:
            prices, restored = profile(table, path, beta)
            assert restored == value
            winner = value, table, path, prices
    return winner


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("capacities", help="comma-separated positive integers")
    ap.add_argument("beta", type=F)
    ap.add_argument("--method", choices=["bisection", "crossing"], default="bisection")
    args = ap.parse_args()
    try:
        C = tuple(int(x) for x in args.capacities.split(","))
        if len(C) < 2 or min(C) < 1:
            raise ValueError("give at least two positive integer capacities")
        if args.beta == 1:
            print("Gamma = 0")
            return
        R, table, path, prices = solve(C, args.beta, args.method)
    except ValueError as error:
        ap.error(str(error))
    print("r/Gamma =",R)
    print("Gamma =", (1-args.beta)/R)
    print("capacity order =",table.order)
    print("platform ends =",path)
    print("platform prices =", ", ".join(map(str, prices)))


if __name__ == "__main__":
    main()

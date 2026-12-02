"""Exact ordered-cut formula for equal finite capacities, 0 <= beta < alpha < 1.

Run: python triple_ordered_profiles.py 2 9/10
Outputs the complete beta envelope at the specified rational alpha.
Uses only the Python standard library. The finite enumeration is exponential in n.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement


def solve(rows):
    """Small exact square system; entries include the right-hand side."""
    a = [list(map(F, row)) for row in rows]
    size = len(a)
    for col in range(size):
        pivot = next((i for i in range(col, size) if a[i][col]), None)
        if pivot is None:
            return None
        a[col], a[pivot] = a[pivot], a[col]
        scale = a[col][col]
        a[col] = [entry / scale for entry in a[col]]
        for i in range(size):
            if i != col and a[i][col]:
                mult = a[i][col]
                a[i] = [v - mult*w for v, w in zip(a[i], a[col])]
    return tuple(row[-1] for row in a)


def cumulative_columns(j, n, labels):
    return j + n * min(j // n, labels // 2)


def cuts(n, alpha, labels=3):
    d = ((labels+1)//2)*n
    def cost(e, k, j):
        if j < e:
            return alpha*j
        delta = cumulative_columns(k, n, labels) - cumulative_columns(j, n, labels)
        return alpha*(e-1) + max(delta, 0) + alpha/(1-alpha)*max(-delta, 0)
    return {(e, k): tuple(cost(e, k, j) for j in range(1, d+1))
            for e in range(1, d+1) for k in range(e, d+1)}


def chains(support):
    levels = len(support)
    starts = (1,) + tuple(j+1 for j in support[:-1])
    ends = support
    for es in combinations_with_replacement(starts, levels):
        if any(es.count(e) > 2 for e in set(es)) or any(e > starts[i] for i, e in enumerate(es)):
            continue
        for ks in combinations_with_replacement(ends, levels):
            pairs = tuple(zip(es, ks))
            if any(k < e for e, k in pairs):
                continue
            if any(e == f and (k == l or ends.index(l) != ends.index(k)+1)
                   for (e, k), (f, l) in zip(pairs, pairs[1:])):
                continue
            yield pairs


def candidates(n, alpha, labels=3):
    d = ((labels+1)//2)*n
    table = cuts(n, alpha, labels)
    lines = {}
    for size in range(1, d+1):
        for support in combinations(range(1, d+1), size):
            projected = {pair: tuple(row[j-1] for j in support) for pair, row in table.items()}
            for chain in chains(support):
                first = projected[chain[0]]
                equations = [[1]*size + [1]]
                for pair in chain[1:]:
                    equations.append([v-w for v, w in zip(projected[pair], first)] + [0])
                u = solve(equations)
                if u is None or min(u) <= 0:
                    continue
                def dot(row):
                    return sum(a*b for a, b in zip(row, u))
                shared = dot(first)
                if any(dot(row) < shared for row in projected.values()):
                    continue
                h = dot(support)
                deadline_value = dot(tuple(cumulative_columns(j, n, labels) for j in support))
                intercept = (deadline_value + shared)/h
                penalty = (1 + shared/alpha)/h
                profile = tuple(sum(v for j, v in zip(support, u) if j >= i)
                                for i in range(1, d+1))
                lines.setdefault((intercept, penalty), (profile, chain))
    return lines


def envelope(lines, alpha):
    """An affine line is maximal exactly on the intersection of pairwise half-lines."""
    phases = []
    for (a, b), witness in lines.items():
        lo, hi = F(0), alpha
        for c, d in lines:
            if b > d:
                hi = min(hi, (a-c)/(b-d))
            elif b < d:
                lo = max(lo, (a-c)/(b-d))
            elif a < c:
                hi = F(-1)
            if hi < lo:
                break
        if lo < hi:
            phases.append((lo, hi, a, b, witness))
    phases.sort()
    assert phases and phases[0][0] == 0 and phases[-1][1] == alpha
    for left, right in zip(phases, phases[1:]):
        assert left[1] == right[0] and left[2]-left[1]*left[3] == right[2]-right[0]*right[3]
    return phases


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("alpha", type=F)
    parser.add_argument("--labels", type=int, default=3)
    args = parser.parse_args()
    if args.n < 1 or args.labels < 2 or not 0 < args.alpha < 1:
        parser.error("n >= 1, labels >= 2 and 0 < alpha < 1 required")
    lines = candidates(args.n, args.alpha, args.labels)
    print(f"{len(lines)} distinct objective lines")
    for lo, hi, a, b, (prices, chain) in envelope(lines, args.alpha):
        print(f"[{lo}, {hi}]  R = {a} - ({b}) beta  prices={','.join(map(str, prices))}  cuts={chain}")

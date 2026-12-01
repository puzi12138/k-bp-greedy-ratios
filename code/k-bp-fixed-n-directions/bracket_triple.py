"""Certify bounds for the equal-capacity asymptotic greedy ratio.

SciPy proposes a dual certificate from end-of-bin comparisons and a primal
profile from start-of-bin comparisons. Integer arithmetic and fractions give
certified ratio bounds. The --verify mode uses only the standard library.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction
import json


@dataclass(frozen=True)
class Group:
    deadline: int
    mass: int
    coverage: int
    complement: int
    cumulative: tuple[int, ...]


def build_relaxation(labels, bins, alpha, beta, compare_at_start):
    """Return integer-scaled inequality rows, variables and rational bounds."""
    row_count = ((labels + 1) // 2) * bins
    deadlines = [(slot, 1) for slot in range(row_count)]
    deadlines.extend((stage * bins - 1, bins) for stage in range(1, labels // 2 + 1))
    prices = list(range(row_count))
    x = list(range(row_count, row_count + len(deadlines)))
    y = list(range(row_count + len(deadlines), row_count + 2 * len(deadlines)))
    bounds = [Fraction(1)] * row_count + [mass + alpha for _, mass in deadlines] * 2
    shared = [[] for _ in range(row_count)]
    inequalities = []
    groups = []
    for j, (deadline, mass) in enumerate(deadlines):
        previous = None
        cumulative = []
        for slot in range(deadline + 1):
            comparison = {x[j]: 1, y[j]: 1, prices[slot]: -mass}
            if compare_at_start and previous is not None:
                comparison[previous] = -1
            if slot < deadline or not compare_at_start:
                current = len(bounds)
                bounds.append(alpha)
                cumulative.append(current)
                if not compare_at_start:
                    comparison[current] = -1
                if previous is not None:
                    inequalities.append({previous: 1, current: -1})
                shared[slot].append((current, previous))
                previous = current
            inequalities.append(comparison)
        if previous is not None:
            inequalities.append({previous: alpha.denominator, x[j]: -alpha.numerator})
        groups.append(Group(deadline, mass, x[j], y[j], tuple(cumulative)))
    for slot, parts in enumerate(shared):
        supply = {prices[slot]: -alpha.numerator}
        for current, previous in parts:
            supply[current] = alpha.denominator
            if previous is not None:
                supply[previous] = -alpha.denominator
        inequalities.append(supply)
        if slot:
            inequalities.append({prices[slot]: 1, prices[slot - 1]: -1})

    r = 1 - beta
    objective = [0] * len(bounds)
    for col in x:
        objective[col] = r.numerator
    for col in y:
        objective[col] = r.denominator
    return inequalities, prices, objective, r.denominator, bounds, groups


def extract_profile(primal, groups, alpha, precision):
    """Round resource weights and restore each column's curvature bound."""
    def nonnegative_rational(value):
        return Fraction(max(0, round(value * precision)), precision)

    profile = []
    for group in groups:
        weights = []
        previous = 0
        for index in group.cumulative[:group.deadline]:
            current = primal[index]
            weights.append(nonnegative_rational(current - previous))
            previous = current
        coverage = max(nonnegative_rational(primal[group.coverage]), sum(weights) / alpha)
        complement = nonnegative_rational(primal[group.complement])
        profile.append((coverage, complement, weights))
    return profile


def profile_bound(profile, groups, row_count, alpha, beta):
    """Verify resources and repair row prices with the smallest sufficient values."""
    bids = [Fraction(0)] * row_count
    outgoing = [Fraction(0)] * row_count
    effective_value = Fraction(0)
    if len(profile) != len(groups):
        raise ValueError("the profile has the wrong number of comparison groups")
    for group, (coverage, complement, weights) in zip(groups, profile):
        if len(weights) != group.deadline:
            raise ValueError("shared resources must come from strictly earlier bins")
        if min(coverage, complement, *weights) < 0 or sum(weights) > alpha * coverage:
            raise ValueError("the profile violates a comparison column's coverage budget")
        effective_value += (1 - beta) * coverage + complement
        residual_bid = coverage + complement
        for slot, weight in enumerate(weights):
            bids[slot] = max(bids[slot], residual_bid / group.mass)
            outgoing[slot] += weight
            residual_bid -= weight
        bids[group.deadline] = max(bids[group.deadline], residual_bid / group.mass)

    prices = [max(bid, spent / alpha) for bid, spent in zip(bids, outgoing)]
    for slot in range(row_count - 2, -1, -1):
        prices[slot] = max(prices[slot], prices[slot + 1])
    if effective_value <= 0:
        raise ValueError("the profile needs a positive comparison value")
    return (1 - beta) * sum(prices) / effective_value


def dual_bound(rows, prices, objective, denominator, bounds, precision, multipliers, equality):
    """Bound the maximum via nonnegative multipliers and positive residuals."""
    if type(precision) is not int or precision <= 0 or type(equality) is not int:
        raise ValueError("the dual scale must be a positive integer and equality multiplier an integer")
    if len(multipliers) != len(rows) or any(type(value) is not int or value < 0 for value in multipliers):
        raise ValueError("each inequality needs a nonnegative integer multiplier")
    residual = [value * precision for value in objective]
    for j in prices:
        residual[j] -= denominator * equality
    for row, multiplier in zip(rows, multipliers):
        if multiplier:
            scale = denominator * multiplier
            for j, value in row.items():
                residual[j] -= value * scale
    return Fraction(equality, precision) + sum(
        Fraction(value, denominator * precision) * bound
        for value, bound in zip(residual, bounds)
        if value > 0
    )


def solve(labels, bins, alpha, beta, precision=10**14, method="highs", compare_at_start=False):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    rows, prices, objective, denominator, bounds, groups = build_relaxation(
        labels, bins, alpha, beta, compare_at_start
    )
    row_indices, col_indices, coefficients = [], [], []
    for i, row in enumerate(rows):
        for j, value in row.items():
            row_indices.append(i)
            col_indices.append(j)
            coefficients.append(value)
    matrix = coo_matrix(
        (coefficients, (row_indices, col_indices)), shape=(len(rows), len(bounds))
    ).tocsr()
    equalities = coo_matrix(
        (np.ones(len(prices)), (np.zeros(len(prices), dtype=int), prices)),
        shape=(1, len(bounds)),
    ).tocsr()
    result = linprog(
        -np.array(objective, dtype=float) / denominator,
        A_ub=matrix,
        b_ub=np.zeros(len(rows)),
        A_eq=equalities,
        b_eq=[1],
        method=method,
    )
    if not result.success:
        raise RuntimeError(result.message)

    # The only normalization equality is sum of prices = 1. All inequality
    # right hand sides are zero. Bound positive residuals using explicit caps.
    multipliers = [max(0, round(-x * precision)) for x in result.ineqlin.marginals]
    equality = round(-result.eqlin.marginals[0] * precision)
    certified = dual_bound(
        rows, prices, objective, denominator, bounds, precision, multipliers, equality
    )
    profile = extract_profile(result.x, groups, alpha, precision)
    upper = profile_bound(profile, groups, len(prices), alpha, beta)
    return -result.fun, certified, upper, multipliers, equality, profile


def make_certificate(labels, bins, alpha, beta, method):
    precision = 10**14
    _, _, _, multipliers, equality, _ = solve(labels, bins, alpha, beta, precision, method=method)
    _, _, _, _, _, profile = solve(labels, bins, alpha, beta, precision, method=method, compare_at_start=True)
    return {
        "labels": labels,
        "bins": bins,
        "alpha": str(alpha),
        "beta": str(beta),
        "end_dual": {
            "precision": precision,
            "equality": equality,
            "multipliers": [[index, value] for index, value in enumerate(multipliers) if value],
        },
        "start_profile": [
            [str(x), str(y), [[slot, str(weight)] for slot, weight in enumerate(weights) if weight]]
            for x, y, weights in profile
        ],
    }


def sparse_entries(entries, length, parse):
    values = [parse(0)] * length
    assigned = set()
    for index, value in entries:
        if type(index) is not int or not 0 <= index < length or index in assigned:
            raise ValueError("invalid or duplicate sparse index")
        assigned.add(index)
        values[index] = parse(value)
    return values


def verify_certificate(certificate):
    bins = certificate["bins"]
    labels = certificate.get("labels", 3)
    alpha, beta = Fraction(certificate["alpha"]), Fraction(certificate["beta"])
    if type(labels) is not int or labels < 2 or type(bins) is not int or bins < 1 or not 0 <= beta < alpha < 1:
        raise ValueError("require at least two labels, a positive bin count and 0 <= beta < alpha < 1")
    rows, prices, objective, denominator, bounds, groups = build_relaxation(labels, bins, alpha, beta, False)
    end = certificate["end_dual"]
    multipliers = sparse_entries(end["multipliers"], len(rows), lambda value: value)
    coefficient = dual_bound(rows, prices, objective, denominator, bounds, end["precision"], multipliers, end["equality"])
    saved_profile = certificate["start_profile"]
    if len(saved_profile) != len(groups):
        raise ValueError("the profile has the wrong number of comparison groups")
    profile = [
        (Fraction(x), Fraction(y), sparse_entries(weights, group.deadline, Fraction))
        for group, (x, y, weights) in zip(groups, saved_profile)
    ]
    lower = (1 - beta) / coefficient
    upper = profile_bound(profile, groups, len(prices), alpha, beta)
    if not 0 < lower <= upper:
        raise ArithmeticError("the certificate does not enclose a positive ratio")
    return lower, upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bins", type=int, nargs="*", help="number of bins per label")
    parser.add_argument("--labels", type=int, default=3, help="number of equally capacitated labels")
    parser.add_argument("--alpha", type=Fraction, default=Fraction(9, 10))
    parser.add_argument("--beta", type=Fraction, default=Fraction(1, 5))
    parser.add_argument("--method", choices=("highs", "highs-ipm", "highs-ds"), default="highs")
    parser.add_argument("--begin", action="store_true", help="use beginning-of-bin comparison")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write-certificate", help="save the end-of-bin dual and a start-of-bin profile")
    modes.add_argument("--verify", help="check a saved certificate without NumPy or SciPy")
    args = parser.parse_args()
    if args.verify:
        with open(args.verify, encoding="utf-8") as certificate_file:
            lower, upper = verify_certificate(json.load(certificate_file))
        print(f"Certified ratio lower bound: {lower} (approximately {float(lower):.12g})")
        print(f"Constructed ratio upper bound: {upper} (approximately {float(upper):.12g})")
        return
    if args.labels < 2 or not 0 <= args.beta < args.alpha < 1 or not args.bins or min(args.bins) < 1:
        parser.error("require at least two labels, positive bin counts and 0 <= beta < alpha < 1")
    if args.write_certificate:
        if len(args.bins) != 1 or args.begin:
            parser.error("--write-certificate requires one bin count and runs both comparison modes")
        certificate = make_certificate(args.labels, args.bins[0], args.alpha, args.beta, args.method)
        lower, upper = verify_certificate(certificate)
        with open(args.write_certificate, "x", encoding="utf-8") as certificate_file:
            json.dump(certificate, certificate_file, separators=(",", ":"))
            certificate_file.write("\n")
        print(f"Certified ratio interval: [{lower}, {upper}]")
        return
    for bins in args.bins:
        approximate, certified, upper, _, _, _ = solve(
            args.labels, bins, args.alpha, args.beta, method=args.method, compare_at_start=args.begin
        )
        r = 1 - args.beta
        print(f"labels: {args.labels}, bins per label: {bins}, approximate LP objective: {approximate:.12g}")
        print(f"certified coefficient upper bound: {certified}")
        if not args.begin:
            lower = r / certified
            print(f"certified ratio lower bound: {lower} (approximately {float(lower):.12g})")
        print(f"constructed ratio upper bound: {upper} (approximately {float(upper):.12g})", flush=True)


if __name__ == "__main__":
    main()

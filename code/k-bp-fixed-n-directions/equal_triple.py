"""Solve the equal-capacity three-label finite deadline LP.

Run with Python 3.10+, NumPy and SciPy. HiGHS locates a candidate primal
and dual solution. Fractions are used afterward to certify feasible
objectives. All row and column numbers printed by --details are one-based.
"""

import argparse
from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction



ZERO = Fraction(0)
ONE = Fraction(1)


@dataclass
class Program:
    n: int
    alpha: Fraction
    beta: Fraction
    deadlines: tuple
    names: list
    inequalities: list
    objective: list
    bounds: list

    @property
    def steps(self):
        return 2 * self.n


def build_program(n, alpha, beta):
    steps, columns = 2 * n, 3 * n
    deadlines = tuple(range(1, n + 1)) + (n,) * n + tuple(range(n + 1, steps + 1))
    names = [f"b[{row}]" for row in range(1, steps + 1)]
    names += [f"x[{col}]" for col in range(1, columns + 1)]
    names += [f"y[{col}]" for col in range(1, columns + 1)]
    names.append("u")
    max_y = len(names) - 1
    shared = {}
    for col, deadline in enumerate(deadlines):
        for row in range(deadline - 1):
            shared[row, col] = len(names)
            names.append(f"w[{row + 1},{col + 1}]")
    row_resources = [[] for _ in range(steps)]
    for (row, _), index in shared.items():
        row_resources[row].append(index)

    def x(col):
        return steps + col

    def y(col):
        return steps + columns + col

    constraints = []

    def add(name, terms):
        constraints.append((name, tuple((index, Fraction(value)) for index, value in terms if value)))

    for row in range(steps - 1):
        add(f"decreasing[{row + 1}]", [(row, -1), (row + 1, 1)])
    for row in range(steps):
        add(
            f"row_budget[{row + 1}]",
            [(row, -alpha)] + [(index, 1) for index in row_resources[row]],
        )
    for col, deadline in enumerate(deadlines):
        column_resources = [shared[row, col] for row in range(deadline - 1)]
        add(f"column_budget[{col + 1}]", [(x(col), -alpha)] + [(index, 1) for index in column_resources])
        for t in range(deadline):
            add(
                f"price[{col + 1},{t + 1}]",
                [(x(col), 1), (y(col), 1), (t, -1)]
                + [(index, -1) for index in column_resources[:t]],
            )
        add(f"max_weight[{col + 1}]", [(y(col), 1), (max_y, -1)])

    objective = [ZERO] * len(names)
    for col in range(columns):
        objective[x(col)] = 1 - beta
        objective[y(col)] = ONE
    objective[max_y] = -beta
    # Each b, x and y is at most 1. The first comparison step bounds x+y
    # by b[1], and the normalization bounds b[1]. Each w is at most 1 by
    # its row budget. We may cap u at max(y), so u <= 1 is without loss.
    bounds = [(0, 1) if alpha or not name.startswith("w[") else (0, 0) for name in names]
    return Program(n, alpha, beta, deadlines, names, constraints, objective, bounds)


def numerical_solution(program):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    data, rows, cols = [], [], []
    for row, (_, terms) in enumerate(program.inequalities):
        for col, value in terms:
            rows.append(row)
            cols.append(col)
            data.append(float(value))
    matrix = coo_matrix(
        (data, (rows, cols)), shape=(len(program.inequalities), len(program.names))
    ).tocsr()
    equality = coo_matrix(
        (np.ones(program.steps), (np.zeros(program.steps, dtype=int), np.arange(program.steps))),
        shape=(1, len(program.names)),
    ).tocsr()
    result = linprog(
        -np.array(program.objective, dtype=float),
        A_ub=matrix,
        b_ub=np.zeros(matrix.shape[0]),
        A_eq=equality,
        b_eq=[1],
        bounds=program.bounds,
        method="highs",
    )
    if not result.success:
        raise ArithmeticError(f"HiGHS: {result.message}")
    return result


def rational(value):
    return Fraction(str(value)).limit_denominator(10**9)


def interior_primal(program):
    """Provide slack in each inequality whose variables are not fixed."""
    steps = program.steps
    values = [Fraction(2 * steps - row) for row in range(steps)]
    total = sum(values)
    values = [value / total for value in values]
    last_price = values[-1]
    values += [last_price / 8] * (6 * program.n)
    values.append(last_price / 4)
    shared = program.alpha * last_price / (64 * steps)
    values += [shared] * (len(program.names) - len(values))
    return values


def exact_primal_value(program, values):
    assert sum(values[:program.steps]) == 1
    assert all(low <= value <= high for value, (low, high) in zip(values, program.bounds))
    assert all(sum((a * values[j] for j, a in row), ZERO) <= 0 for _, row in program.inequalities)
    return sum((c * value for c, value in zip(program.objective, values)), ZERO)


def checked_primal(program, solution):
    values = [max(ZERO, min(Fraction(high), rational(value))) for value, (_, high) in zip(solution.x, program.bounds)]
    total = sum(values[:program.steps])
    if total <= 0:
        values = interior_primal(program)
        return exact_primal_value(program, values), values
    values[:program.steps] = [value / total for value in values[:program.steps]]
    interior = None
    mix = ZERO
    for _, terms in program.inequalities:
        violation = sum(a * values[j] for j, a in terms)
        if violation > 0:
            if interior is None:
                interior = interior_primal(program)
            interior_margin = -sum(a * interior[j] for j, a in terms)
            assert interior_margin > 0
            mix = max(mix, violation / (violation + interior_margin))
    if mix:
        values = [(1 - mix) * value + mix * fallback for value, fallback in zip(values, interior)]
    return exact_primal_value(program, values), values


def exact_dual_bound(program, multipliers, equality_multiplier):
    """Certify an upper bound by charging its residual against variable caps."""
    assert len(multipliers) == len(program.inequalities) and all(value >= 0 for value in multipliers)
    residual = program.objective.copy()
    for (_, terms), multiplier in zip(program.inequalities, multipliers):
        for col, value in terms:
            residual[col] -= multiplier * value
    for row in range(program.steps):
        residual[row] -= equality_multiplier
    # Each variable is in [0,1], so the positive residual bounds the residual
    # objective. No floating-point feasibility claim is needed for this bound.
    correction = sum(max(ZERO, value) * high for value, (_, high) in zip(residual, program.bounds))
    return equality_multiplier + correction, multipliers, equality_multiplier, residual


def checked_dual(program, solution):
    multipliers = [max(ZERO, rational(-value)) for value in solution.ineqlin.marginals]
    equality_multiplier = rational(-solution.eqlin.marginals[0])
    return exact_dual_bound(program, multipliers, equality_multiplier)


def outward_interval(lower, upper):
    with localcontext() as context:
        context.prec = 14
        context.rounding = ROUND_FLOOR
        low = Decimal(lower.numerator) / Decimal(lower.denominator)
        context.rounding = ROUND_CEILING
        high = Decimal(upper.numerator) / Decimal(upper.denominator)
    return f"[{low}, {high}]"


def unit_certificate():
    """Check the default n=1 certificate without calling the floating-point solver."""
    program = build_program(1, Fraction(9, 10), Fraction(1, 5))
    nonzero_primal = {
        "b[1]": Fraction(10, 11), "b[2]": Fraction(1, 11),
        "x[3]": Fraction(10, 11), "y[1]": Fraction(10, 11),
        "y[2]": Fraction(10, 11), "u": Fraction(10, 11), "w[1,3]": Fraction(9, 11),
    }
    nonzero_dual = {
        "row_budget[1]": Fraction(62, 99), "price[1,1]": ONE,
        "price[2,1]": Fraction(4, 5), "max_weight[2]": Fraction(1, 5),
        "column_budget[3]": Fraction(172, 99), "price[3,2]": Fraction(26, 11),
    }
    values = [nonzero_primal.get(name, ZERO) for name in program.names]
    multipliers = [nonzero_dual.get(name, ZERO) for name, _ in program.inequalities]
    lower = exact_primal_value(program, values)
    upper = exact_dual_bound(program, multipliers, Fraction(26, 11))[0]
    assert lower == upper == Fraction(26, 11)
    print("Exact n=1 certificate at (alpha,beta)=(0.9,0.2): R=26/11, ratio=22/65.")


def direction_witness():
    """Check a rational profile whose clones give an asymptotic upper bound."""
    n, alpha, beta = 20, Fraction(9, 10), Fraction(1, 5)
    program = build_program(n, alpha, beta)
    b = [
        1000001, 979070, 958090, 937218, 916645, 896021, 875638, 855431,
    ] + [835171] * 12 + [
        116675, 111148, 105591, 100001, 94376, 88713, 83518, 83518, 83518,
        83518, 83518, 58012, 58012, 21183, 18006, 14765, 11668, 11668, 11668, 11668,
    ]
    initial = [999999] * 40 + [
        999999, 999999, 999999, 999999, 943749, 887124, 835170, 835170, 835170,
        835170, 835170, 580115, 580115, 211826, 180052, 147642, 116674, 116674, 116674, 116674,
    ]
    losses = [max(0, price - b[deadline - 1]) for price, deadline in zip(initial, program.deadlines)]
    x = [loss / alpha for loss in losses]
    y = [price - coverage for price, coverage in zip(initial, x)]
    assert min(y) >= 0
    supply = [alpha * price for price in b]
    weights = {}
    next_row = 0
    cumulative_demand = 0
    cumulative_supply = ZERO
    for t in range(2 * n):
        for col, (price, deadline) in enumerate(zip(initial, program.deadlines)):
            if 0 < t < deadline:
                demand = max(0, price - b[t]) - max(0, price - b[t - 1])
                cumulative_demand += demand
                while demand:
                    while supply[next_row] == 0:
                        next_row += 1
                    assert next_row < t
                    allocation = min(supply[next_row], demand)
                    key = f"w[{next_row + 1},{col + 1}]"
                    weights[key] = weights.get(key, ZERO) + allocation
                    demand -= allocation
                    supply[next_row] -= allocation
        assert cumulative_demand <= cumulative_supply
        cumulative_supply += alpha * b[t]
    total_gain = sum(b)
    values = [Fraction(value) / total_gain for value in b + x + y + [max(y)]]
    values += [weights.get(name, ZERO) / total_gain for name in program.names[len(values):]]
    finite_value = exact_primal_value(program, values)
    cloned_value = finite_value + beta * max(y) / total_gain
    upper = (1 - beta) / cloned_value
    assert upper == Fraction(134574552, 436000531)
    print("Exact rational equal-capacity direction witness from n=20.")
    print(f"  Upper bound after cloning: {upper} = {float(upper):.12f}.")


def solve(n, alpha, beta, details=False):
    program = build_program(n, alpha, beta)
    solution = numerical_solution(program)
    value = -solution.fun
    primal_value, values = checked_primal(program, solution)
    dual_upper, dual, equality, slack = checked_dual(program, solution)
    assert ZERO < primal_value <= dual_upper
    r = 1 - beta
    print(f"n={n}, variables={len(program.names)}, inequalities={len(program.inequalities)}")
    print(f"  HiGHS coefficient {value:.12f}")
    print(f"  HiGHS reciprocal ratio {(1-float(beta))/value:.12f}")
    print(f"  Certified coefficient interval {outward_interval(primal_value, dual_upper)}")
    print(f"  Certified reciprocal ratio interval {outward_interval(r / dual_upper, r / primal_value)}")
    if primal_value == dual_upper:
        print(f"  Exact LP coefficient {primal_value}; exact LP ratio {r / primal_value}")
    if details:
        print("  Nonzero rational primal:")
        for name, value in zip(program.names, values):
            if value:
                print(f"    {name} = {value}")
        print("  Nonzero rational inequality multipliers:")
        for (name, _), value in zip(program.inequalities, dual):
            if value:
                print(f"    {name} = {value}")
        print(f"  Equality multiplier {equality}")
        print("  Positive residuals:", [(name, value) for name, value in zip(program.names, slack) if value > 0])
        print(f"  Exact coefficient endpoints: {primal_value}, {dual_upper}")
    return program, primal_value, dual_upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", nargs="*", type=int, default=[1, 2, 4, 8])
    parser.add_argument("--alpha", type=Fraction, default=Fraction("0.9"))
    parser.add_argument("--beta", type=Fraction, default=Fraction("0.2"))
    parser.add_argument("--details", action="store_true")
    certificates = parser.add_mutually_exclusive_group()
    certificates.add_argument("--unit-certificate", action="store_true", help="run the standard-library exact n=1 check")
    certificates.add_argument("--direction-witness", action="store_true", help="check the standard-library asymptotic witness")
    args = parser.parse_args()
    if any(n <= 0 for n in args.n) or not 0 <= args.beta < 1 or not 0 <= args.alpha <= 1:
        parser.error("require positive integer n and 0 <= alpha <= 1, 0 <= beta < 1")
    if args.unit_certificate:
        unit_certificate()
        return
    if args.direction_witness:
        direction_witness()
        return
    for n in args.n:
        solve(n, args.alpha, args.beta, args.details)


if __name__ == "__main__":
    main()

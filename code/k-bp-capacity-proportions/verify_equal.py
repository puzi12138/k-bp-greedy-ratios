"""Evaluate the equal-capacity K-BP limit and its finite zero-tail witnesses."""

import argparse
from decimal import Decimal, DecimalException, ROUND_HALF_UP, getcontext, localcontext


ZERO = Decimal(0)
ONE = Decimal(1)
TWO = Decimal(2)
EXAMPLES = (
    ("0.9", "0.2", "0.332987544759"),
    ("1", "0", "0.375000000000"),
    ("0.6", "0.2", "0.363411611407"),
)


def prefix_terms(alpha, theta):
    """Return I(theta) and Q(theta) from the two-label prefix formula."""
    base = 1 - theta / 2
    weight = base**alpha
    integral = 2 * (1 - base * weight) / (1 + alpha)
    return integral, (1 - theta) * weight


def prefix_optimum(alpha, beta):
    """Return a maximizing theta and M = (2 - beta I)/(I + Q)."""
    if alpha <= beta:
        return ZERO, TWO

    def derivative_residual(theta):
        integral, frozen = prefix_terms(alpha, theta)
        penalty = alpha * (1 - theta) * (2 - beta * integral) / (2 - theta)
        return beta * (integral + frozen) - penalty

    if beta == 0:
        theta = ONE
    else:
        left, right = ZERO, ONE
        for _ in range(4 * getcontext().prec):
            middle = (left + right) / 2
            if middle in (left, right):
                break
            residual = derivative_residual(middle)
            if residual == 0:
                left = right = middle
                break
            if residual < 0:
                left = middle
            else:
                right = middle
        theta = (left + right) / 2

    integral, frozen = prefix_terms(alpha, theta)
    return theta, (2 - beta * integral) / (integral + frozen)


def finite_witness(alpha, beta, theta, capacity):
    """Return the cutoff and greedy/comparison ratio of the displayed witness."""
    if alpha == 0:
        return 0, (1 - beta) * (capacity + 1) / (2 * capacity - beta)
    nearest = int((capacity * theta).to_integral_value(rounding=ROUND_HALF_UP))
    cutoff = min(capacity - 1, max(1, nearest))
    level = ONE
    active_sum = ZERO
    for step in range(1, cutoff + 1):
        active_sum += level
        level *= 1 - alpha / (2 * capacity - step)
    greedy_value = active_sum + (capacity - cutoff) * level + 1
    comparison_times_r = 2 * capacity - beta * (active_sum + 1)
    return cutoff, (1 - beta) * greedy_value / comparison_times_r


def run_example(alpha, beta, capacities, digits, expected=None):
    if not (alpha.is_finite() and beta.is_finite() and 0 <= alpha <= 1 and 0 <= beta <= 1):
        raise ValueError("curvatures must be finite decimals in [0, 1]")
    with localcontext() as context:
        input_digits = max(len(alpha.as_tuple().digits), len(beta.as_tuple().digits))
        context.prec = max(digits, 16) + input_digits + 24
        print(f"alpha={alpha}, beta={beta}")
        if beta == 1:
            print("theta = n/a\nM = n/a\nlimit = 0\nunit-capacity ratio = 0")
            return

        theta, coefficient = prefix_optimum(alpha, beta)
        limit = (1 - beta) / coefficient
        unit_ratio = (1 - beta) / (2 - beta)
        if expected is not None and abs(limit - expected) > Decimal("5e-13"):
            raise ArithmeticError(f"unexpected limit {limit}")

        print(f"theta = {theta:.{digits}g}")
        print(f"M = {coefficient:.{digits}g}")
        print(f"limit = {limit:.{digits}g}")
        print(f"unit-capacity ratio = {unit_ratio:.{digits}g}")
        if capacities:
            print("k      p      greedy/comparison       k * (greedy/comparison - limit)")
        tolerance = ONE.scaleb(5 - context.prec)
        for capacity in capacities:
            cutoff, ratio = finite_witness(alpha, beta, theta, capacity)
            scaled_gap = capacity * (ratio - limit)
            allowance = capacity * tolerance
            if not -allowance <= scaled_gap <= 7 + allowance:
                raise ArithmeticError(f"finite witness at k={capacity} fails the error bound")
            print(f"{capacity:<6} {cutoff:<6} {ratio:<24.16g} {scaled_gap:.12g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alpha", nargs="?", help="actual submodular curvature")
    parser.add_argument("beta", nargs="?", help="actual supermodular curvature")
    parser.add_argument("--digits", type=int, default=24, help="displayed precision for the limit")
    parser.add_argument("--capacities", type=int, nargs="*", default=[16, 64, 256, 1024])
    args = parser.parse_args()
    if (args.alpha is None) != (args.beta is None):
        parser.error("provide both curvatures or omit both for the sample runs")
    if args.digits < 1 or any(capacity < 2 for capacity in args.capacities):
        parser.error("require positive display precision and witness capacities of at least two")
    examples = EXAMPLES if args.alpha is None else [(args.alpha, args.beta, None)]
    try:
        for index, (alpha, beta, expected) in enumerate(examples):
            if index:
                print()
            expected = None if expected is None else Decimal(expected)
            run_example(Decimal(alpha), Decimal(beta), args.capacities, args.digits, expected)
    except (DecimalException, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()

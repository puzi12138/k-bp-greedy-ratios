"""Evaluate the sharp greedy ratio for K-BP with two separate label capacities."""

import argparse
from collections.abc import Callable
from decimal import Decimal, InvalidOperation, getcontext, localcontext


ZERO = Decimal(0)
ONE = Decimal(1)
OUTPUT_DIGITS = 40
GUARD_DIGITS = 24


def bisect_increasing(
    function: Callable[[Decimal], Decimal], left: Decimal, right: Decimal
) -> Decimal:
    """Find the unique zero between brackets with nonpositive and nonnegative values."""
    for _ in range(4 * getcontext().prec):
        middle = (left + right) / 2
        if middle == left or middle == right:
            return middle
        value = function(middle)
        if value == 0:
            return middle
        if value < 0:
            left = middle
        else:
            right = middle
    return (left + right) / 2


def prefix_terms(alpha: Decimal, theta: Decimal) -> tuple[Decimal, Decimal]:
    """Return the active-prefix integral I and the frozen-prefix term Q."""
    base = 1 - theta / 2
    weight = base**alpha
    integral = 2 * (1 - base * weight) / (1 + alpha)
    return integral, (1 - theta) * weight


def prefix_optimum(alpha: Decimal, beta: Decimal) -> tuple[Decimal, Decimal]:
    def derivative_sign(theta: Decimal) -> Decimal:
        integral, frozen = prefix_terms(alpha, theta)
        penalty = alpha * (1 - theta) * (2 - beta * integral) / (2 - theta)
        return beta * (integral + frozen) - penalty

    theta = ONE if beta == 0 else bisect_increasing(derivative_sign, ZERO, ONE)
    integral, frozen = prefix_terms(alpha, theta)
    return theta, (2 - beta * integral) / (integral + frozen)


def worst_ratio(
    alpha: Decimal, beta: Decimal
) -> tuple[Decimal | None, Decimal | None, Decimal, Decimal]:
    """Return theta, the optional tail parameter s, the denominator R, and r/R."""
    if not (alpha.is_finite() and beta.is_finite() and 0 <= alpha <= 1 and 0 <= beta <= 1):
        raise ValueError("require curvature parameters in [0, 1]")

    input_digits = max(len(alpha.as_tuple().digits), len(beta.as_tuple().digits))
    with localcontext() as context:
        context.prec = OUTPUT_DIGITS + GUARD_DIGITS + input_digits
        q, r = 1 - alpha, 1 - beta
        if alpha <= beta or alpha == 1:
            denominator = 2 + max(ZERO, alpha - beta)
            return None, None, denominator, r / denominator
        theta, denominator = prefix_optimum(alpha, beta)
        if r <= q * denominator:
            return theta, None, denominator, r / denominator

        def parameters(log_scale: Decimal) -> tuple[Decimal, Decimal, Decimal, Decimal]:
            # Parameterize s = q exp(log_scale), so R = r / psi(s) decreases.
            decay = (-log_scale).exp()
            psi = q + (1 - decay - q * log_scale) / alpha
            denominator = r / psi
            coefficient = denominator * decay

            # Solve the prefix derivative condition or choose theta = 0.
            gap = (beta + denominator) / coefficient - 1
            theta = ZERO if gap >= alpha / 2 else (alpha - 2 * gap) / (alpha - gap)
            integral, frozen = prefix_terms(alpha, theta)
            slack = 2 - (beta + denominator) * integral - coefficient * frozen
            return theta, q / decay, denominator, slack

        # Slack increases with log_scale and changes sign between 0 and alpha.
        log_scale = bisect_increasing(lambda value: parameters(value)[3], ZERO, alpha)
        theta, tail, denominator, _ = parameters(log_scale)
        return theta, tail, denominator, r / denominator


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alpha", help="submodular curvature")
    parser.add_argument("beta", help="supermodular curvature")
    args = parser.parse_args()
    try:
        theta, tail, denominator, ratio = worst_ratio(Decimal(args.alpha), Decimal(args.beta))
    except (InvalidOperation, ValueError):
        parser.error("require curvature parameters in [0, 1]")

    for label, value in (("theta", theta), ("s", tail), ("R", denominator), ("r/R", ratio)):
        output = "n/a" if value is None else format(value, f".{OUTPUT_DIGITS}g")
        print(f"{label} = {output}")


if __name__ == "__main__":
    main()

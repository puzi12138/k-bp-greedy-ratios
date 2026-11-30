"""Compare the ratio evaluator with derivative-free numerical optimizations."""

from decimal import Decimal
from math import exp, expm1, log, nextafter
from time import perf_counter

from fixed_label_ratio import exact_ratio


def maximum(function, lower=0.0, upper=1.0):
    """Scan the interval, then use golden-section search near the grid maximizer."""
    grid = [lower + (upper - lower) * i / 64 for i in range(65)]
    scores = [function(point) for point in grid]
    best = max(range(len(grid)), key=scores.__getitem__)
    left, right = grid[max(0, best - 1)], grid[min(64, best + 1)]
    golden = (5**0.5 - 1) / 2
    x, y = right - golden * (right - left), left + golden * (right - left)
    fx, fy = function(x), function(y)
    for _ in range(56):
        if fx < fy:
            left, x, fx = x, y, fy
            y = left + golden * (right - left)
            fy = function(y)
        else:
            right, y, fy = y, x, fx
            x = right - golden * (right - left)
            fx = function(x)
    return max(scores[best], fx, fy)


def prefix(alpha, theta):
    base = 1 - theta / 2
    return 2 * (1 - base ** (1 + alpha)) / (1 + alpha), (1 - theta) * base**alpha


def tail(alpha, coverage, loss):
    """Integrate the maximum of the curvature floor and the exponential branch."""
    floor = (1 - alpha) * coverage
    initial = coverage - loss
    if initial <= floor:
        return floor
    duration = min(1, log(initial / floor) / alpha)
    return -initial * expm1(-alpha * duration) / alpha + (1 - duration) * floor


def two_label_ratio(alpha, beta):
    """Optimize the two-label integral quotient directly in theta and z."""
    r = 1 - beta
    # Beyond this z, only the exponential tail branch applies for every theta.
    # The quotient there is linear fractional with limit r/c_alpha < 2.
    maximum_z = alpha / (1 - (1 - alpha) * exp(alpha))

    def best_at_theta(theta):
        integral, frozen = prefix(alpha, theta)

        def quotient(z):
            cost = integral + frozen + tail(alpha, z, alpha * min(z, frozen))
            return (2 - beta * integral + r * z) / cost

        return maximum(quotient, upper=maximum_z)

    return r / maximum(best_at_theta)


def reference_ratio(labels, alpha, beta):
    """Compute the backward values by direct maximization without derivatives."""
    q, r = 1 - alpha, 1 - beta
    unit_loss_q = min(nextafter(1.0, 0.0), q * exp(alpha))

    def residual(coefficient):
        def tail_return(s):
            coverage = 1 / (1 - s)
            return r * coverage - coefficient * tail(alpha, coverage, 1)

        price = max(0, maximum(tail_return, q, unit_loss_q))

        def phase(theta):
            integral, frozen = prefix(alpha, theta)
            profit = 2 - beta * integral - coefficient * (integral + frozen)
            return profit + price * alpha * frozen, alpha * (2 - integral) / q

        def return_per_unit(theta):
            profit, incoming = phase(theta)
            return profit / incoming

        for _ in range(labels - 2):
            through_phase = (alpha - beta) / alpha + maximum(return_per_unit)
            price = max(price, through_phase)
        return maximum(lambda theta: phase(theta)[0])

    left, right = 2, 2 + alpha - beta
    for _ in range(52):
        middle = (left + right) / 2
        if residual(middle) > 0:
            left = middle
        else:
            right = middle
    return r / ((left + right) / 2)


def main():
    start = perf_counter()
    examples = [
        (2, "0.5", "0"),
        (2, "0.9", "0.2"),
        (3, "0.9", "0.2"),
        (4, "0.6", "0.2"),
        (4, "0.9", "0.2"),
    ]
    max_error = 0.0
    for labels, alpha, beta in examples:
        actual = exact_ratio(labels, Decimal(alpha), Decimal(beta))
        if labels == 2:
            expected = two_label_ratio(float(alpha), float(beta))
        else:
            expected = reference_ratio(labels, float(alpha), float(beta))
        error = abs(float(actual.ratio) - expected)
        if error > 3e-12:
            raise AssertionError((labels, alpha, beta, actual.ratio, expected))
        max_error = max(max_error, error)
        print(f"N={labels}, alpha={alpha}, beta={beta}: Gamma_N={actual.ratio:.15f}")

    boundary_cases = [
        ("0.3", "1", "0"),
        ("0.2", "0.4", "0.3"),
        ("0.4", "0.4", "0.3"),
        ("1", "0.5", "0.2"),
    ]
    for labels in (2, 4):
        for alpha, beta, ratio in boundary_cases:
            actual = exact_ratio(labels, Decimal(alpha), Decimal(beta))
            if actual.ratio != Decimal(ratio) or actual.trial is not None:
                raise AssertionError((labels, alpha, beta, actual))

    alpha, beta = Decimal("0.999999"), Decimal("0.2")
    large = exact_ratio(18, alpha, beta, digits=12)
    repeated = exact_ratio(18, alpha, beta, digits=24)
    if not (0 < large.exchange_gap < Decimal("1e-100")):
        raise AssertionError(large.exchange_gap)
    if format(large.exchange_gap, ".12g") != format(repeated.exchange_gap, ".12g"):
        raise AssertionError((large.exchange_gap, repeated.exchange_gap))
    print(f"N=18, alpha={alpha}, beta={beta}: B - R_N={large.exchange_gap:.12g}")
    print(f"Five interior and eight boundary checks passed (largest absolute error {max_error:.2g}).")
    print(f"Elapsed: {perf_counter() - start:.2f} s")


if __name__ == "__main__":
    main()

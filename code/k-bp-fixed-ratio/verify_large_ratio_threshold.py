"""Certify K >= 85 and evaluate the fixed-ratio formula at selected K."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from math import factorial

from verify_equal import ONE, ZERO, prefix_terms


ALPHA = Fraction(9, 10)
BETA = Fraction(1, 5)
Q_CURVATURE = 1 - ALPHA
R_CURVATURE = 1 - BETA
FIRST_RATIO = 85
TRIAL = Fraction(257, 100)


def exponential_partial_sum(value, degree):
    return sum(value**index / factorial(index) for index in range(degree + 1))


def verify_threshold():
    """Use only exact rational comparisons and the alternating-series bound."""
    alpha, beta, q, r = ALPHA, BETA, Q_CURVATURE, R_CURVATURE
    v_lower, v_upper = Fraction("0.53588"), Fraction("0.53589")
    assert v_lower**10 < Fraction(1, 512) < v_upper**10
    c_lower = (1 - exponential_partial_sum(-alpha, 8)) / alpha
    c_upper = (1 - exponential_partial_sum(-alpha, 9)) / alpha
    assert 2 * c_lower > r
    z_lower = (2 - 2 * v_upper + 2 * alpha * c_lower) / (2 * c_upper - r)
    z_upper = (2 - 2 * v_lower + 2 * alpha * c_upper) / (2 * c_lower - r)
    assert 0 < z_lower < z_upper < Fraction("4.077446")

    universal_coefficient = 2 + alpha - beta
    k = FIRST_RATIO
    horizon = Fraction(k, k - 1)
    horizon_loss = universal_coefficient * z_upper * k / (k - 1) ** 2
    assert horizon_loss < Fraction("0.132621") < v_lower / 4
    assert z_upper / (k - 1) < v_lower
    # alpha * horizon < 1 and e < 3 imply exp(-alpha * horizon) > 1/3 > q.
    assert alpha * horizon < 1 and q < Fraction(1, 3)
    smaller_loss = universal_coefficient * z_lower * (k - 1) / (k - 2) ** 2
    assert smaller_loss > v_upper / 4

    # The surplus at z=Q(theta) is A + (B - C u) u**alpha.
    a = 2 - 2 * (TRIAL + beta) / (1 + alpha)
    b = (1 + q) * TRIAL - r
    c = 2 * (b - (TRIAL + beta) / (1 + alpha))
    stationary = alpha * b / ((1 + alpha) * c)
    assert c > 0 and Fraction(1, 2) < stationary < 1
    power_upper = Fraction("0.85805")
    assert stationary**9 < power_upper**10
    cap_margin = a + (b - c * stationary) * power_upper
    assert cap_margin == -Fraction(14653, 38000000) < 0
    # J >= v implies every zero-tail coefficient is at most 2/v < r/q.
    assert 2 / v_lower < r / q

    # Test a single feasible (theta,z) in the full-horizon quotient.
    theta, z = Fraction(3, 10), Fraction(78, 125)
    u = 1 - theta / 2
    w_lower, w_upper = Fraction("0.86392"), Fraction("0.86393")
    assert w_lower**10 < u**9 < w_upper**10
    integral_upper = 2 * (1 - u * w_lower) / (1 + alpha)
    q_theta_lower = (1 - theta) * w_lower
    q_theta_upper = (1 - theta) * w_upper
    initial_upper = z - alpha * q_theta_lower
    floor = q * z
    assert initial_upper > floor
    # log(1+x) >= x - x**2/2 gives this bound on the total excess over the floor.
    tail_upper = floor * horizon + (initial_upper - floor) ** 2 / (2 * alpha * floor)
    numerator_lower = 2 - beta * integral_upper + r * z
    denominator_upper = integral_upper + q_theta_upper + tail_upper
    witness_margin = numerator_lower - TRIAL * denominator_upper
    assert witness_margin == Fraction(104489539093, 86450000000000) > 0

    print(f"Certified all real K >= {FIRST_RATIO} by the sufficient conditions.")
    print(f"Upper surplus at z=Q: {cap_margin}")
    print(f"Lower surplus for (theta,z)=(3/10,78/125): {witness_margin}")
    print(f"K={FIRST_RATIO - 1} fails the first sufficient inequality.")


def fixed_ratio_value(capacity_ratio, digits):
    """Evaluate the full-horizon variational formula in Decimal arithmetic."""
    with localcontext() as context:
        context.prec = max(20, digits) + len(capacity_ratio.as_tuple().digits) + 24
        alpha, beta = Decimal("0.9"), Decimal("0.2")
        q, r = 1 - alpha, 1 - beta
        correction = q / (capacity_ratio - 1)
        tolerance = ONE.scaleb(-context.prec + 4)
        c_alpha = (1 - (-alpha).exp()) / alpha

        def trial(coefficient):
            target = r / coefficient - correction
            if not q < target < c_alpha:
                raise ArithmeticError("the trial does not resolve a strict positive tail")

            def tail_derivative(x):
                return q + (1 - (-x).exp() - q * x) / alpha

            low, high = ZERO, alpha
            while high - low > tolerance:
                middle = (low + high) / 2
                if tail_derivative(middle) < target:
                    low = middle
                else:
                    high = middle
            log_scale = (low + high) / 2
            q_over_s = (-log_scale).exp()
            weight = coefficient * q_over_s
            gap = (beta + coefficient) / weight - 1
            if 2 * gap >= alpha:
                theta = ZERO
            elif gap <= 0:
                theta = ONE
            else:
                theta = (alpha - 2 * gap) / (alpha - gap)
            integral, frozen = prefix_terms(alpha, theta)
            return 2 - (beta + coefficient) * integral - weight * frozen, theta, q / q_over_s

        low, high = Decimal("2.57"), Decimal("2.7")
        assert trial(low)[0] > 0 > trial(high)[0]
        while high - low > tolerance:
            middle = (low + high) / 2
            if trial(middle)[0] > 0:
                low = middle
            else:
                high = middle
        coefficient = (low + high) / 2
        _, theta, s = trial(coefficient)
        integral, frozen = prefix_terms(alpha, theta)
        z = alpha * frozen / (1 - s)
        horizon = 1 + 1 / (capacity_ratio - 1)
        floor = q * z
        tail = floor * horizon + z * (s - q - q * (s / q).ln()) / alpha
        recomputed = (2 - beta * integral + r * z) / (integral + frozen + tail)
        assert abs(recomputed - coefficient) < 40 * tolerance
        return coefficient, r / coefficient, theta, z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ratios", nargs="*", type=Decimal, default=list(map(Decimal, (100, 128, 1000))))
    parser.add_argument("--digits", type=int, default=24)
    args = parser.parse_args()
    if args.digits < 1 or any(not ratio.is_finite() or ratio < FIRST_RATIO for ratio in args.ratios):
        parser.error("require positive precision and finite K >= 85")
    verify_threshold()
    for capacity_ratio in args.ratios:
        coefficient, ratio, theta, z = fixed_ratio_value(capacity_ratio, args.digits)
        print(f"K = {capacity_ratio}")
        for label, value in (("R_K", coefficient), ("ratio", ratio), ("theta", theta), ("z", z)):
            print(f"  {label} = {value:.{args.digits}g}")


if __name__ == "__main__":
    main()

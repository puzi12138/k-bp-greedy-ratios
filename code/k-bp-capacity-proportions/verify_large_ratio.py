"""Evaluate the unrestricted positive-tail optimum and the large-ratio constant."""

import argparse
from decimal import Decimal, localcontext

from verify_equal import ONE, TWO, ZERO, prefix_optimum, prefix_terms


def tail_integral(alpha, floor, initial, duration):
    """Integrate max(floor, initial * exp(-alpha * x)) on [0, duration]."""
    if initial <= floor:
        return floor * duration
    switch = (initial / floor).ln() / alpha
    if duration >= switch:
        return (initial - floor) / alpha + floor * (duration - switch)
    return initial * (1 - (-alpha * duration).exp()) / alpha


def maximize_unimodal(function, left, right, tolerance):
    """Maximize a unimodal function on a closed interval by golden-section search."""
    endpoints = [(left, function(left)), (right, function(right))]
    fraction = (Decimal(5).sqrt() - 1) / 2
    x = right - fraction * (right - left)
    y = left + fraction * (right - left)
    value_x, value_y = function(x), function(y)
    while right - left > tolerance and left < x < y < right:
        if value_x < value_y:
            left, x, value_x = x, y, value_y
            y = left + fraction * (right - left)
            value_y = function(y)
        else:
            right, y, value_y = y, x, value_x
            x = right - fraction * (right - left)
            value_x = function(x)
    return max([*endpoints, (x, value_x), (y, value_y)], key=lambda item: item[1])


def unrestricted_parameters(alpha, beta, tolerance):
    """Return the trial root R, its maximizing angle, and its tail parameter."""
    q, r = 1 - alpha, 1 - beta
    _, prefix_maximum = prefix_optimum(alpha, beta)
    if r / q <= prefix_maximum:
        raise ValueError("require the strict positive-tail regime r/q > M")
    tail_endpoint = q * alpha.exp()
    if tail_endpoint == ONE:
        raise ValueError("increase --digits to resolve the tail interval at this curvature")

    def trial(coefficient):
        # For Q=1, a positive tail has z=alpha/(1-s) and cost z times this integral.
        def tail_surplus(s):
            gain = tail_integral(alpha, q, s, ONE)
            return alpha * (r - coefficient * gain) / (1 - s)

        s, tail_price = maximize_unimodal(tail_surplus, q, tail_endpoint, q * tolerance)
        prefix_weight = coefficient - max(ZERO, tail_price)
        angle_condition = (beta + coefficient) / prefix_weight - 1
        if angle_condition <= 0:
            theta = ONE
        elif 2 * angle_condition >= alpha:
            theta = ZERO
        else:
            theta = (alpha - 2 * angle_condition) / (alpha - angle_condition)
        integral, frozen = prefix_terms(alpha, theta)
        surplus = 2 - (beta + coefficient) * integral - prefix_weight * frozen
        return surplus, theta, s

    left, right = prefix_maximum, min(TWO + alpha - beta, r / q)
    while right - left > tolerance:
        middle = (left + right) / 2
        if trial(middle)[0] > 0:
            left = middle
        else:
            right = middle
    coefficient = (left + right) / 2
    _, theta, s = trial(coefficient)
    return coefficient, theta, s


def run(alpha, beta, ratios, digits):
    if not (alpha.is_finite() and beta.is_finite() and 0 <= beta < alpha < 1):
        raise ValueError("require finite curvatures with 0 <= beta < alpha < 1")
    if any(not ratio.is_finite() or ratio <= 1 for ratio in ratios):
        raise ValueError("each capacity ratio K must be finite and greater than one")
    input_digits = max(len(value.as_tuple().digits) for value in (alpha, beta, *ratios))
    with localcontext() as context:
        precision = max(digits, 16)
        context.prec = 2 * (precision + 12) + input_digits + 18
        tolerance = ONE.scaleb(-precision - 10)
        q, r = 1 - alpha, 1 - beta
        coefficient, theta, s = unrestricted_parameters(alpha, beta, tolerance)
        integral, frozen = prefix_terms(alpha, theta)
        prefix = integral + frozen
        tail_mass = alpha * frozen / (1 - s)
        floor, initial = q * tail_mass, s * tail_mass
        tail = tail_integral(alpha, floor, initial, ONE)
        cost = prefix + tail
        effective_comparison = 2 - beta * integral + r * tail_mass
        ratio = r * cost / effective_comparison
        leading = ratio * floor / cost
        floor_time = (s / q).ln() / alpha
        if abs(coefficient - effective_comparison / cost) > 8 * tolerance:
            raise ArithmeticError("reconstructed unrestricted quotient differs from root")
        if not 0 < floor_time < 1:
            raise ArithmeticError("the optimum did not resolve to a strict tail crossing")

        def display(value):
            return format(value, f".{digits}g")

        print(f"alpha={alpha}, beta={beta}")
        for label, value in (
            ("theta*", theta), ("s*", s), ("z*", tail_mass),
            ("R*", coefficient), ("Gamma*", ratio), ("tail-floor time", floor_time),
            ("D*", cost), ("large-K leading constant", leading),
        ):
            print(f"{label} = {display(value)}")

        if ratios:
            print("K        construction ratio      K * (construction ratio - Gamma*)")
        prefix_minimum = (1 - theta / 2)**alpha
        for capacity_ratio in ratios:
            extra_duration = 1 / (capacity_ratio - 1)
            if tail_mass * extra_duration >= prefix_minimum:
                print(f"{display(capacity_ratio):<8} requires larger K")
                continue
            extra_tail = tail_integral(alpha, floor, initial * (-alpha).exp(), extra_duration)
            upper = r * (cost + extra_tail) / effective_comparison
            scaled_gap = capacity_ratio * r * extra_tail / effective_comparison
            expected = capacity_ratio * extra_duration * leading
            if abs(scaled_gap - expected) > 8 * tolerance:
                raise ArithmeticError("extended-tail integral differs from the construction bound")
            print(f"{display(capacity_ratio):<8} {upper:<24.16g} {scaled_gap:.16g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alpha", nargs="?", default="0.9", help="actual submodular curvature")
    parser.add_argument("beta", nargs="?", default="0.2", help="actual supermodular curvature")
    parser.add_argument("--digits", type=int, default=24, help="displayed precision for the optimum")
    parser.add_argument("--ratios", nargs="*", default=["4", "16", "64", "256"], help="capacity ratios to check")
    args = parser.parse_args()
    if args.digits < 1:
        parser.error("require positive display precision")
    try:
        run(Decimal(args.alpha), Decimal(args.beta), [Decimal(k) for k in args.ratios], args.digits)
    except (ArithmeticError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()

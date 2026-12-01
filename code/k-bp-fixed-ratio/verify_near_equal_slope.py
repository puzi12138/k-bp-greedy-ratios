"""Recompute the two-label right derivative at equal capacities."""

import argparse
from decimal import Decimal, localcontext

from verify_equal import ONE, prefix_optimum, prefix_terms


ALPHA = Decimal("0.9")
BETA = Decimal("0.2")


def integrate(function, left, right, panels=1600):
    """Composite Simpson approximation with an even number of panels."""
    step = (right - left) / panels
    total = function(left) + function(right)
    for index in range(1, panels):
        total += (4 if index % 2 else 2) * function(left + index * step)
    return step * total / 3


def verify_slope(digits):
    with localcontext() as context:
        context.prec = max(50, digits + 28)
        alpha, beta = ALPHA, BETA
        q, r = 1 - alpha, 1 - beta
        theta, coefficient = prefix_optimum(alpha, beta)
        integral, frozen = prefix_terms(alpha, theta)
        prefix = integral + frozen
        equal_ratio = r / coefficient
        assert abs(equal_ratio - Decimal("0.332987544758883257130570433539")) < Decimal("1e-30")

        tail_incentive = r - q * coefficient
        z = (1 - (1 + alpha) * (2 - theta) * tail_incentive / coefficient) ** (1 / (1 + alpha))
        activation = 2 - (2 - theta) / z
        weight = (1 - theta / 2)**alpha
        singleton = (1 - activation / 2)**alpha
        surplus_derivative = coefficient * weight * (1 - z) / (2 - theta)
        coefficient_slope = surplus_derivative / prefix
        ratio_slope = -r * coefficient_slope / coefficient**2
        assert 0 < activation < theta

        def kernel(x):
            return (2 - theta)**alpha / (2 - x)**(2 + alpha)

        def kernel_times_price(x):
            return kernel(x) * (1 - x / 2)**alpha

        # Numerically solve the integral equation using its pointwise integrand.
        left, right = Decimal(0), theta
        for _ in range(50):
            middle = (left + right) / 2
            normalized_mass = coefficient * integrate(kernel, middle, theta)
            if normalized_mass > tail_incentive:
                left = middle
            else:
                right = middle
        quadrature_activation = (left + right) / 2
        quadrature_slope = coefficient * integrate(kernel_times_price, quadrature_activation, theta) / prefix
        assert abs(quadrature_activation - activation) < Decimal("1e-12")
        assert abs(quadrature_slope - coefficient_slope) < Decimal("1e-12")

        print("alpha = 0.9, beta = 0.2")
        for name, value in (
            ("equal-capacity M", coefficient),
            ("equal-capacity limit", equal_ratio),
            ("equal-capacity theta*", theta),
            ("tail activation x*", activation),
            ("tail singleton w(x*)", singleton),
            ("R'(1+)", coefficient_slope),
            ("gamma'(1+)", ratio_slope),
            ("integral check for R'(1+)", quadrature_slope),
        ):
            print(f"{name} = {value:.{digits}g}")

        first_active_integral, _ = prefix_terms(alpha, activation)
        print("delta        R difference/delta     gamma difference/delta")
        for exponent in (2, 3, 4, 5, 6):
            delta = ONE.scaleb(-exponent)
            start_count = 2 + delta - activation
            end_count = 2 + delta - theta
            frozen_price = singleton * (end_count / start_count)**alpha
            mixed_integral = (singleton * start_count - frozen_price * end_count) / (1 + alpha)
            active_integral = first_active_integral + mixed_integral
            prefix_gain = active_integral + (1 - theta) * frozen_price
            main_coverage = active_integral - delta * (singleton - frozen_price) / alpha
            assert prefix_gain > main_coverage + delta * singleton
            comparison_times_r = 2 - beta * main_coverage + r * delta * singleton
            greedy = prefix_gain + q * delta * singleton
            construction_coefficient = comparison_times_r / greedy
            construction_ratio = r * greedy / comparison_times_r
            finite_coefficient_slope = (construction_coefficient - coefficient) / delta
            finite_ratio_slope = (construction_ratio - equal_ratio) / delta
            assert abs(finite_coefficient_slope - coefficient_slope) < 3 * delta
            assert abs(finite_ratio_slope - ratio_slope) < delta
            print(f"{delta:<12} {finite_coefficient_slope:<22.14g} {finite_ratio_slope:.14g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int, default=24, help="displayed significant digits")
    args = parser.parse_args()
    if args.digits < 1:
        parser.error("require positive display precision")
    verify_slope(args.digits)


if __name__ == "__main__":
    main()

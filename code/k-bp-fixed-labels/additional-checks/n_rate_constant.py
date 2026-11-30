"""Evaluate a finite-product approximation of the fixed-curvature leading constant."""

import argparse
from decimal import Decimal, InvalidOperation, localcontext

from n_exact_ratio import intermediate_maximum, tail_parameters


def finite_product(alpha, beta, steps, digits):
    if not (alpha.is_finite() and beta.is_finite() and 0 <= beta < alpha < 1):
        raise ValueError("require finite decimals with 0 <= beta < alpha < 1")
    if steps < 1 or digits < 1:
        raise ValueError("require positive iteration count and digit count")
    with localcontext() as context:
        context.prec = digits + 30 + max(len(alpha.as_tuple().digits), len(beta.as_tuple().digits))
        difference = alpha - beta
        rho = (1 - alpha) / 2
        scale = rho**steps
        if not scale:
            raise ValueError("iteration count exceeds the decimal exponent range")
        context.prec += max(0, -scale.adjusted()) + max(0, -difference.adjusted())
        context.prec += max(0, -alpha.adjusted())
        bound = 2 + difference
        gamma = difference / alpha
        _, price = tail_parameters(alpha, beta, bound)

        def coefficient(gap, factor):
            return (1 - beta) * alpha * (1 - rho) * gap / (bound**2 * rho**2 * factor)

        previous = coefficient(gamma - price, Decimal(1))
        for index in range(1, steps + 1):
            _, gain = intermediate_maximum(alpha, beta, bound, price)
            price = max(price, gamma + gain)
            current = coefficient(gamma - price, rho**index)
            if index < steps:
                previous = current
        return current, abs(current - previous)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alpha", nargs="?", default="0.9")
    parser.add_argument("beta", nargs="?", default="0.2")
    parser.add_argument("--steps", type=int, default=24)
    parser.add_argument("--digits", type=int, default=16)
    args = parser.parse_args()
    try:
        estimate, last_change = finite_product(
            Decimal(args.alpha), Decimal(args.beta), args.steps, args.digits
        )
    except (InvalidOperation, ValueError) as error:
        parser.error(str(error))
    print(f"Finite-product estimate after {args.steps} steps = {estimate:.{args.digits}g}")
    print(f"Change from previous iterate = {last_change:.4g}")


if __name__ == "__main__":
    main()

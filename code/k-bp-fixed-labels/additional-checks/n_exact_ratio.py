"""Compute the sharp fixed-label K-BP greedy ratio over unrestricted capacities."""

import argparse
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation, getcontext, localcontext


ZERO = Decimal(0)
ONE = Decimal(1)
TWO = Decimal(2)


@dataclass(frozen=True)
class Trial:
    slack: Decimal
    first_theta: Decimal
    tail_s: Decimal | None
    tail_price: Decimal
    intermediate_thetas: tuple[Decimal | None, ...]


@dataclass(frozen=True)
class Result:
    denominator: Decimal
    ratio: Decimal
    trial: Trial


def validate_parameters(labels: int, alpha: Decimal, beta: Decimal, digits: int) -> None:
    if labels < 2:
        raise ValueError("require at least two labels")
    if digits < 1:
        raise ValueError("require positive output precision")
    if not (alpha.is_finite() and beta.is_finite() and 0 <= alpha <= 1 and 0 <= beta <= 1):
        raise ValueError("alpha and beta must be finite decimals in [0, 1]")


def bisect_increasing(function, left, right):
    for _ in range(4 * getcontext().prec):
        middle = left + (right - left) / 2
        if middle == left or middle == right:
            return middle
        value = function(middle)
        if value == 0:
            return middle
        if value < 0:
            left = middle
        else:
            right = middle
    return left + (right - left) / 2


def smooth_root(function, left, right):
    """Find a smooth increasing root, using Newton steps within the bracket."""
    point = left + (right - left) / 2
    for _ in range(12):
        value, slope = function(point)
        if value == 0:
            return point
        if value < 0:
            left = point
        else:
            right = point
        candidate = point - value / slope
        if candidate == point:
            return point
        if not left < candidate < right:
            candidate = left + (right - left) / 2
            if candidate == left or candidate == right:
                return candidate
        point = candidate
    return bisect_increasing(lambda point: function(point)[0], left, right)


def prefix_terms(alpha, theta):
    base = 1 - theta / 2
    weight = base**alpha
    integral = 2 * (1 - base * weight) / (1 + alpha)
    return integral, (1 - theta) * weight


def tail_parameters(alpha, beta, denominator):
    q, r = 1 - alpha, 1 - beta
    target = r / denominator
    if target <= q:
        return None, ZERO

    def residual(log_scale):
        decay = (-log_scale).exp()
        psi = q + (1 - decay - q * log_scale) / alpha
        return psi - target, (decay - q) / alpha

    log_scale = smooth_root(residual, ZERO, alpha)
    decay = (-log_scale).exp()
    return q / decay, denominator * (1 - decay) / alpha


def prefix_maximum(alpha, beta, denominator, price):
    """Return theta and max A over theta in [0, 1]."""
    a = beta + denominator
    d = denominator - alpha * price
    gap = beta + alpha * price
    if gap <= 0:
        theta = ONE
    elif 2 * gap >= d * alpha:
        theta = ZERO
    else:
        theta = (d * alpha - 2 * gap) / (d * alpha - gap)
    integral, frozen = prefix_terms(alpha, theta)
    return theta, 2 - a * integral - d * frozen


def intermediate_maximum(alpha, beta, denominator, price):
    """Return theta and max A/c over theta in [0, 1]."""
    a = beta + denominator
    d = denominator - alpha * price

    def negative_derivative_sign(theta):
        integral, frozen = prefix_terms(alpha, theta)
        k = 1 + alpha * (1 - theta) / (2 - theta)
        value = 2 * (a - 1) - d * ((2 - integral) * k - frozen)
        slope = d * (2 - integral) * alpha / (2 - theta) ** 2
        return value, slope

    if 2 * (a - 1) >= d * (1 + alpha):
        theta = ZERO
    elif negative_derivative_sign(ONE)[0] <= 0:
        theta = ONE
    else:
        theta = smooth_root(negative_derivative_sign, ZERO, ONE)
    integral, frozen = prefix_terms(alpha, theta)
    residual = 2 - a * integral - d * frozen
    return theta, (1 - alpha) * residual / (alpha * (2 - integral))


def evaluate_trial(labels: int, alpha: Decimal, beta: Decimal, denominator: Decimal) -> Trial:
    tail_s, tail_price = tail_parameters(alpha, beta, denominator)
    gamma = (alpha - beta) / alpha
    price = tail_price
    intermediate_thetas = []
    for _ in range(labels - 2):
        theta, gain = intermediate_maximum(alpha, beta, denominator, price)
        updated_price = gamma + gain
        if updated_price > price:
            price = updated_price
            intermediate_thetas.append(theta)
        else:
            intermediate_thetas.append(None)
    first_theta, slack = prefix_maximum(alpha, beta, denominator, price)
    return Trial(slack, first_theta, tail_s, tail_price, tuple(intermediate_thetas))


def exact_ratio(labels: int, alpha: Decimal, beta: Decimal, digits: int = 40) -> Result:
    """Solve the recursive region 0 <= beta < alpha < 1 and recover its angles."""
    validate_parameters(labels, alpha, beta, digits)
    if not beta < alpha < 1:
        raise ValueError("the recursive solver requires 0 <= beta < alpha < 1")

    significant_digits = max(len(alpha.as_tuple().digits), len(beta.as_tuple().digits))
    with localcontext() as context:
        context.prec = digits + 20 + max(significant_digits, -alpha.adjusted())
        # The zero-cutoff chain bounds B - R_N by (alpha - beta)(q/2)^(N-2).
        # Keep enough absolute precision to resolve that gap and the leading theta.
        span = (alpha - beta) * ((1 - alpha) / 2) ** (labels - 2)
        if not span:
            raise ValueError("the label count exceeds the decimal exponent range")
        context.prec += max(0, -span.adjusted())
        bound = 2 + alpha - beta

        def negative_slack(denominator):
            return -evaluate_trial(labels, alpha, beta, denominator).slack

        denominator = bisect_increasing(negative_slack, max(TWO, bound - 2 * span), bound)
        trial = evaluate_trial(labels, alpha, beta, denominator)
        return Result(denominator, (1 - beta) / denominator, trial)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("labels", type=int, nargs="?", default=3, help="number of labels (default: 3)")
    parser.add_argument("alpha", nargs="?", default="0.9", help="submodular curvature (default: 0.9)")
    parser.add_argument("beta", nargs="?", default="0.2", help="supermodular curvature (default: 0.2)")
    parser.add_argument("--digits", type=int, default=40, help="output significant digits (default: 40)")
    args = parser.parse_args()

    def display(value):
        return format(value, f".{args.digits}g")

    try:
        alpha, beta = Decimal(args.alpha), Decimal(args.beta)
        validate_parameters(args.labels, alpha, beta, args.digits)
    except InvalidOperation:
        parser.error("alpha and beta must be finite decimals in [0, 1]")
    except ValueError as error:
        parser.error(str(error))

    if beta == 1 or alpha <= beta or alpha == 1:
        with localcontext() as context:
            context.prec = args.digits + 20 + len(beta.as_tuple().digits)
            if beta == 1:
                denominator, ratio = None, ZERO
            else:
                denominator = TWO if alpha <= beta else 3 - beta
                ratio = (1 - beta) / denominator
        print(f"N = {args.labels}, alpha = {args.alpha}, beta = {args.beta}")
        print(f"R = {display(denominator)}" if denominator is not None else "R = n/a (beta = 1)")
        print(f"ratio = {display(ratio)} (closed form)")
        return

    try:
        result = exact_ratio(args.labels, alpha, beta, digits=args.digits)
    except (InvalidOperation, ValueError) as error:
        parser.error(str(error))

    trial = result.trial
    print(f"N = {args.labels}, alpha = {args.alpha}, beta = {args.beta}")
    print(f"R = {display(result.denominator)}")
    print(f"r/R = {display(result.ratio)}")
    print(f"first theta = {display(trial.first_theta)}")
    if trial.tail_s is None:
        print("tail s = n/a (zero tail price)")
    else:
        print(f"tail s = {display(trial.tail_s)}")
    print(f"tail p0 = {display(trial.tail_price)}")
    if trial.intermediate_thetas:
        choices = ", ".join(
            "skipped" if theta is None else display(theta) for theta in trial.intermediate_thetas
        )
        print(f"intermediate thetas (backward order) = {choices}")


if __name__ == "__main__":
    main()

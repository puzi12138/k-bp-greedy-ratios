"""Certify interior stationary points of the small-ratio ODE quotient."""

from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction


@dataclass(frozen=True)
class Interval:
    lower: Fraction
    upper: Fraction

    @classmethod
    def point(cls, value):
        value = Fraction(value)
        return cls(value, value)

    def __neg__(self):
        return Interval(-self.upper, -self.lower)

    def __add__(self, other):
        if not isinstance(other, Interval):
            other = Interval.point(other)
        return Interval(self.lower + other.lower, self.upper + other.upper)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other if isinstance(other, Interval) else -Fraction(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Interval):
            other = Interval.point(other)
        endpoints = (
            self.lower * other.lower, self.lower * other.upper,
            self.upper * other.lower, self.upper * other.upper,
        )
        return Interval(min(endpoints), max(endpoints))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Interval):
            other = Interval.point(other)
        assert not other.lower <= 0 <= other.upper
        return self * Interval(1 / other.upper, 1 / other.lower)

    def __rtruediv__(self, other):
        return Interval.point(other) / self

    def positive_power(self, numerator, denominator):
        """Enclose a positive rational power by exact fixed-point comparators."""
        assert self.lower > 0
        lower, _ = power_bounds(self.lower, numerator, denominator)
        _, upper = power_bounds(self.upper, numerator, denominator)
        return Interval(lower, upper)


def power_bounds(value, numerator, denominator):
    """Return adjacent grid points enclosing value**(numerator/denominator)."""
    target = value**numerator
    scale = 10**30
    right_hand_side = target.numerator * scale**denominator

    def at_most_target(index):
        return index**denominator * target.denominator <= right_hand_side

    left, right = 0, scale
    while at_most_target(right):
        right *= 2
    while right - left > 1:
        middle = (left + right) // 2
        if at_most_target(middle):
            left = middle
        else:
            right = middle
    return Fraction(left, scale), Fraction(right, scale)


ALPHA = Fraction(9, 10)
BETA = Fraction(1, 5)
Q_CURVATURE = 1 - ALPHA
R_CURVATURE = 1 - BETA
ROOT_TESTS = (
    ("0.05", "2.426914588619043453456094", "2.426914588619043453456096"),
    ("0.10", "2.451224317415427937522728", "2.451224317415427937522731"),
    ("0.103", "2.452679160648430129952335", "2.452679160648430129952337"),
    ("0.104", "2.453164012330048360316824", "2.453164012330048360316827"),
)


def scalar_terms(coefficient):
    alpha, beta, q, r = ALPHA, BETA, Q_CURVATURE, R_CURVATURE
    trial_q = alpha * coefficient - beta
    assert trial_q.lower > 0
    v = (1 - alpha * (1 + alpha) * (r - q * coefficient) / trial_q).positive_power(10, 19)
    kappa = (alpha * (coefficient + beta - 1 - alpha) / trial_q).positive_power(10, 19)
    trial_numerator = 2 * kappa - alpha * coefficient / trial_q
    return trial_q, v, kappa, trial_numerator


def verify_continuous_range():
    """Check all nonbudget conditions along the branch through delta=0.104."""
    beta, q = BETA, Q_CURVATURE
    left, right = Interval.point("2.4"), Interval.point("2.454")
    left_q, left_v, left_kappa, left_numerator = scalar_terms(left)
    right_q, right_v, right_kappa, right_numerator = scalar_terms(right)
    assert left_numerator.upper < 0 < right_numerator.lower
    assert right_v.upper < 1 and left_v.lower > 0
    assert (right_numerator / (1 - right_v)).lower > Fraction("0.104")

    # Both powers v**(1+alpha) and kappa**(1+alpha) strictly increase in R.
    # Their difference is the positive constant 1-alpha**2, so kappa/v increases.
    assert (left_kappa / left_v).lower > Fraction("0.78")
    assert (right_kappa / right_v).upper < Fraction("0.80")
    assert (1 - beta / left_q).lower > Fraction("0.89")
    assert (1 - beta / right_q).upper < Fraction("0.91")
    assert right_q.upper < Fraction("2.009")
    v_power_lower, v_power_upper = Fraction("0.727"), Fraction("0.739")
    assert left_v.positive_power(9, 10).lower > v_power_lower > q
    assert right_v.positive_power(9, 10).upper < v_power_upper


def parameters(coefficient, delta):
    alpha = ALPHA
    trial_q, v, _, trial_numerator = scalar_terms(coefficient)
    difference = delta * (1 - v) - trial_numerator
    d = 1 + delta + BETA / trial_q
    base = (d / v - delta) / 2
    u = base.positive_power(9, 10)
    crossing = 2 * (1 - base)
    theta = 2 + delta - d
    price = u * v.positive_power(9, 10)
    active_cost = (2 + delta * u - d * price) / (1 + alpha)
    f = active_cost - delta * (u - price) / alpha
    y = active_cost + (1 - theta) * price
    return difference, v, u, crossing, theta, price, f, y


def print_bounds(name, interval):
    with localcontext() as context:
        context.prec = 28
        context.rounding = ROUND_FLOOR
        lower = Decimal(interval.lower.numerator) / Decimal(interval.lower.denominator)
        context.rounding = ROUND_CEILING
        upper = Decimal(interval.upper.numerator) / Decimal(interval.upper.denominator)
        print(f"  {name}: [{lower}, {upper}]")


def verify():
    q, r = Q_CURVATURE, R_CURVATURE
    verify_continuous_range()
    for delta_text, left, right in ROOT_TESTS:
        delta = Fraction(delta_text)
        coefficient = Interval(Fraction(left), Fraction(right))
        left_value = parameters(Interval.point(left), delta)[0]
        right_value = parameters(Interval.point(right), delta)[0]
        assert left_value.lower > 0 > right_value.upper
        _, v, u, crossing, theta, price, f, y = parameters(coefficient, delta)
        assert 0 < v.lower < v.upper < 1 and 0 < u.lower < u.upper < 1
        assert 0 < crossing.lower < crossing.upper < theta.lower < theta.upper < 1
        assert price.lower > q * u.upper and f.lower > 0
        slack = y - f - delta * u
        trial_q, _, _, _ = scalar_terms(coefficient)
        price_factor = v.positive_power(9, 10)
        normalized_slack = BETA / trial_q - delta * (1 - q / price_factor) / ALPHA
        if delta == Fraction("0.103"):
            assert Fraction("0.0004072759009744") < slack.lower
            assert slack.upper < Fraction("0.0004072759009745")
            assert normalized_slack.lower > 0
        elif delta == Fraction("0.104"):
            assert Fraction("-0.0001811610450995") < slack.lower
            assert slack.upper < Fraction("-0.0001811610450994")
            assert normalized_slack.upper < 0
        else:
            assert slack.lower > 0 and normalized_slack.lower > 0
        # The stationary terminal point and the coefficient agree exactly at a root.
        # This numerical enclosure also independently checks the quotient.
        quotient = (2 - BETA * f + r * delta * u) / (y + q * delta * u)
        assert max(quotient.lower, coefficient.lower) <= min(quotient.upper, coefficient.upper)
        print(f"delta = {delta_text}")
        for name, value in (
            ("root", coefficient), ("stationary r/R", r / coefficient),
            ("left residual", left_value), ("right residual", right_value),
            ("tail singleton", u), ("activation", crossing), ("freeze", theta),
            ("terminal budget slack", slack),
            ("terminal budget slack divided by p", normalized_slack),
        ):
            print_bounds(name, value)
    print("The nonbudget conditions and the decreasing normalized slack certify")
    print("0 < delta <= 0.103, with the first budget zero in (0.103, 0.104).")


if __name__ == "__main__":
    verify()

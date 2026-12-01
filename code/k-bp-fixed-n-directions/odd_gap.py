"""Bracket the even-capacity recursion and the odd-label lower bound."""

from argparse import ArgumentParser
from decimal import Decimal, getcontext, localcontext
from fractions import Fraction as Q


class Interval:
    """Exact arithmetic on closed rational intervals."""

    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        if self.lo > self.hi:
            raise ValueError("empty interval")

    @staticmethod
    def of(value):
        return value if isinstance(value, Interval) else Interval(value)

    def __add__(self, other):
        other = self.of(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return self.of(other) + (-self)

    def __mul__(self, other):
        other = self.of(other)
        corners = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(corners), max(corners))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.of(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("interval divisor contains zero")
        return self * Interval(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return self.of(other) / self


class ExactRecursion:
    def __init__(self, alpha, beta, bits):
        if not 0 <= beta < alpha < 1:
            raise ValueError("require 0 <= beta < alpha < 1")
        if alpha.denominator > 1000:
            raise ValueError("use a reduced alpha denominator at most 1000")
        self.alpha = alpha
        self.beta = beta
        self.q = 1 - alpha
        self.r = 1 - beta
        self.upper = 2 + alpha - beta
        self.mu = 1 - beta / alpha
        self.bits = bits
        self.scale = 1 << bits
        self.scaled_power = self.scale ** alpha.denominator

    def round(self, value):
        low = (value.lo * self.scale).__floor__()
        high = (value.hi * self.scale).__ceil__()
        return Interval(Q(low, self.scale), Q(high, self.scale))

    def power(self, base):
        """Enclose x^alpha by adjacent dyadic numbers via integer powers."""
        if base == 1:
            return Interval(1)
        exponent = self.alpha
        right = base.numerator ** exponent.numerator * self.scaled_power
        divisor = base.denominator ** exponent.numerator
        low, high = 0, self.scale
        while high - low > 1:
            middle = (low + high) // 2
            comparison = middle ** exponent.denominator * divisor
            if comparison == right:
                return Interval(Q(middle, self.scale))
            if comparison < right:
                low = middle
            else:
                high = middle
        return Interval(Q(low, self.scale), Q(high, self.scale))

    def terms(self, theta):
        theta = Interval.of(theta)
        base = 1 - theta / 2
        weight = Interval(self.power(base.lo).lo, self.power(base.hi).hi)
        integral = 2 * (1 - base * weight) / (1 + self.alpha)
        frozen = (1 - theta) * weight
        return integral, frozen

    def surplus(self, trial, price, theta):
        integral, frozen = self.terms(theta)
        gap = 2 - (self.beta + trial) * integral - (trial - self.alpha * price) * frozen
        return gap, integral

    def outer_maximum(self, trial, price):
        k = trial - self.alpha * price
        if k <= 0:
            theta = Q(0)
        else:
            gap = (self.beta + trial) / k - 1
            if gap <= 0:
                theta = Q(1)
            elif gap >= self.alpha / 2:
                theta = Q(0)
            else:
                theta = (self.alpha - 2 * gap) / (self.alpha - gap)
        return self.surplus(trial, price, theta)[0]

    def interior_maximum(self, trial, price):
        k = trial - self.alpha * price

        def derivative_sign(theta):
            integral, frozen = self.terms(theta)
            eta = self.alpha * (1 - theta) / (2 - theta)
            return k * ((2 - integral) * (1 + eta) - frozen) - 2 * (self.beta + trial - 1)

        left, right = Q(0), Q(1)
        if k <= 0 or derivative_sign(left).hi <= 0:
            right = left
        elif derivative_sign(right).lo >= 0:
            left = right
        else:
            # The derivative-sign expression decreases with slope at most -k*alpha/4.
            slope_bound = k * self.alpha / 4
            for _ in range(self.bits):
                middle = (left + right) / 2
                sign = derivative_sign(middle)
                if sign.lo > 0:
                    left = middle
                elif sign.hi < 0:
                    right = middle
                else:
                    radius = max(-sign.lo, sign.hi) / slope_bound
                    left = max(left, middle - radius)
                    right = min(right, middle + radius)
                    break
        gap, integral = self.surplus(trial, price, Interval(left, right))
        return self.q * gap / (self.alpha * (2 - integral))

    def test(self, trial, stages):
        price = Interval(0)
        for _ in range(stages - 1):
            # A positive earlier test persists, since subsequent prices do not fall.
            early = self.outer_maximum(trial, price.lo)
            if early.lo > 0:
                # Only the sign is used by the outer bisection here.
                return early
            left = self.interior_maximum(trial, price.lo)
            right = self.interior_maximum(trial, price.hi)
            price = self.round(
                Interval(
                    max(price.lo, self.mu + left.lo),
                    max(price.hi, self.mu + right.hi),
                )
            )
        return Interval(
            self.outer_maximum(trial, price.lo).lo,
            self.outer_maximum(trial, price.hi).hi,
        )

    def root(self, stages, digits):
        lower, upper = Q(2), self.upper
        target = Q(1, 10**digits)
        while upper - lower > target:
            middle = (lower + upper) / 2
            value = self.test(middle, stages)
            if value.lo > 0:
                lower = middle
            elif value.hi < 0:
                upper = middle
            else:
                # The final residual decreases at least as fast as min J >= 1/2.
                radius = 2 * max(-value.lo, value.hi)
                new_lower = max(lower, middle - radius)
                new_upper = min(upper, middle + radius)
                if new_upper - new_lower >= upper - lower:
                    raise ArithmeticError("increase the working precision")
                lower, upper = new_lower, new_upper
        return Interval(lower, upper)

    def bounds(self, pairs, digits):
        previous = self.root(pairs, digits)
        following = self.root(pairs + 1, digits)
        w = self.power(Q(1, 2))
        c = (1 + self.alpha) * w / (2 - w)
        d = Interval(max(0, self.r / self.q - previous.hi),
                     max(0, self.r / self.q - previous.lo))
        coefficient = (c * previous + d * following) / (c + d)
        return previous, following, self.r / previous, self.r / coefficient


class DecimalRecursion:
    """Numerical fallback for a curvature with a large rational denominator."""

    def __init__(self, alpha, beta):
        self.alpha = Decimal(alpha.numerator) / Decimal(alpha.denominator)
        self.beta = Decimal(beta.numerator) / Decimal(beta.denominator)
        self.q = 1 - self.alpha
        self.r = 1 - self.beta
        self.upper = 2 + self.alpha - self.beta
        self.mu = 1 - self.beta / self.alpha

    def terms(self, theta):
        base = 1 - theta / 2
        weight = base ** self.alpha
        return 2 * (1 - base * weight) / (1 + self.alpha), (1 - theta) * weight

    def surplus(self, trial, price, theta):
        integral, frozen = self.terms(theta)
        gap = 2 - (self.beta + trial) * integral - (trial - self.alpha * price) * frozen
        return gap, integral

    def test(self, trial, stages):
        price = Decimal(0)
        for _ in range(stages - 1):
            k = trial - self.alpha * price
            theta = Decimal(0)
            if k > 0:
                def interior_derivative_sign(angle):
                    integral, frozen = self.terms(angle)
                    slope = 1 + self.alpha * (1 - angle) / (2 - angle)
                    return k * ((2 - integral) * slope - frozen) - 2 * (self.beta + trial - 1)

                left, right = Decimal(0), Decimal(1)
                if interior_derivative_sign(right) >= 0:
                    theta = right
                elif interior_derivative_sign(left) > 0:
                    for _ in range(4 * getcontext().prec):
                        theta = (left + right) / 2
                        if theta in (left, right):
                            break
                        if interior_derivative_sign(theta) > 0:
                            left = theta
                        else:
                            right = theta
                    theta = (left + right) / 2
            gap, integral = self.surplus(trial, price, theta)
            price = max(price, self.mu + self.q * gap / (self.alpha * (2 - integral)))
        k = trial - self.alpha * price
        theta = Decimal(0)
        if k > 0:
            gap = (self.beta + trial) / k - 1
            if gap <= 0:
                theta = Decimal(1)
            elif gap < self.alpha / 2:
                theta = (self.alpha - 2 * gap) / (self.alpha - gap)
        return self.surplus(trial, price, theta)[0]

    def root(self, stages, digits):
        lo, hi = Decimal(2), self.upper
        target = Decimal(10) ** -digits
        while hi - lo > target:
            middle = (lo + hi) / 2
            if self.test(middle, stages) > 0:
                lo = middle
            else:
                hi = middle
        return (lo + hi) / 2


def decimal_bound(x, digits, upper):
    scale = 10**digits
    integer = (x * scale).__ceil__() if upper else (x * scale).__floor__()
    return f"{integer // scale}.{integer % scale:0{digits}d}"


def display(name, value, digits):
    print(f"{name}: [{decimal_bound(value.lo, digits, False)}, "
          f"{decimal_bound(value.hi, digits, True)}]")


def certify_example():
    alpha, beta = Q(9, 10), Q(1, 5)
    solver = ExactRecursion(alpha, beta, 96)
    z1, z2, even_ratio, odd_lower = solver.bounds(1, 15)
    assert z1.hi < Q("2.402493") and z2.hi < Q("2.683662")
    assert Q(278, 519) ** 10 < Q(1, 512)
    assert Q(19, 10) * Q(278, 519) / (2 - Q(278, 519)) == Q(139, 200)
    c, a, b = Q(139, 200), Q(2403, 1000), Q(671, 250)
    conservative = solver.r / ((c * a + (8 - a) * b) / (c + 8 - a))
    assert conservative == Q(5033600, 16692433) > Q(".3015")
    assert odd_lower.lo > Q(".3015920")
    display("Z_1", z1, 14)
    display("Z_2", z2, 14)
    display("Four-label equal-capacity ratio", solver.r / z2, 14)
    display("Analytic three-label lower bound", odd_lower, 14)
    print(f"Conservative lower bound on gamma_3: {conservative} > 0.3015")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=int, default=1,
                        help="number of label pairs m for the 2m and 2m+1 results")
    parser.add_argument("--alpha", type=Q, default=Q(9, 10))
    parser.add_argument("--beta", type=Q, default=Q(1, 5))
    parser.add_argument("--digits", type=int, default=12)
    parser.add_argument("--decimal", action="store_true",
                        help="use Decimal approximation instead of exact intervals")
    parser.add_argument("--certify-example", action="store_true")
    args = parser.parse_args()
    if args.certify_example:
        certify_example()
        return
    if args.pairs < 1 or args.digits < 1 or not 0 <= args.beta < args.alpha < 1:
        parser.error("require positive pairs and digits, and 0 <= beta < alpha < 1")
    if args.decimal:
        with localcontext() as context:
            context.prec = 25 + args.digits
            solver = DecimalRecursion(args.alpha, args.beta)
            z = solver.root(args.pairs, args.digits + 5)
            print(f"Z_{args.pairs} ≈ {z:.{args.digits}g}")
            print(f"gamma_{2 * args.pairs} ≈ {solver.r / z:.{args.digits}g}")
        return
    try:
        solver = ExactRecursion(args.alpha, args.beta, max(96, 6 * args.digits + 30))
        previous, following, even_ratio, odd_lower = solver.bounds(args.pairs, args.digits + 3)
    except (ValueError, ArithmeticError) as error:
        parser.error(str(error))
    display(f"Z_{args.pairs}", previous, args.digits)
    display(f"Z_{args.pairs + 1}", following, args.digits)
    display(f"gamma_{2 * args.pairs}", even_ratio, args.digits)
    display(f"Analytic lower bound on gamma_{2 * args.pairs + 1}", odd_lower, args.digits)


if __name__ == "__main__":
    main()

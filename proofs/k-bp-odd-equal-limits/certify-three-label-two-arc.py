"""Certify a two-equation root by a directed interval contraction test."""

from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN, localcontext


PRECISION = 60


def directed(rounding, action):
    with localcontext() as context:
        context.prec = PRECISION
        context.rounding = rounding
        return action()


@dataclass(frozen=True)
class Interval:
    lo: Decimal
    hi: Decimal

    @staticmethod
    def make(value):
        if isinstance(value, Interval):
            return value
        return Interval(Decimal(value), Decimal(value))

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __add__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        other = self.make(other)
        return Interval(
            directed(ROUND_FLOOR, lambda: self.lo + other.lo),
            directed(ROUND_CEILING, lambda: self.hi + other.hi),
        )

    __radd__ = __add__

    def __sub__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        return self + (-self.make(other))

    def __rsub__(self, other):
        return self.make(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        other = self.make(other)
        pairs = [(a, b) for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(
            directed(ROUND_FLOOR, lambda: min(a * b for a, b in pairs)),
            directed(ROUND_CEILING, lambda: max(a * b for a, b in pairs)),
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        other = self.make(other)
        assert not other.lo <= 0 <= other.hi
        return self * Interval(
            directed(ROUND_FLOOR, lambda: 1 / other.hi),
            directed(ROUND_CEILING, lambda: 1 / other.lo),
        )

    def __rtruediv__(self, other):
        return self.make(other) / self

    def exp(self):
        return Interval(
            directed(ROUND_HALF_EVEN, lambda: self.lo.exp().next_minus()),
            directed(ROUND_HALF_EVEN, lambda: self.hi.exp().next_plus()),
        )

    def log(self):
        assert self.lo > 0
        return Interval(
            directed(ROUND_HALF_EVEN, lambda: self.lo.ln().next_minus()),
            directed(ROUND_HALF_EVEN, lambda: self.hi.ln().next_plus()),
        )

    def __pow__(self, other):
        return (self.log() * other).exp()

    def abs_upper(self):
        return max(self.lo.copy_abs(), self.hi.copy_abs())


@dataclass(frozen=True)
class Jet:
    value: Interval
    gradient: tuple[Interval, Interval]

    @staticmethod
    def make(value):
        if isinstance(value, Jet):
            return value
        zero = Interval.make(0)
        return Jet(Interval.make(value), (zero, zero))

    @staticmethod
    def variable(value, index):
        return Jet(value, tuple(Interval.make(int(i == index)) for i in range(2)))

    def __neg__(self):
        return Jet(-self.value, tuple(-derivative for derivative in self.gradient))

    def __add__(self, other):
        other = self.make(other)
        return Jet(
            self.value + other.value,
            tuple(a + b for a, b in zip(self.gradient, other.gradient)),
        )

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-self.make(other))

    def __rsub__(self, other):
        return self.make(other) + (-self)

    def __mul__(self, other):
        other = self.make(other)
        return Jet(
            self.value * other.value,
            tuple(a * other.value + b * self.value for a, b in zip(self.gradient, other.gradient)),
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.make(other)
        result = self.value / other.value
        return Jet(
            result,
            tuple((a - result * b) / other.value for a, b in zip(self.gradient, other.gradient)),
        )

    def __rtruediv__(self, other):
        return self.make(other) / self

    def exp(self):
        value = self.value.exp()
        return Jet(value, tuple(value * derivative for derivative in self.gradient))

    def log(self):
        return Jet(
            self.value.log(),
            tuple(derivative / self.value for derivative in self.gradient),
        )

    def __pow__(self, other):
        return (self.log() * other).exp()


def profile(h, d):
    a = Interval.make(".9")
    beta = Interval.make(".2")
    q = 1 - a
    mu = 1 - beta / a
    m = 1 + a
    nu = m / a
    c = q**(1 / a)
    ell = ((d - 1) / c).exp() / d
    A = (a * q * h**(-nu) * d**(1 - m) / (-h.log()))**(1 / m)
    U = q * A**(-a)
    z = U * d**(-a)
    s = 3 + h**(1 / a) * (A * h.log() / a - 3)
    H = (
        h + 3 * (1 - h) - 3 * (1 - h**nu) / nu
        + A / a * ((h**nu - 1) / nu**2 - h**nu * h.log() / nu)
    )
    C = q * m * m / (h**(-nu) * (1 / (d * ell))**m - 1 - q * m)
    S = C * (h**(-nu) - 1) / m
    primal = m * H + h - (3 - z - A * (1 - z**nu) / nu)
    dual = mu * (S + (1 - s) * (C + m * S)) - 1
    y = 1 - ell
    u = U * ell**a
    floor = q * u
    v = 1 - c * ell
    R = 1 + mu * (a + C)
    ratio = (1 - beta) / R
    return locals(), (primal, dual)


def main():
    center = tuple(map(Interval.make, ("0.835718218292539438216", "0.998843880895776673316")))
    rad = Interval.make("1e-16")
    box = tuple(x + Interval(-rad.hi, rad.hi) for x in center)
    inverse = tuple(tuple(map(Interval.make, row)) for row in (
        ("0.361605066095", "0.000702094850"),
        ("-0.037223826567", "0.008413032057"),
    ))
    _, equations = profile(*center)
    correction = [
        sum(coeff * f for coeff, f in zip(row, equations))
        for row in inverse
    ]
    info, differentiated = profile(*(Jet.variable(x, i) for i, x in enumerate(box)))
    norm_terms = [
        [
            (
                Interval.make(int(i == j))
                - sum(inverse[i][k] * differentiated[k].gradient[j] for k in range(2))
            ).abs_upper()
            for j in range(2)
        ]
        for i in range(2)
    ]
    norms = [directed(ROUND_CEILING, lambda: sum(row)) for row in norm_terms]
    assert max(norms) < Decimal("1e-8")
    assert max(x.abs_upper() for x in correction) < Decimal("1e-19")
    for positive_gap in (
        info["h"], 1 - info["h"], info["d"] - info["c"], 1 - info["d"],
        info["s"], 1 - info["s"], info["y"], info["v"] - info["y"],
        1 - info["v"], info["u"] - info["q"], info["h"] - info["z"], info["C"],
    ):
        assert positive_gap.value.lo > 0
    ratio = info["ratio"].value
    assert ratio.lo > Decimal("0.30792656294111")
    assert ratio.hi < Decimal("0.30792656294113")
    print("Maximum derivative row sums:", *norms)
    print("Corrections:", *(x.abs_upper() for x in correction))
    print(f"Certified ratio in [{ratio.lo}, {ratio.hi}]")


if __name__ == "__main__":
    main()

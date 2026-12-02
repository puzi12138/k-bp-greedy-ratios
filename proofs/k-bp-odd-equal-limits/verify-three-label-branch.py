"""Certify the three-label branch thresholds and one finite approximation."""

from fractions import Fraction


def root_bounds(power, exponent, steps=80):
    """Enclose the positive root of x**exponent = power by dyadics."""
    low, high = Fraction(0), max(Fraction(1), power)
    for _ in range(steps):
        middle = (low + high) / 2
        if middle**exponent < power:
            low = middle
        else:
            high = middle
    return low, high


def v_above(alpha, threshold):
    """Evaluate alpha**(2 / (1 + alpha)) > threshold exactly."""
    a, b = alpha.numerator, alpha.denominator
    return alpha ** (2 * b) > threshold ** (a + b)


def v_bounds(alpha):
    a, b = alpha.numerator, alpha.denominator
    return root_bounds(alpha ** (2 * b), a + b)


def limiting_ratio(alpha, beta, v):
    inverse = 1 + alpha - beta + alpha**2 / (2 * v - alpha)
    return (1 - beta) / inverse


def column_length(cutoff, price, q):
    return max(0, min(cutoff, price / q) - price)


def finite_profile_ratio(n, alpha, beta, v_lo, v_hi):
    q = 1 - alpha
    mu = 1 - beta / alpha
    a, b = alpha.numerator, alpha.denominator
    tail_length = 2 * (2 * v_lo - 1) / alpha
    head = []
    tail = []
    for i in range(1, n + 1):
        t = Fraction(i, n)
        base = (1 - t / 2) / v_hi
        head.append(max(1, root_bounds(base**a, b, steps=48)[0]))
        tail.append(q * max(0, 1 - t / tail_length))
    prices = head + tail
    assert head[-1] == 1
    assert all(a >= b for a, b in zip(prices, prices[1:]))

    gain = sum(prices) / n
    shared = alpha * gain
    earlier = Fraction(0)
    for i, cutoff in enumerate(prices):
        if i == 0 or prices[i - 1] > cutoff:
            ordinary_columns = sum(column_length(cutoff, price, q) for price in prices)
            batch = column_length(cutoff, Fraction(1), q)
            shared = min(shared, alpha * earlier / n + ordinary_columns / n + batch)
        earlier += cutoff
    effective_value = gain + 1 + mu * shared - beta * prices[0] / n
    return (1 - beta) * gain / effective_value


def main():
    a0_lo, a0_hi = Fraction("0.5786"), Fraction("0.5787")
    a1_lo, a1_hi = Fraction("0.7175"), Fraction("0.7176")
    assert not v_above(a0_lo, Fraction(1, 2))
    assert v_above(a0_hi, Fraction(1, 2))
    assert not v_above(a1_lo, (2 + a1_lo) / 4)
    assert v_above(a1_hi, (2 + a1_hi) / 4)
    print("0.5786 < alpha_0 < 0.5787")
    print("0.7175 < alpha_1 < 0.7176")

    alpha, beta = Fraction(2, 3), Fraction(1, 5)
    v_lo, v_hi = v_bounds(alpha)
    assert Fraction(1, 2) < v_lo <= v_hi < (2 + alpha) / 4
    assert beta < alpha * (2 * v_lo - 1) / (2 * v_lo - alpha)
    ratio_lo = limiting_ratio(alpha, beta, v_lo)
    ratio_hi = limiting_ratio(alpha, beta, v_hi)
    assert Fraction("0.35455427102299") < ratio_lo <= ratio_hi < Fraction("0.35455427102300")
    print("0.35455427102299 < gamma_3(2/3,1/5) < 0.35455427102300")

    ratio_32 = finite_profile_ratio(32, alpha, beta, v_lo, v_hi)
    ratio_128 = finite_profile_ratio(128, alpha, beta, v_lo, v_hi)
    assert ratio_hi < ratio_128 < ratio_32
    assert ratio_128 - ratio_lo < Fraction(1, 200)
    print(f"Complementary finite profile ratios at n=32,128 are {float(ratio_32):.12f}, {float(ratio_128):.12f}.")


if __name__ == "__main__":
    main()

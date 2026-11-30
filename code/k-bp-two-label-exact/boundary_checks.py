"""Check the exact-curvature constructions on the boundary of the parameter square."""

from decimal import Decimal
from itertools import product

from tail_ratio import worst_ratio
from tight_checks import (
    F,
    ONE,
    ZERO,
    make_chain,
    make_complements,
    verify_by_enumeration,
    verify_greedy,
)


def components(state, alpha, epsilon):
    """The two-element construction for supermodular curvature one."""
    count = sum(label != 0 for label in state)
    f = epsilon * (1 + (1 - alpha) * (count - 1)) if count else ZERO
    g = epsilon * (state[0] == 1) + F(state == (2, 1))
    return f, g


def feasible(state):
    return state.count(1) <= 1 and state.count(2) <= 1


def maximal_g_curvature(alpha, epsilon):
    states = tuple(product(range(3), repeat=2))
    scores = {state: components(state, alpha, epsilon) for state in states}
    f_ratios, g_ratios = [], []
    for state in states:
        before_f, before_g = scores[state]
        for element, current in enumerate(state):
            if current != 0:
                continue
            for label in (1, 2):
                singleton = (label, 0) if element == 0 else (0, label)
                after = state[:element] + (label,) + state[element + 1:]
                singleton_f, singleton_g = scores[singleton]
                after_f, after_g = scores[after]
                f_ratios.append((after_f - before_f) / singleton_f)
                if after_g > before_g:
                    g_ratios.append(singleton_g / (after_g - before_g))
    assert 1 - min(f_ratios) == alpha
    assert 1 - min(g_ratios) == ONE

    first_step = [state for state in states if state.count(0) == 1]
    assert max(first_step, key=lambda state: sum(scores[state])) == (1, 0)
    assert all(sum(scores[state]) < sum(scores[(1, 0)]) for state in first_step if state != (1, 0))
    greedy = sum(scores[(1, 2)])
    optimum = max(sum(scores[state]) for state in states if feasible(state))
    assert greedy == (3 - alpha) * epsilon and optimum >= ONE
    assert greedy / optimum <= 3 * epsilon
    return F(greedy, optimum)


def main():
    epsilon = F(1, 1_000)
    cases = (
        ("both modular", make_complements(2, ZERO, ZERO, 2, epsilon, epsilon)),
        ("alpha < beta", make_complements(2, F(1, 5), F(3, 5), 2, epsilon, epsilon)),
        ("alpha = beta", make_complements(2, F(2, 5), F(2, 5), 2, epsilon, epsilon)),
        ("alpha = 1, beta = 0", make_chain(2, ONE, ZERO, 2, 2, epsilon, compact=True)),
        ("alpha = 1, beta > 0", make_chain(2, ONE, F(2, 5), 2, 2, epsilon, compact=True)),
    )
    for name, construction in cases:
        alpha, beta = construction.instance.alpha, construction.instance.beta
        verify_greedy(construction)
        optimum, count = verify_by_enumeration(construction)
        exact_ratio = (1 - beta) / (2 + max(ZERO, alpha - beta))
        assert construction.greedy_value / optimum >= exact_ratio
        decimal_alpha = Decimal(alpha.numerator) / Decimal(alpha.denominator)
        decimal_beta = Decimal(beta.numerator) / Decimal(beta.denominator)
        assert abs(float(worst_ratio(decimal_alpha, decimal_beta)[3]) - float(exact_ratio)) < 1e-15
        print(f"{name}: {count} states, ratio={float(construction.greedy_value / optimum):.10f}")

    for alpha in (ZERO, F(1, 2), ONE):
        ratio = maximal_g_curvature(alpha, epsilon)
        smaller = maximal_g_curvature(alpha, epsilon / 100)
        assert smaller < ratio
        decimal_alpha = Decimal(alpha.numerator) / Decimal(alpha.denominator)
        assert worst_ratio(decimal_alpha, Decimal(1))[3] == 0
        print(f"beta = 1, alpha = {alpha}: ratios {float(ratio):.10f}, {float(smaller):.10f}")


if __name__ == "__main__":
    main()

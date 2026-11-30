"""Verify constructions for greedy assignment with two labels."""

import math

from verify_kbp_greedy import (
    Action,
    Construction,
    F,
    Instance,
    ONE,
    ZERO,
    verify_by_enumeration,
    verify_greedy,
)


def add_private(instance: Instance, action: Action, weight: F) -> None:
    element, label = action
    instance.resources.setdefault(action, {})[(element, label, "private")] = weight


def share(instance: Instance, bad: Action, good: Action, weight: F) -> None:
    resource = (bad[0], good[0], "shared")
    instance.resources.setdefault(bad, {})[resource] = weight
    instance.resources.setdefault(good, {})[resource] = weight


def good_actions(m: int) -> list[Action]:
    return [(i, 2) for i in range(m)] + [(i, 1) for i in range(m, 2 * m)]


def two_stage(m: int, high: int, alpha: F, beta: F, eps: F) -> Construction:
    assert 0 < high < m and 0 < eps < 1
    instance = Instance(2 * m, 2, alpha, beta, (m, m), 2)
    good = good_actions(m)
    targets = good[high:]
    tau = F(high, len(targets))
    delta = alpha * tau
    for i in range(high):
        bad = i, 1
        add_private(instance, bad, 1 - alpha + eps)
        for target in targets:
            share(instance, bad, target, alpha / len(targets))
        instance.good_weights[good[i]] = ONE
    for i in range(high, m):
        add_private(instance, (i, 1), 1 - delta + eps)
    for target in targets:
        add_private(instance, target, (1 - alpha) * tau)
        instance.good_weights[target] = 1 - tau
    stages = [{(i, 1) for i in range(high)}, {(i, 1) for i in range(high, m)}]
    greedy = m * (1 + eps) - (m - high) * delta
    optimum = (2 * m - beta * (high + 1)) / (1 - beta)
    return Construction(instance, stages, (2,) * m + (1,) * m, greedy, optimum)


def staggered(
    m: int, active: int, alpha: F, beta: F, eps: F, *, include_tail: bool = False
) -> Construction:
    assert 0 < active < m and 0 < eps < 1
    remaining = m - active
    tail_count = remaining if include_tail else 0
    instance = Instance(2 * m + tail_count, 2, alpha, beta, (m, m + tail_count), 2)
    good = good_actions(m)
    levels = [ONE]
    stages = []
    for i in range(active):
        stages.append({(i, 1)})
        level = levels[-1]
        targets = good[i + 1 :]
        reduction = alpha * level / len(targets)
        add_private(instance, (i, 1), (1 - alpha) * level + eps)
        for target in targets:
            share(instance, (i, 1), target, reduction)
        levels.append(level - reduction)
    stages.append({(i, 1) for i in range(active, m)})
    tail = set()
    for i in range(active, m):
        bad = i, 1
        if include_tail:
            tail_action = 2 * m + i - active, 2
            tail.add(tail_action)
            add_private(instance, bad, (1 - alpha) * levels[-1] + eps)
            add_private(instance, tail_action, (1 - alpha) * levels[-1])
            share(instance, bad, tail_action, alpha * levels[-1])
        else:
            add_private(instance, bad, levels[-1] + eps)
    if tail:
        stages.append(tail)
    for action in good:
        share_total = sum(instance.resources.get(action, {}).values(), ZERO)
        tau = share_total / alpha
        assert tau < ONE
        add_private(instance, action, (1 - alpha) * tau)
        instance.good_weights[action] = 1 - tau
    active_gain = sum(levels[:-1], ZERO)
    greedy = active_gain + (remaining + (1 - alpha) * tail_count) * levels[-1] + m * eps
    optimum = (2 * m - beta * (active_gain + 1)) / (1 - beta) + tail_count * levels[-1]
    candidate = (2,) * m + (1,) * m + (2,) * tail_count
    return Construction(instance, stages, candidate, greedy, optimum)


def positive_tail(m: int, alpha: F, beta: F, eps: F) -> Construction:
    assert m >= 2 and 0 <= beta < alpha < 1 and 0 < eps < 1
    instance = Instance(3 * m, 2, alpha, beta, (m, 2 * m), 2)
    bad, tail = set(), set()
    for i in range(m):
        bad_action = i, 1
        tail_action = m + i, 2
        bad.add(bad_action)
        tail.add(tail_action)
        share(instance, bad_action, tail_action, alpha)
        add_private(instance, bad_action, 1 - alpha + eps)
        add_private(instance, tail_action, 1 - alpha)
        instance.good_weights[i, 2] = ONE
        instance.good_weights[2 * m + i, 1] = ONE
    greedy = m * (2 - alpha + eps)
    optimum = m + (2 * m - beta) / (1 - beta)
    return Construction(instance, [bad, tail], (2,) * (2 * m) + (1,) * m, greedy, optimum)


def verify_closed_forms() -> None:
    for af, bf in [(F(3, 5), ZERO), (F(3, 5), F(1, 5)), (F(3, 5), F(59, 100))]:
        alpha, beta = float(af), float(bf)
        theta_two = (af - bf) / (2 * af)
        delta = af * theta_two / (2 - theta_two)
        two = (1 - bf) * (1 - delta * (1 - theta_two)) / (2 - bf * theta_two)
        coarse = (1 - bf) / (2 + (af - bf) ** 2 / (3 * af))
        assert two <= coarse < (1 - bf) / 2

        theta_staggered = 1.0 if beta == 0 else float(theta_two)
        m = 200_000
        active = min(m - 1, round(theta_staggered * m))
        level = 1.0
        active_gain = 0.0
        for j in range(1, active + 1):
            active_gain += level / m
            level *= 1 - alpha / (2 * m - j)
        finite_ratio = (1 - beta) * (active_gain + (1 - active / m) * level) / (
            2 - beta * (active_gain + 1 / m)
        )
        x = 1 - theta_staggered / 2
        active_limit = 2 * (1 - x ** (1 + alpha)) / (1 + alpha)
        greedy_limit = active_limit + (1 - theta_staggered) * x**alpha
        staggered_ratio = (1 - beta) * greedy_limit / (2 - beta * active_limit)
        assert math.isclose(finite_ratio, staggered_ratio, rel_tol=0, abs_tol=2e-6)
        assert staggered_ratio < (1 - beta) / 2
        print(
            f"alpha={alpha:g} beta={beta:g} two-stage={float(two):.8f}"
            f" staggered={staggered_ratio:.8f}"
        )


def limit_terms(alpha: float, theta: float) -> tuple[float, float]:
    x = 1 - theta / 2
    supplied = 2 * (1 - x ** (1 + alpha)) / (1 + alpha)
    greedy = supplied + (1 - theta) * x**alpha
    return supplied, greedy


def matching_values(alpha: float, beta: float) -> tuple[float, float, float, float]:
    def numerator_of_derivative(theta: float) -> float:
        supplied, greedy = limit_terms(alpha, theta)
        return alpha * (1 - theta) * (2 - beta * supplied) - beta * (2 - theta) * greedy

    if beta == 0:
        theta = 1.0
    else:
        low, high = 0.0, 1.0
        for _ in range(80):
            theta = (low + high) / 2
            if numerator_of_derivative(theta) > 0:
                low = theta
            else:
                high = theta
        theta = (low + high) / 2
    supplied, greedy = limit_terms(alpha, theta)
    maximum = (2 - beta * supplied) / greedy
    general = 2 + alpha - beta
    tail_factor = (1 - beta) / (1 - alpha)
    effective = general - (general - maximum) / (1 + max(tail_factor - maximum, 0.0))
    return theta, maximum, (1 - beta) / effective, (1 - beta) / maximum


def combined_upper(alpha: float, beta: float) -> tuple[float, float]:
    q = 1 - alpha
    r = 1 - beta

    def parameters(theta: float) -> tuple[float, float]:
        supplied, greedy = limit_terms(alpha, theta)
        frozen = greedy - supplied
        return 2 - beta * supplied + r * frozen, greedy + q * frozen

    def derivative_sign(theta: float) -> float:
        numerator, denominator = parameters(theta)
        k = alpha * (1 - theta) / (2 - theta)
        return (q + (1 + q) * k) * numerator - (1 + r * k) * denominator

    if derivative_sign(1.0) >= 0.0:
        theta = 1.0
    else:
        low, high = 0.0, 1.0
        for _ in range(80):
            theta = (low + high) / 2
            if derivative_sign(theta) > 0:
                low = theta
            else:
                high = theta
        theta = (low + high) / 2
    numerator, denominator = parameters(theta)
    return theta, r * denominator / numerator


def main() -> None:
    eps = F(1, 100)
    examples = [
        ("two-stage modular g", two_stage(3, 1, F(3, 5), ZERO, eps)),
        ("two-stage mixed", two_stage(3, 1, F(3, 5), F(1, 5), eps)),
        ("staggered full, modular g", staggered(4, 3, F(3, 5), ZERO, eps)),
        ("staggered partial, mixed", staggered(4, 2, F(3, 5), F(1, 5), eps)),
        ("positive tail, mixed", positive_tail(2, F(9, 10), F(1, 5), eps)),
        ("staggered with positive tail", staggered(3, 1, F(9, 10), F(1, 5), eps, include_tail=True)),
    ]
    for name, example in examples:
        verify_greedy(example)
        optimum, state_count = verify_by_enumeration(example)
        assert optimum == example.candidate_value
        print(
            f"{name}: {state_count} states, G={example.greedy_value}, OPT={optimum},"
            f" ratio={float(example.greedy_value / optimum):.8f}"
        )
    verify_closed_forms()
    for alpha, beta in [(0.6, 0.2), (0.4, 0.2), (0.9, 0.2)]:
        theta, maximum, lower, upper = matching_values(alpha, beta)
        tail_upper = (1 - beta) * (2 - alpha) / (3 - beta)
        tail_theta, improved_tail = combined_upper(alpha, beta)
        assert improved_tail < tail_upper
        print(
            f"alpha={alpha:g} beta={beta:g} theta*={theta:.10f}"
            f" M*={maximum:.10f} lower={lower:.10f}"
            f" prefix_upper={upper:.10f} tail_upper={tail_upper:.10f}"
            f" combined_upper={improved_tail:.10f} at {tail_theta:.10f}"
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification checks.")
    main()

"""Check the light-weight long-tail construction and the scalar limit equation."""

import math

from tight_checks import Construction, F, Instance, ONE, ZERO, verify_by_enumeration, verify_greedy
from two_tight_checks import add_private, good_actions, limit_terms, matching_values, share


def light_tail(m, active, tail_count, alpha, beta, singleton, eps):
    decoy_count = m + tail_count
    n = 2 * m + tail_count + decoy_count
    instance = Instance(n, 2, alpha, beta, (m, m + tail_count), 2)
    good = good_actions(m)
    tails = [(i, 2) for i in range(2 * m, 2 * m + tail_count)]
    decoys = [(i, 2) for i in range(2 * m + tail_count, n)]
    stages = []
    levels = [ONE]
    for i in range(active):
        bad = (i, 1)
        stages.append({bad})
        level = levels[-1]
        targets = good[i + 1 :]
        reduction = alpha * level / len(targets)
        add_private(instance, bad, (1 - alpha) * level + eps)
        for target in targets:
            share(instance, bad, target, reduction)
        levels.append(level - reduction)
    frozen = levels[-1]
    support = alpha * frozen * (m - active) / tail_count
    floor = (1 - alpha) * singleton
    level = singleton - support
    assert floor <= level < singleton < frozen
    stages.append({(i, 1) for i in range(active, m)})
    for i in range(active, m):
        add_private(instance, (i, 1), (1 - alpha) * frozen + eps)
        for tail in tails:
            share(instance, (i, 1), tail, alpha * frozen / tail_count)
    for action in good:
        common = sum(instance.resources.get(action, {}).values(), ZERO)
        f_singleton = common / alpha
        add_private(instance, action, (1 - alpha) * f_singleton)
        instance.good_weights[action] = 1 - f_singleton

    decoy_gains = {}
    for decoy in decoys:
        gain = level + eps
        decoy_gains[decoy] = gain
        next_level = max(floor, level * (1 - alpha / tail_count))
        shared = tail_count * (level - next_level)
        assert gain < singleton and shared <= alpha * gain
        add_private(instance, decoy, gain - shared)
        for tail in tails:
            share(instance, decoy, tail, level - next_level)
        level = next_level
    for tail in tails:
        add_private(instance, tail, level)
    for gain in sorted(set(decoy_gains.values()), reverse=True):
        stages.append({action for action in decoys if decoy_gains[action] == gain})

    supplied = sum(levels[:-1], ZERO)
    greedy = supplied + (m - active) * frozen + m * eps + sum(decoy_gains.values(), ZERO)
    optimum = (2 * m - beta * (supplied + 1)) / (1 - beta) + tail_count * singleton
    chosen = (2,) * m + (1,) * m + (2,) * tail_count + (0,) * decoy_count
    return Construction(instance, stages, chosen, greedy, optimum)


def phi(alpha, s):
    q = 1 - alpha
    live = min(1.0, max(0.0, math.log(s / q) / alpha))
    return s * -math.expm1(-alpha * live) / alpha + (1 - live) * q


def root_of_increasing(function, left, right):
    for _ in range(70):
        middle = (left + right) / 2
        if function(middle) < 0.0:
            left = middle
        else:
            right = middle
    return (left + right) / 2


def solve_limit(alpha, beta):
    q, r = 1 - alpha, 1 - beta
    front_theta, maximum, _, _ = matching_values(alpha, beta)
    if r / q <= maximum:
        return front_theta, None, maximum, r / maximum

    def parameters(target):
        def psi(s):
            return q + (1 - q / s - q * math.log(s / q)) / alpha

        s = root_of_increasing(lambda s: psi(s) - r / target, q, q * math.exp(alpha))
        constant = target * q / s

        def derivative(theta):
            return beta + target - constant * (1 + alpha * (1 - theta) / (2 - theta))

        if derivative(0.0) >= 0.0:
            theta = 0.0
        elif derivative(1.0) <= 0.0:
            theta = 1.0
        else:
            theta = root_of_increasing(derivative, 0.0, 1.0)
        supplied, first_gain = limit_terms(alpha, theta)
        residual = first_gain - supplied
        slack = 2 - (beta + target) * supplied - constant * residual
        return theta, s, slack

    target = root_of_increasing(lambda target: -parameters(target)[2], maximum, r / q)
    theta, s, slack = parameters(target)
    assert abs(slack) < 1e-12
    return theta, s, target, r / target


def finite_ratio(alpha, beta, theta, s, m, tail_count):
    r, q = 1 - beta, 1 - alpha
    active = min(m - 1, max(1, round(theta * m)))
    level, supplied = 1.0, 0.0
    for j in range(1, active + 1):
        supplied += level
        level *= 1 - alpha / (2 * m - j)
    support = (m - active) * level
    tail_mass = alpha * support / (1 - s)
    singleton = tail_mass / tail_count
    level = singleton * s
    decoys = 0.0
    for _ in range(m + tail_count):
        decoys += level
        level = max(q * singleton, level * (1 - alpha / tail_count))
    greedy = supplied + support + decoys
    optimum_scaled = 2 * m - beta * (supplied + 1) + r * tail_mass
    return r * greedy / optimum_scaled


def main():
    eps = F(1, 1_000)
    examples = [
        ("modular complementarity", light_tail(1, 0, 2, F(9, 10), ZERO, F(3, 4), eps)),
        ("mixed curvature", light_tail(2, 1, 2, F(9, 10), F(1, 5), F(3, 5), eps)),
    ]
    for name, construction in examples:
        verify_greedy(construction)
        optimum, count = verify_by_enumeration(construction)
        assert optimum == construction.candidate_value
        print(
            f"{name}: {count} states; G={construction.greedy_value}; "
            f"OPT={optimum}; ratio={float(construction.greedy_value / optimum):.10f}"
        )

    for alpha, beta in [(0.6, 0.0), (0.7, 0.0), (0.9, 0.0), (0.9, 0.2), (0.6, 0.2)]:
        theta, s, target, ratio = solve_limit(alpha, beta)
        if s is None:
            print(f"alpha={alpha} beta={beta} matches the prefix, ratio={ratio:.12f}")
            continue
        supplied, first_gain = limit_terms(alpha, theta)
        tail_mass = (first_gain - supplied) * alpha / (1 - s)
        formula = (1 - beta) * (first_gain + tail_mass * phi(alpha, s)) / (
            2 - beta * supplied + (1 - beta) * tail_mass
        )
        assert math.isclose(ratio, formula, abs_tol=1e-12)
        upper = finite_ratio(alpha, beta, theta, s, 400, 160_000)
        assert ratio <= upper < ratio + 0.001
        print(
            f"alpha={alpha} beta={beta}, theta={theta:.12f}, s={s:.12f}, "
            f"R={target:.12f}, exact ratio={ratio:.12f}, finite={upper:.12f}"
        )


if __name__ == "__main__":
    main()

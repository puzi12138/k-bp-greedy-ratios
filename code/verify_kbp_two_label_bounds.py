"""Independently verify fixed two-label bounds with exact rational arithmetic."""

from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import prod
from random import Random
from verify_kbp_two_label_examples import matching_values


@dataclass(frozen=True)
class Objective:
    resources: tuple[frozenset[int], ...]
    weights: tuple[Q, ...]
    singleton_g: tuple[Q, ...]
    pair_g: tuple[tuple[int, int, Q], ...] = ()

    @property
    def n(self):
        return len(self.resources) // 2

    @cache
    def components(self, state):
        actions = {2 * e + label - 1 for e, label in enumerate(state[:self.n]) if label}
        covered = frozenset().union(*(self.resources[action] for action in actions))
        f = sum(self.weights[resource] for resource in covered)
        g = sum(self.singleton_g[action] for action in actions)
        g += sum(weight for a, b, weight in self.pair_g if a in actions and b in actions)
        return f, g

    def value(self, state):
        return sum(self.components(state))

    def marginal(self, state, action):
        return self.value(add(state, action)) - self.value(state)


def add(state, action):
    element, label = action
    assert state[element] == 0
    return state[:element] + (label,) + state[element + 1:]


def actions(state):
    return [(e, label) for e, label in enumerate(state) if label]


def curvatures(objective, states):
    n = objective.n
    singletons = {
        action: objective.components(add((0,) * n, action))
        for action in product(range(n), (1, 2))
    }
    alpha = beta = Q(0)
    for state in states:
        f0, g0 = objective.components(state)
        for e, label in singletons:
            if state[e]:
                continue
            f1, g1 = objective.components(add(state, (e, label)))
            f, g = singletons[e, label]
            if f:
                alpha = max(alpha, 1 - Q(f1 - f0, f))
            if g1 > g0:
                beta = max(beta, 1 - Q(g, g1 - g0))
    return alpha, beta


def run_greedy(objective, capacities, favor_high):
    size = max(objective.n, sum(capacities))
    states = [(0,) * size]
    chosen = []
    for _ in range(sum(capacities)):
        state = states[-1]
        candidates = [
            (e, label)
            for e, label in product(range(size), (1, 2))
            if not state[e] and state.count(label) < capacities[label - 1]
        ]
        action = max(
            candidates,
            key=lambda action: (
                objective.marginal(state, action),
                action[0] < objective.n,
                action if favor_high else (-action[0], -action[1]),
            ),
        )
        chosen.append(action)
        states.append(add(state, action))
    return states, chosen


def verify(objective, capacities, best, alpha, beta, favor_high, seen):
    assert 0 <= beta < alpha < 1
    q, r = 1 - alpha, 1 - beta
    c = 1 + alpha - beta
    states, chosen = run_greedy(objective, capacities, favor_high)
    values = [objective.value(state) for state in states]
    gains = [after - before for before, after in zip(values, values[1:])]
    m, full = next(
        (t, label)
        for t, state in enumerate(states[1:], 1)
        for label in (1, 2)
        if state.count(label) == capacities[label - 1]
    )
    other = 3 - full
    d = capacities[other - 1] - states[m].count(other)
    assert d == len(chosen[m:]) and all(label == other for _, label in chosen[m:])
    total = values[-1]
    tail = total - values[m]
    optimum = r * objective.value(best)
    assert optimum <= (c + 1) * total - tail

    residual = [action for action in actions(best) if not states[m][action[0]] and action[1] == other]
    seen["D fills tail" if len(residual) >= d else "D exhausts available"] += 1
    seen["other label started" if states[m].count(other) else "first label only"] += 1
    if m > objective.n or chosen[m - 1][0] >= objective.n:
        seen["dummy first saturation"] += 1
    if tail:
        seen["positive tail"] += 1
    if not beta:
        seen["modular g"] += 1
    else:
        seen["complementarity"] += 1

    for subset in combinations(residual, min(d, len(residual))):
        kept_state = tuple(
            0 if (e, label) in subset else label for e, label in enumerate(best)
        )
        kept_value = r * objective.value(kept_state)
        kept_f = objective.components(kept_state)[0]
        assert optimum - kept_value <= (r / q) * tail
        _, maximum, _, _ = matching_values(float(alpha), float(beta))
        assert float(kept_value) <= maximum * float(values[m]) + 1e-11
        assignments = {
            action: index + 1 for index, action in enumerate(chosen)
            if index >= m and action in subset
        }
        free_steps = (t for t in range(m + 1, len(states)) if chosen[t - 1] not in subset)
        for action in subset:
            if action not in assignments:
                assignments[action] = next(free_steps)
        assert len(set(assignments.values())) == len(subset)
        for action, t in assignments.items():
            assert not states[t - 1][action[0]]
            assert states[t - 1].count(other) < capacities[other - 1]
        for t in range(m):
            unchosen = [action for action in actions(best) if not states[t][action[0]]]
            residual_gain = sum(objective.marginal(states[t], action) for action in unchosen)
            tail_competitors = sum(objective.marginal(states[t], action) for action in subset)
            assert optimum <= c * values[t] + residual_gain
            assert q * tail_competitors <= tail
            assert len(set(unchosen) - set(subset)) <= 2 * m - t
            assert optimum - tail / q <= c * values[t] + (2 * m - t) * gains[t]
            paired_prefix = values[t] + sum(
                objective.marginal(states[t], action)
                for action in unchosen if action not in subset
            )
            penalty = min(alpha * values[t] - beta * kept_f, (alpha - beta) * kept_f)
            assert kept_value <= paired_prefix + penalty
            assert kept_value <= values[t] + (2 * m - t) * gains[t] + penalty

    finite_u = c / (1 - prod(1 - c / u for u in range(m + 1, 2 * m + 1)))
    assert optimum <= finite_u * values[m] + tail / q
    if total:
        lower = first_saturation_ratio(float(alpha), float(beta))
        assert float(total / objective.value(best)) >= lower - 1e-13
    return total, objective.value(best)


def first_saturation_ratio(alpha, beta):
    return matching_values(alpha, beta)[2]


def random_objective(n, rng, interaction):
    private = tuple(Q(rng.randint(1, 5)) for _ in range(2 * n))
    shared = tuple(Q(rng.randint(1, 3)) for _ in range(4))
    covered = tuple(
        frozenset({a} | {2 * n + r for r in range(4) if rng.random() < 0.45})
        for a in range(2 * n)
    )
    singletons = tuple(Q(rng.randint(1, 5)) for _ in range(2 * n))
    pairs = tuple(
        (a, b, Q(1, 8))
        for a, b in combinations(range(2 * n), 2)
        if interaction and a // 2 != b // 2 and rng.random() < 0.35
    )
    return Objective(covered, private + shared, singletons, pairs)


def staggered_full(m, alpha, epsilon):
    n = 2 * m
    covered = [set() for _ in range(2 * n)]
    weights = []
    overlapping = [Q(0)] * n
    goods = [2 * e + (e < m) for e in range(n)]
    g = [Q(0)] * (2 * n)

    def resource(weight, *owners):
        for action in owners:
            covered[action].add(len(weights))
        weights.append(weight)

    level = Q(1)
    total = Q(0)
    for e in range(m):
        resource((1 - alpha) * level + epsilon, 2 * e)
        reduction = alpha * level / (n - e - 1)
        for target in range(e + 1, n):
            resource(reduction, 2 * e, goods[target])
            overlapping[target] += reduction
        total += level + epsilon
        level -= reduction
    for action, loss in zip(goods, overlapping):
        if loss:
            resource((1 - alpha) * loss / alpha, action)
        g[action] = 1 - loss / alpha
        assert g[action] >= 0
    objective = Objective(tuple(map(frozenset, covered)), tuple(weights), tuple(g))
    return objective, total


def optimum_state(objective, capacities, states):
    return max(
        (state for state in states if all(state.count(i) <= capacities[i - 1] for i in (1, 2))),
        key=objective.value,
    )


def threshold():
    with localcontext() as context:
        context.prec = 52
        lo, hi = Decimal(0), Decimal(1)
        ln2 = Decimal(2).ln()
        for _ in range(170):
            mid = (lo + hi) / 2
            if mid * mid * ((1 + mid) * ln2).exp() <= 1:
                lo = mid
            else:
                hi = mid
        root = (lo + hi) / 2
        assert Decimal("0.57862063608110777417649") < root < Decimal("0.57862063608110777417650")
        return root


def main():
    rng = Random(61358)
    seen = Counter()
    checked = 0
    for case in range(90):
        n = rng.randint(2, 5)
        capacities = rng.randint(1, n + 1), rng.randint(1, n + 1)
        objective = random_objective(n, rng, case % 2 == 0)
        states = tuple(product(range(3), repeat=n))
        alpha, beta = curvatures(objective, states)
        if beta >= alpha or alpha == 1:
            continue
        best = optimum_state(objective, capacities, states)
        for favor_high in (False, True):
            verify(objective, capacities, best, alpha, beta, favor_high, seen)
            checked += 1
    assert len(seen) == 8, seen
    print(f"{checked} random-instance greedy runs. Coverage: {dict(sorted(seen.items()))}")
    for alpha in (Q(1, 3), Q(1, 2), Q(3, 5), Q(4, 5)):
        m = 3
        objective, expected_h = staggered_full(m, alpha, Q(1, 1000))
        states = tuple(product(range(3), repeat=2 * m))
        assert curvatures(objective, states) == (alpha, 0)
        best = optimum_state(objective, (m, m), states)
        h, opt = verify(objective, (m, m), best, alpha, Q(0), False, seen)
        assert (h, opt) == (expected_h, 2 * m)
        large = 100_000
        level, gain = 1.0, 0.0
        for e in range(large):
            gain += level / (2 * large)
            level *= 1 - float(alpha) / (2 * large - e - 1)
        limit = (1 - 2**(-1 - float(alpha))) / (1 + float(alpha))
        assert abs(gain - limit) < 2e-6
        print(f"alpha={alpha}, modular g: finite G={h}, OPT={opt}, limit={limit:.10f}")
    print(f"Unique modular threshold alpha*: {threshold():.40f}")
    for alpha, beta in ((.5, 0), (.6, 0), (.6, .2), (.9, .8)):
        print(f"alpha={alpha:g}, beta={beta:g}, fixed-two lower bound={first_saturation_ratio(alpha, beta):.10f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification checks.")
    main()

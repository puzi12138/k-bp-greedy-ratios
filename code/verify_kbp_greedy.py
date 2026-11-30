"""Verify the mixed-curvature greedy constructions with exact arithmetic.

Usage: python code/verify_kbp_greedy.py
"""

from dataclasses import dataclass, field
from fractions import Fraction as F
from itertools import product


ZERO = F(0)
ONE = F(1)
Action = tuple[int, int]
Assignment = tuple[int, ...]


@dataclass
class Instance:
    n: int
    k: int
    alpha: F
    beta: F
    capacities: tuple[int, ...]
    p: int
    resources: dict[Action, dict[tuple[int, int, str], F]] = field(
        default_factory=dict
    )
    good_weights: dict[Action, F] = field(default_factory=dict)
    bad_weights: dict[Action, F] = field(default_factory=dict)
    count_scale: F = ZERO

    def values(self, labels: Assignment) -> tuple[F, F]:
        covered = {}
        weights = []
        modular = ZERO
        count = 0
        for element, label in enumerate(labels):
            if label == 0:
                continue
            count += 1
            action = (element, label)
            covered.update(self.resources.get(action, {}))
            weights.append(self.good_weights.get(action, ZERO))
            modular += self.bad_weights.get(action, ZERO)
        f_value = sum(covered.values(), ZERO)
        if count:
            f_value += self.count_scale * (1 + (1 - self.alpha) * (count - 1))
        g_value = sum(weights, ZERO) - self.beta * max(weights, default=ZERO)
        return f_value, modular + g_value / (1 - self.beta)

    def feasible(self, labels: Assignment) -> bool:
        if self.p == 1:
            return self.n - labels.count(0) <= self.capacities[0]
        return all(
            labels.count(label) <= capacity
            for label, capacity in enumerate(self.capacities, start=1)
        )


@dataclass
class Construction:
    instance: Instance
    stages: list[set[Action]]
    candidate: Assignment
    greedy_value: F
    candidate_value: F


def make_chain(
    p: int,
    alpha: F,
    beta: F,
    m: int,
    length: int,
    epsilon: F,
    *,
    compact: bool = False,
) -> Construction:
    assert alpha > beta and m >= 2 and length >= 2 and epsilon > 0
    assert not compact or (p == 2 and alpha == 1 and length == 2)
    chain_elements = m * length
    row_weights = [(1 - alpha) ** i for i in range(length)]
    if p == 1:
        instance = Instance(chain_elements, 2, alpha, beta, (chain_elements,), p)
    elif compact:
        instance = Instance(3 * m, 2, alpha, beta, (m, 2 * m), p)
    else:
        instance = Instance(
            2 * chain_elements, length + 1, alpha, beta, (m,) * length + (m * length,), p
        )

    stages = [set() for _ in range(1 if compact else length)]
    candidate = [0] * instance.n
    for copy in range(m):
        for i, weight in enumerate(row_weights):
            element = copy * length + i
            bad_label = 1 if p == 1 or compact else i + 1
            good_label = instance.k
            bad = (element, bad_label)
            good = (element, good_label)
            if not compact or i == 0:
                stages[i].add(bad)
                instance.resources[bad] = {
                    (copy, i, "shared"): alpha * weight,
                    (copy, i, "bad private"): (1 - alpha) * weight + epsilon,
                }
            candidate[element] = good_label
            if i == 0:
                instance.good_weights[good] = ONE
            else:
                previous = row_weights[i - 1]
                instance.resources[good] = {
                    (copy, i - 1, "shared"): alpha * previous,
                    (copy, i, "good private"): (1 - alpha) * previous,
                }
            if p == 2 and (not compact or i == 0):
                extra_element = chain_elements + (copy if compact else element)
                extra = (extra_element, bad_label)
                candidate[extra_element] = bad_label
                instance.good_weights[extra] = weight

    total_rows = sum(row_weights, ZERO)
    rewarded_layers = len(stages)
    greedy_value = m * (total_rows + rewarded_layers * epsilon)
    optimal_good_weight = m + (m * total_rows if p == 2 else ZERO)
    candidate_value = (
        m * (total_rows - row_weights[-1])
        + (optimal_good_weight - beta) / (1 - beta)
    )
    return Construction(instance, stages, tuple(candidate), greedy_value, candidate_value)


def make_complements(
    p: int, alpha: F, beta: F, m: int, epsilon: F, eta: F
) -> Construction:
    assert alpha <= beta and m >= 2 and epsilon > 0 and eta > 0
    n = p * m
    instance = Instance(n, 2, alpha, beta, (m,) * p, p, count_scale=eta)
    candidate = [0] * n
    bad = set()
    for i in range(m):
        bad.add((i, 1))
        instance.bad_weights[(i, 1)] = 1 + epsilon
        instance.good_weights[(i, 2)] = ONE
        candidate[i] = 2
        if p == 2:
            instance.good_weights[(m + i, 1)] = ONE
            candidate[m + i] = 1
    f_value = eta * (1 + (1 - alpha) * (n - 1))
    greedy_value = m * (1 + epsilon) + f_value
    candidate_value = (n - beta) / (1 - beta) + f_value
    return Construction(instance, [bad], tuple(candidate), greedy_value, candidate_value)


def verify_greedy(construction: Construction) -> None:
    instance = construction.instance
    groups = [stage.copy() for stage in construction.stages]
    labels = (0,) * instance.n
    value = ZERO
    while True:
        choices = {}
        for element, old_label in enumerate(labels):
            if old_label != 0:
                continue
            for label in range(1, instance.k + 1):
                extension = labels[:element] + (label,) + labels[element + 1 :]
                if instance.feasible(extension):
                    choices[(element, label)] = sum(instance.values(extension), ZERO)
        if not choices:
            break
        best = max(choices.values())
        maximizers = {action for action in choices if choices[action] == best}
        chosen = min(maximizers)
        if groups:
            # Any tie-breaking choice stays inside the current good-for-greedy stage.
            assert best > value
            assert maximizers == groups[0], (
                f"expected {sorted(groups[0])}, found {sorted(maximizers)}"
            )
            groups[0].remove(chosen)
            if not groups[0]:
                groups.pop(0)
        else:
            assert chosen not in instance.good_weights
            assert best - value <= instance.count_scale * (1 - instance.alpha)
        element, label = chosen
        labels = labels[:element] + (label,) + labels[element + 1 :]
        value = best
    assert not groups
    assert value == construction.greedy_value
    assert instance.feasible(construction.candidate)
    assert sum(instance.values(construction.candidate), ZERO) == construction.candidate_value


def verify_by_enumeration(construction: Construction) -> tuple[F, int]:
    instance = construction.instance
    alphabet = instance.k + 1
    states = list(product(range(alphabet), repeat=instance.n))
    scores = [instance.values(state) for state in states]
    strides = [alphabet**i for i in reversed(range(instance.n))]
    q = 1 - instance.alpha
    r = 1 - instance.beta
    singletons = [
        [scores[label * stride] for label in range(1, alphabet)]
        for stride in strides
    ]
    f_minimum_attained = False
    g_minimum_attained = False
    optimum = ZERO
    for index, state in enumerate(states):
        f_base, g_base = scores[index]
        if instance.feasible(state):
            optimum = max(optimum, f_base + g_base)
        for element, present_label in enumerate(state):
            if present_label != 0:
                continue
            for label, (f_singleton, g_singleton) in enumerate(singletons[element], 1):
                f_extended, g_extended = scores[index + label * strides[element]]
                df = f_extended - f_base
                dg = g_extended - g_base
                assert q * f_singleton <= df <= f_singleton
                assert r * dg <= g_singleton <= dg
                if f_singleton > 0 and df == q * f_singleton:
                    f_minimum_attained = True
                if dg > 0 and g_singleton == r * dg:
                    g_minimum_attained = True
    assert f_minimum_attained and g_minimum_attained
    return optimum, len(states)


def theoretical_ratio(p: int, alpha: F, beta: F) -> F:
    return (1 - beta) / (p + max(alpha - beta, ZERO))


def verify_large_closed_forms() -> None:
    epsilon = F(1, 10**7)
    eta = epsilon
    m = 10_000
    length = 60
    for p in (1, 2):
        alpha, beta = F(3, 5), F(1, 5)
        r = 1 - beta
        q = 1 - alpha
        u = (1 - q**length) / alpha
        previous_u = (1 - q ** (length - 1)) / alpha
        h = m * (u + length * epsilon)
        candidate = m * previous_u + (m * (1 + (p - 1) * u) - beta) / r
        ratio_upper = h / candidate
        lower = theoretical_ratio(p, alpha, beta)
        assert lower <= ratio_upper < lower + F(1, 10_000)
        print(f"closed form chain p={p}  lower={float(lower):.8f}  upper={float(ratio_upper):.8f}")

        alpha, beta = F(1, 5), F(3, 5)
        r = 1 - beta
        f_value = eta * (1 + (1 - alpha) * (p * m - 1))
        h = m * (1 + epsilon) + f_value
        candidate = (p * m - beta) / r + f_value
        ratio_upper = h / candidate
        lower = theoretical_ratio(p, alpha, beta)
        assert lower <= ratio_upper < lower + F(1, 10_000)
        print(f"closed form complements p={p}  lower={float(lower):.8f}  upper={float(ratio_upper):.8f}")


def main() -> None:
    epsilon = F(1, 100)
    eta = F(1, 100)
    cases = [
        ("total interior chain", make_chain(1, F(3, 5), F(1, 5), 2, 3, epsilon)),
        ("individual interior chain", make_chain(2, F(3, 5), F(1, 5), 2, 2, epsilon)),
        ("total modular g", make_chain(1, F(2, 5), ZERO, 2, 2, epsilon)),
        ("total maximal f curvature", make_chain(1, ONE, F(2, 5), 2, 2, epsilon)),
        (
            "individual maximal f, two labels",
            make_chain(2, ONE, F(2, 5), 2, 2, epsilon, compact=True),
        ),
        ("total dominant g", make_complements(1, F(1, 5), F(3, 5), 3, epsilon, eta)),
        ("individual dominant g", make_complements(2, F(1, 5), F(3, 5), 3, epsilon, eta)),
        ("individual equal curvatures", make_complements(2, F(2, 5), F(2, 5), 2, epsilon, eta)),
        ("total both modular", make_complements(1, ZERO, ZERO, 2, epsilon, eta)),
        ("individual modular f", make_complements(2, ZERO, F(3, 5), 2, epsilon, eta)),
    ]
    for name, construction in cases:
        verify_greedy(construction)
        optimum, state_count = verify_by_enumeration(construction)
        instance = construction.instance
        lower = theoretical_ratio(instance.p, instance.alpha, instance.beta)
        ratio = construction.greedy_value / optimum
        assert optimum >= construction.candidate_value
        assert ratio >= lower
        assert (1 - instance.beta) * optimum <= (
            instance.p * construction.greedy_value
            + max(instance.alpha - instance.beta, ZERO)
            * greedy_f_value(construction)
        )
        print(
            f"{name}  states={state_count}  curvatures=({instance.alpha},{instance.beta})"
            f"  G={construction.greedy_value}  OPT={optimum}  ratio={float(ratio):.8f}"
        )
    verify_large_closed_forms()


def greedy_f_value(construction: Construction) -> F:
    instance = construction.instance
    if instance.count_scale:
        return instance.count_scale * (1 + (1 - instance.alpha) * (instance.n - 1))
    return construction.greedy_value


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep the exact verification checks enabled.")
    main()

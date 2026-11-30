"""Exact-arithmetic checks for the labeled exchange and relabel certificates."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from typing import Callable


ZERO = F(0)
ONE = F(1)
Action = tuple[int, int]
Assignment = tuple[int, ...]
Scores = dict[Assignment, tuple[F, F]]


def with_label(state: Assignment, action: Action) -> Assignment:
    element, label = action
    return state[:element] + (label,) + state[element + 1 :]


def objective(scores: Scores, state: Assignment) -> F:
    f_value, g_value = scores[state]
    return f_value + g_value


def certificate_greedy(
    scores: Scores, feasible: Callable[[Assignment], bool]
) -> tuple[list[Assignment], list[Action], list[F]]:
    n = len(next(iter(scores)))
    k = max(max(state) for state in scores)
    prefixes = [(0,) * n]
    actions = []
    gains = []
    while True:
        prefix = prefixes[-1]
        choices = []
        for element, current_label in enumerate(prefix):
            if current_label:
                continue
            for label in range(1, k + 1):
                action = element, label
                next_state = with_label(prefix, action)
                if feasible(next_state):
                    value = objective(scores, next_state)
                    choices.append((value, action, next_state))
        if not choices:
            return prefixes, actions, gains
        # max keeps the first item in a tie, so the order follows (element, label).
        best_value, action, next_state = max(choices, key=lambda choice: choice[0])
        actions.append(action)
        gains.append(best_value - objective(scores, prefix))
        prefixes.append(next_state)


def certificate_curvatures(scores: Scores) -> tuple[F, F]:
    n = len(next(iter(scores)))
    k = max(max(state) for state in scores)
    empty = (0,) * n
    assert scores[empty] == (ZERO, ZERO)
    f_min = g_min = ONE
    for state, (f_value, g_value) in scores.items():
        missing = [element for element in range(n) if state[element] == 0]
        for element in missing:
            for label in range(1, k + 1):
                action = element, label
                f_single, g_single = scores[with_label(empty, action)]
                f_extended, g_extended = scores[with_label(state, action)]
                f_gain, g_gain = f_extended - f_value, g_extended - g_value
                assert f_gain >= 0 and g_gain >= 0
                if f_single > 0:
                    f_min = min(f_min, f_gain / f_single)
                if g_gain > 0:
                    g_min = min(g_min, g_single / g_gain)
                for other in missing:
                    if other == element:
                        continue
                    for other_label in range(1, k + 1):
                        bigger = with_label(state, (other, other_label))
                        f_bigger, g_bigger = scores[bigger]
                        f_both, g_both = scores[with_label(bigger, action)]
                        assert f_gain >= f_both - f_bigger
                        assert g_gain <= g_both - g_bigger
    return ONE - f_min, ONE - g_min


def verify_coverage_witness() -> None:
    resources = {
        (0, 1): {"A", "C"},
        (0, 2): {"B"},
        (1, 1): {"A"},
        (1, 2): {"A"},
    }
    weights = {"A": 10, "B": 10, "C": 1}
    scores = {}
    for state in product(range(3), repeat=2):
        selected = [(element, label) for element, label in enumerate(state) if label]
        covered = set().union(*(resources[action] for action in selected))
        scores[state] = F(sum(weights[name] for name in covered)), F(len(selected))
    table = [objective(scores, state) for state in scores]
    assert table == [0, 11, 11, 12, 13, 13, 11, 22, 22]
    assert certificate_curvatures(scores) == (ONE, ZERO)
    prefixes, actions, gains = certificate_greedy(scores, lambda state: True)
    optimum = max(objective(scores, state) for state in scores)
    greedy = objective(scores, prefixes[-1])
    assert actions[0] == (0, 1) and greedy == 13 and optimum == 22
    assert greedy < F(3, 4) * optimum
    gaps = []
    optimal_states = (state for state in scores if objective(scores, state) == optimum)
    for optimal_state in optimal_states:
        per_optimum = []
        for t, prefix in enumerate(prefixes):
            union = tuple(a or b for a, b in zip(prefix, optimal_state))
            exact_matches = [
                j for j, (element, label) in enumerate(actions[:t])
                if optimal_state[element] == label
            ]
            matched = sum((gains[j] for j in exact_matches), ZERO)
            residual = objective(scores, union) - objective(scores, prefix)
            left = optimum - matched - residual
            right = sum(gains[:t], ZERO) - matched
            per_optimum.append(left - right)
        assert per_optimum == [0, 9, 9]
        gaps.append(per_optimum[1])
    print(
        f"coverage witness: all 9 values={[int(value) for value in table]}, "
        f"greedy=13, OPT=22, first-prefix gaps={[int(gap) for gap in gaps]}"
    )


def verify_individual_modular_witness() -> None:
    weights = ((0, 11, 10), (0, 10, 1))
    scores = {}
    for state in product(range(3), repeat=2):
        weight = sum(weights[element][label] for element, label in enumerate(state))
        scores[state] = F(weight), ZERO

    def feasible(state: Assignment) -> bool:
        return state.count(1) <= 1 and state.count(2) <= 1

    prefixes, actions, _ = certificate_greedy(scores, feasible)
    greedy = objective(scores, prefixes[-1])
    optimum = max(objective(scores, state) for state in scores if feasible(state))
    assert actions == [(0, 1), (1, 2)]
    assert certificate_curvatures(scores) == (ZERO, ZERO)
    assert greedy == 12 and optimum == 20
    print("individual modular witness: capacities=(1,1), greedy=12, OPT=20, curvature=0")


@dataclass
class CountKernels:
    f_steps: tuple[tuple[F, ...], ...]
    g_steps: tuple[tuple[F, ...], ...]
    g_bonuses: tuple[tuple[F, ...], ...]

    def scores(self) -> Scores:
        scores = {}
        for state in product(range(len(self.f_steps) + 1), repeat=len(self.g_bonuses)):
            f_value = g_value = ZERO
            label_steps = enumerate(zip(self.f_steps, self.g_steps), 1)
            for label, (f_steps, g_steps) in label_steps:
                count = state.count(label)
                f_value += sum(f_steps[:count], ZERO)
                g_value += sum(g_steps[:count], ZERO)
            bonuses = (
                self.g_bonuses[element][label - 1]
                for element, label in enumerate(state) if label
            )
            g_value += sum(bonuses, ZERO)
            scores[state] = f_value, g_value
        return scores

    def gap(
        self, action: Action, prefix: Assignment, capacity: int, *, restricted: bool = True
    ) -> F:
        element, selected = action
        n = len(prefix)
        previous = n - prefix.count(0) if restricted else 0
        free_elements = n - previous - 1
        chosen_steps = zip(self.f_steps[selected - 1], self.g_steps[selected - 1])
        selected_steps = [f + g for f, g in chosen_steps]
        selected_count = prefix.count(selected) if restricted else 0
        gap = ZERO
        label_steps = enumerate(zip(self.f_steps, self.g_steps), 1)
        for alternative, (f_steps, g_steps) in label_steps:
            if alternative == selected:
                continue
            alternative_count = prefix.count(alternative) if restricted else 0
            bonuses = self.g_bonuses[element]
            bonus_difference = bonuses[alternative - 1] - bonuses[selected - 1]
            prefix_maxima = []
            for f_gain, g_gain in zip(f_steps, g_steps):
                best_to_date = prefix_maxima[-1] if prefix_maxima else ZERO
                prefix_maxima.append(max(best_to_date, f_gain + g_gain))
            for q in range(capacity):
                available = free_elements - max(q - selected_count, 0)
                if available < 0:
                    continue
                p_max = min(capacity - 1 - q, alternative_count + available)
                gap = max(gap, bonus_difference + prefix_maxima[p_max] - selected_steps[q])
        return gap


def exhaustive_certificate_gap(
    scores: Scores, action: Action, prefix: Assignment, capacity: int, *, restricted: bool = True
) -> F:
    element, _ = action
    k = max(max(state) for state in scores)
    gap = ZERO
    for background in scores:
        if background[element] or len(background) - background.count(0) >= capacity:
            continue
        if restricted:
            conflicts = any(a and b and a != b for a, b in zip(prefix, background))
            if conflicts:
                continue
        chosen_value = objective(scores, with_label(background, action))
        alternatives = (
            objective(scores, with_label(background, (element, label)))
            for label in range(1, k + 1)
        )
        gap = max(gap, max(alternatives) - chosen_value)
    return gap


def verify_count_certificate(name: str, model: CountKernels, capacity: int):
    scores = model.scores()
    n = len(model.g_bonuses)

    def feasible(state: Assignment) -> bool:
        return n - state.count(0) <= capacity

    prefixes, actions, gains = certificate_greedy(scores, feasible)
    alpha, beta = certificate_curvatures(scores)
    r = ONE - beta
    b = max(alpha - beta, ZERO)
    terms = ((1 - b / capacity) ** i for i in range(capacity))
    finite_ratio = r / capacity * sum(terms, ZERO)
    original_terms = ((1 - r * alpha / capacity) ** i for i in range(capacity))
    original_ratio = r / capacity * sum(original_terms, ZERO)
    assert finite_ratio >= original_ratio
    greedy = objective(scores, prefixes[-1])
    optimum = max(objective(scores, state) for state in scores if feasible(state))
    gaps = []
    for action, prefix in zip(actions, prefixes):
        gap = model.gap(action, prefix, capacity)
        assert gap == exhaustive_certificate_gap(scores, action, prefix, capacity)
        unrestricted_gap = exhaustive_certificate_gap(
            scores, action, prefix, capacity, restricted=False
        )
        assert model.gap(action, prefix, capacity, restricted=False) == unrestricted_gap
        gaps.append(gap)
    penalty = sum(gaps[:-1], ZERO)
    optimal_states = (
        state for state in scores if feasible(state) and objective(scores, state) == optimum
    )
    for opt in optimal_states:
        relabeled_opt = opt
        for t, prefix in enumerate(prefixes[:-1]):
            if t:
                element, label = actions[t - 1]
                if opt[element]:
                    relabeled_opt = with_label(relabeled_opt, (element, label))
            matched = [j for j, (element, _) in enumerate(actions[:t]) if opt[element]]
            assert all(not a or not label or a == label for a, label in zip(relabeled_opt, prefix))
            relabel_cost = sum((gaps[j] for j in matched), ZERO)
            assert optimum - relabel_cost <= objective(scores, relabeled_opt)
            matched_gains = sum((gains[j] for j in matched), ZERO)
            residual = [
                (element, label) for element, label in enumerate(opt)
                if label and not prefix[element]
            ]
            prefix_value = objective(scores, prefix)
            residual_marginals = sum(
                (objective(scores, with_label(prefix, action)) - prefix_value
                 for action in residual),
                ZERO,
            )
            coefficient_part = matched_gains + b * (sum(gains[:t], ZERO) - matched_gains)
            assert r * objective(scores, relabeled_opt) <= coefficient_part + residual_marginals
            assert residual_marginals <= len(residual) * gains[t]
            assert r * (optimum - penalty) <= coefficient_part + (capacity - len(matched)) * gains[t]
    assert greedy >= finite_ratio * (optimum - penalty)
    print(
        f"{name}: curvatures=({alpha},{beta}), greedy={greedy}, "
        f"OPT={optimum}, E={penalty}, rho={finite_ratio}"
    )
    return alpha, beta, greedy, optimum, penalty, prefixes, actions


def run_certificate_checks() -> None:
    verify_coverage_witness()
    verify_individual_modular_witness()
    f_steps = tuple(tuple(map(F, values)) for values in ((4, 3, 1, 1, 1), (3, 3, 3, 3, 3)))
    g_steps = tuple(tuple(map(F, values)) for values in ((1, 1, 1, 1, 1), (1, 2, 2, 2, 2)))
    for name, a_bonus, b_bonus, expected in (
        ("mixed certificate E=0", F(31, 10), F(4), (F(251, 10), F(26), ZERO)),
        ("mixed certificate E>0", F(1, 10), ONE, (F(161, 10), F(17), F(19, 10))),
    ):
        g_bonuses = ((a_bonus, ZERO),) * 2 + ((ZERO, b_bonus),) * 3
        model = CountKernels(f_steps, g_steps, g_bonuses)
        alpha, beta, greedy, optimum, penalty, _, _ = verify_count_certificate(name, model, 3)
        assert (alpha, beta) == (F(3, 4), F(1, 2))
        assert (greedy, optimum, penalty) == expected

    model = CountKernels(
        ((F(4), F(3), F(3)), (ZERO, ZERO, ZERO)),
        ((ONE, ONE, ONE), (ONE, F(2), F(6))),
        ((ZERO, ZERO),) * 3,
    )
    _, _, _, _, _, prefixes, actions = verify_count_certificate(
        "prefix-compatible backgrounds", model, 3
    )
    assert model.gap(actions[1], prefixes[1], 3) == ZERO
    assert model.gap(actions[1], prefixes[1], 3, restricted=False) == ONE


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep the exact verification checks enabled.")
    run_certificate_checks()

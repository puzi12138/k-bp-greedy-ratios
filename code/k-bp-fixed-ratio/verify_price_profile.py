"""Reproduce two-label price profiles and their finite K-BP instances.

Run with Python 3.10 or later. All profile budgets, resource weights, and
greedy replays use exact fractions. A separate Decimal calculation evaluates
the large-ratio expression for which the companion certificate proves rho >= 85.
"""

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import ceil, floor


@dataclass(frozen=True)
class Row:
    label: int
    mass: F
    price: F
    comparison_label: int = 0
    loss: F = F(0)

    @property
    def common(self):
        return self.label == self.comparison_label


@dataclass(frozen=True)
class Column:
    label: int
    mass: F
    cutoff: int
    loss: F
    source: int | None = None
    common: bool = False

    def weights(self, rows, alpha):
        singleton = self.loss / alpha
        complement = rows[self.cutoff].price - (1 - alpha) * singleton
        return singleton, complement

    def demand(self, rows, alpha, beta, step):
        # In a tied price band, the common row comes after noncommon rows.
        # Its demand can rise from the pre-trigger quote to the full loss.
        if step >= self.cutoff:
            return self.loss
        singleton, complement = self.weights(rows, alpha)
        quote = singleton + (1 - beta if self.common else 1) * complement
        return max(F(0), quote - rows[step].price)


@dataclass(frozen=True)
class TriggerGroup:
    trigger: tuple[int, int]
    clones: tuple[tuple[int, int], ...]
    price: F
    complement: F


def check_profile(rows, independent, alpha, beta):
    """Verify cumulative price constraints and compute the profile objective."""
    assert 0 < alpha <= 1 and 0 <= beta < 1
    assert all(row.mass > 0 and row.price >= 0 for row in rows)
    assert all(left.price >= right.price for left, right in zip(rows, rows[1:]))
    assert all(left.price != right.price or not left.common or right.common for left, right in zip(rows, rows[1:]))
    closing = {label: max(i for i, row in enumerate(rows) if row.label == label) for label in (1, 2)}
    capacity = {label: sum(row.mass for row in rows if row.label == label) for label in (1, 2)}
    columns = [
        Column(row.comparison_label, row.mass, min(i, closing[row.comparison_label]), row.loss, i, row.common)
        for i, row in enumerate(rows)
        if row.comparison_label
    ]
    columns.extend(Column(label, mass, closing[label], loss) for label, mass, loss in independent)
    for label in (1, 2):
        assert sum(column.mass for column in columns if column.label == label) <= capacity[label]
    for column in columns:
        singleton, complement = column.weights(rows, alpha)
        assert singleton >= 0 and complement >= 0

    supply = F(0)
    for i, row in enumerate(rows):
        demand = sum(column.mass * column.demand(rows, alpha, beta, i) for column in columns)
        assert demand <= supply
        if not row.common:
            supply += alpha * row.mass * row.price

    greedy = sum(row.mass * row.price for row in rows)
    assert greedy > 0
    effective_comparison = F(0)
    for column in columns:
        singleton, complement = column.weights(rows, alpha)
        factor = 1 - beta if column.common else 1
        effective_comparison += column.mass * ((1 - beta) * singleton + factor * complement)
    return closing, capacity, columns, greedy, effective_comparison


def verify_rounded_instance(rows, independent, alpha, beta, target_scale, round_capacity):
    """Build resources and replay every step at the literal rounded capacities."""
    closing, capacity, columns, _, _ = check_profile(rows, independent, alpha, beta)
    r = 1 - beta
    # Reserving len(rows) units of scale leaves a slot for each trigger or
    # rounding reserve when both prescribed capacity coefficients are >= 1.
    assert min(capacity.values()) >= 1
    scale = target_scale - len(rows)
    target = {label: round_capacity(target_scale * mass) for label, mass in capacity.items()}
    next_element = 0

    def fresh(label):
        nonlocal next_element
        action = (next_element, label)
        next_element += 1
        return action

    main_rows = [[fresh(row.label) for _ in range(floor(scale * row.mass))] for row in rows]
    assert all(main_rows)
    row_actions = [list(actions) for actions in main_rows]
    triggers = {}
    ordinary = {}
    groups = {}
    group_of = {}
    target_singletons = {}
    comparison = []
    column_actions = []

    for i, row in enumerate(rows):
        if row.common:
            triggers[i] = fresh(row.label)
            row_actions[i].insert(0, triggers[i])
        else:
            if len(row_actions[i]) < ceil(scale * row.mass):
                row_actions[i].append(fresh(row.label))
            for action in row_actions[i]:
                target_singletons[action] = row.price / scale

    for column in columns:
        if column.source is None:
            actions = [fresh(column.label) for _ in range(floor(scale * column.mass))]
        else:
            actions = [(element, column.label) for element, _ in main_rows[column.source]]
        comparison.extend(actions)
        column_actions.append(actions)
        singleton, complement = column.weights(rows, alpha)
        for action in actions:
            target_singletons[action] = singleton / scale
        if column.common:
            source = column.source
            group = TriggerGroup(triggers[source], tuple(actions), rows[source].price / scale, complement / scale)
            groups[source] = group
            group_of.update((action, source) for action in [group.trigger, *group.clones])
        else:
            ordinary.update((action, complement / scale) for action in actions)

    # Allocate each incremental column demand from earlier noncommon rows.
    holdings = {}
    resource_weights = []
    owners = []

    def add_resource(weight, *actions):
        assert weight >= 0
        if weight:
            for action in actions:
                holdings.setdefault(action, []).append(len(resource_weights))
            resource_weights.append(weight)
            owners.append(actions)

    sources = []
    source_price = {}
    unspent = {}
    cursor = 0
    supplied = [F(0)] * len(columns)
    paid_at_same_price = F(0)
    for i, row in enumerate(rows):
        for j, (column, actions) in enumerate(zip(columns, column_actions)):
            demand = column.demand(rows, alpha, beta, i) / scale
            assert demand >= supplied[j]
            for action in actions:
                remaining = demand - supplied[j]
                while remaining > 0:
                    while cursor < len(sources) and not unspent[sources[cursor]]:
                        cursor += 1
                    assert cursor < len(sources)
                    source = sources[cursor]
                    used = min(remaining, unspent[source])
                    add_resource(used, source, action)
                    if column.common and source_price[source] == rows[column.cutoff].price:
                        paid_at_same_price += used
                    remaining -= used
                    unspent[source] -= used
            supplied[j] = demand
        if not row.common and row.price > 0:
            sources.extend(row_actions[i])
            source_price.update((action, row.price) for action in row_actions[i])
            unspent.update((action, alpha * row.price / scale) for action in row_actions[i])

    for action, singleton in target_singletons.items():
        shared = sum(resource_weights[index] for index in holdings.get(action, ()))
        add_resource(singleton - shared, action)

    # Extra independent slots are filled immediately before the label's closing
    # block, at the minimum price up to that point. The closing step is fixed.
    for label in (1, 2):
        count = sum(len(row_actions[i]) for i, row in enumerate(rows) if row.label == label)
        assert count <= target[label]
        padding = [fresh(label) for _ in range(target[label] - count)]
        end = closing[label]
        for action in padding:
            add_resource(rows[end].price / scale, action)
        row_actions[end][:0] = padding

    timeline = [(action, i) for i, actions in enumerate(row_actions) for action in actions]
    assert len(timeline) == sum(target.values())
    assert all(sum(action[1] == label for action in comparison) <= target[label] for label in (1, 2))
    assert len({action[0] for action in comparison}) == len(comparison)

    # Keep the base resource calculation exact and test strict tie breaking
    # with tiny decreasing modular coverage rewards on the specified path.
    bonus = {
        action: F(len(timeline) - i, scale**3 * (len(timeline) + 1))
        for i, (action, _) in enumerate(timeline)
    }
    coverage_curvature = F(0)
    for action, indices in holdings.items():
        neighbors = {owner for index in indices for owner in owners[index] if owner != action}
        assert len({owner[0] for owner in neighbors}) == len(neighbors)
        assert all(owner[0] != action[0] for owner in neighbors)
        loss = sum(resource_weights[index] for index in indices if len(owners[index]) > 1)
        singleton = sum(resource_weights[index] for index in indices) + bonus.get(action, 0)
        coverage_curvature = max(coverage_curvature, loss / singleton)
    assert coverage_curvature == alpha

    def g_marginal(action, active_groups, largest_ordinary):
        if action in group_of:
            group_id = group_of[action]
            group = groups[group_id]
            charge = beta * group.complement
            weight = group.price + charge if action == group.trigger else group.complement
            return weight if group_id in active_groups else weight - charge
        weight = ordinary.get(action, F(0))
        return (weight - beta * max(F(0), weight - largest_ordinary)) / r

    # An arbitrary background only changes whether a trigger group is empty,
    # and the maximum ordinary weight. Compatible trigger/member pairs attain
    # the lower-to-upper curvature ratio r whenever the member weight is positive.
    complement_curvature = F(0)
    for i, group in groups.items():
        for action in [group.trigger, *group.clones]:
            lower = g_marginal(action, set(), F(0))
            upper = g_marginal(action, {i}, F(0))
            if upper:
                complement_curvature = max(complement_curvature, 1 - lower / upper)
    largest = max(ordinary.values(), default=F(0))
    for action, weight in ordinary.items():
        if weight:
            lower = g_marginal(action, set(), F(0))
            upper = g_marginal(action, set(), largest)
            assert 1 - lower / upper <= beta
    assert complement_curvature == beta

    available = [(element, label) for element in range(next_element) for label in (1, 2)]
    covered = set()
    active_groups = set()
    used_elements = set()
    used_slots = {1: 0, 2: 0}
    greedy_value = F(0)
    transitions = []
    for chosen, block in timeline:
        candidates = [
            action for action in available if action[0] not in used_elements and used_slots[action[1]] < target[action[1]]
        ]
        scores = {
            action: sum(resource_weights[index] for index in holdings.get(action, ()) if index not in covered)
            + g_marginal(action, active_groups, F(0))
            for action in candidates
        }
        assert scores[chosen] == rows[block].price / scale == max(scores.values())
        assert scores[chosen] + bonus[chosen] > max(
            (score + bonus.get(action, 0) for action, score in scores.items() if action != chosen), default=F(-1)
        )
        if chosen in group_of:
            group = groups[block]
            if chosen == group.trigger:
                assert block not in active_groups and all(action in scores for action in group.clones)
                before = r * group.complement
                for clone in group.clones:
                    assert g_marginal(clone, active_groups, F(0)) == before
                    assert scores[clone] == group.price - beta * group.complement
                    assert g_marginal(clone, active_groups | {block}, F(0)) == group.complement
                transitions.append((before, group.complement))
                active_groups.add(block)
            else:
                assert block in active_groups
                assert g_marginal(chosen, active_groups, F(0)) == group.complement
        assert chosen not in ordinary
        covered.update(holdings.get(chosen, ()))
        used_elements.add(chosen[0])
        used_slots[chosen[1]] += 1
        greedy_value += scores[chosen] + bonus[chosen]
    assert used_slots == target and len(transitions) == len(groups)

    comparison_resources = [index for action in comparison for index in holdings.get(action, ())]
    assert len(set(comparison_resources)) == len(comparison_resources)
    comparison_bonus = sum(bonus.get(action, 0) for action in comparison)
    comparison_coverage = sum(resource_weights[index] for index in comparison_resources) + comparison_bonus
    deduction = beta * max(ordinary.values(), default=F(0))
    group_value = sum((len(group.clones) - beta) * group.complement for group in groups.values())
    comparison_value = comparison_coverage + (sum(ordinary.values()) - deduction) / r + group_value

    predicted = sum(
        len(actions) * (r if column.common else 1)
        * (rows[column.cutoff].price + (1 if column.common else 1 - beta / alpha) * column.loss) / scale
        for column, actions in zip(columns, column_actions)
    )
    trigger_fees = r * beta * sum(group.complement for group in groups.values())
    assert r * comparison_value == predicted - deduction - trigger_fees + r * comparison_bonus
    return (target[1], target[2]), greedy_value / comparison_value, transitions, paid_at_same_price


def large_ratio_expression(alpha, beta, rho=None):
    """Evaluate the positive-tail scalar expression and its test instance."""
    q, r = 1 - alpha, 1 - beta
    eta = Decimal(0) if rho is None else q / (rho - 1)

    def trial(log_scale):
        decay = (-log_scale).exp()
        psi = q + (1 - decay - q * log_scale) / alpha
        coefficient = r / (psi + eta)
        gap = (beta + coefficient) / (coefficient * decay) - 1
        theta = Decimal(0) if gap >= alpha / 2 else (alpha - 2 * gap) / (alpha - gap)
        base = 1 - theta / 2
        weight = base**alpha
        integral = 2 * (1 - base * weight) / (1 + alpha)
        frozen = (1 - theta) * weight
        slack = 2 - (beta + coefficient) * integral - coefficient * decay * frozen
        return slack, coefficient, integral, frozen

    left, right = Decimal(0), alpha
    assert trial(left)[0] < 0 < trial(right)[0]
    for _ in range(180):
        middle = (left + right) / 2
        if trial(middle)[0] < 0:
            left = middle
        else:
            right = middle
    log_scale = (left + right) / 2
    _, coefficient, integral, frozen = trial(log_scale)
    ratio = r / coefficient
    s = q * log_scale.exp()
    z = alpha * frozen / (1 - s)
    tail = z * (q + (s - q - q * log_scale) / alpha)
    comparison = 2 - beta * integral + r * z
    constructed_ratio = r * (integral + frozen + tail + eta * z) / comparison
    assert abs(constructed_ratio - ratio) < Decimal("1e-39")
    return ratio, r * q * z / comparison


def main():
    rows = [
        Row(1, F(2, 5), F(5), 2),
        Row(2, F(1, 3), F(4), 1, F(1, 2)),
        Row(1, F(3, 5), F(3), 1, F(2)),
        Row(2, F(3, 4), F(2), 2, F(1)),
        Row(2, F(5, 4), F(1)),
    ]
    independent = [(1, F(1, 15), F(1)), (2, F(71, 60), F(1, 4))]
    alpha, beta = F(3, 4), F(1, 4)
    _, capacity, columns, greedy, effective = check_profile(rows, independent, alpha, beta)
    common = [column for column in columns if column.common]
    assert common[0].demand(rows, alpha, beta, 1) == F(5, 12)
    assert capacity == {1: F(1), 2: F(7, 3)} and greedy == F(473, 60)
    print(f"Price profile p=(1, 7/3), alpha={alpha}, beta={beta}, H={greedy}, V={effective}")
    for scale, rounding in ((17, floor), (28, ceil), (61, floor)):
        actual, ratio, transitions, _ = verify_rounded_instance(rows, independent, alpha, beta, scale, rounding)
        changes = ", ".join(f"{before} -> {after}" for before, after in transitions)
        print(f"  Capacity {actual}, trigger marginals [{changes}], greedy/comparison={float(ratio):.9f}")
        assert all(before == (1 - beta) * after < after for before, after in transitions)
    verify_rounded_instance(rows, independent, alpha, F(0), 17, floor)

    tied = [
        rows[0],
        Row(2, F(1, 3), F(3), 1, F(1, 2)),
        Row(1, F(3, 5), F(3), 1, F(5, 2)),
        Row(2, F(3, 4), F(2), 2, F(1, 2)),
        rows[4],
    ]
    tied_independent = [independent[0], (2, F(71, 60), F(1, 10))]
    _, _, tied_columns, _, _ = check_profile(tied, tied_independent, alpha, beta)
    prior_supply = alpha * tied[0].mass * tied[0].price
    before, after = (
        sum(column.mass * column.demand(tied, alpha, beta, i) for column in tied_columns)
        for i in (1, 2)
    )
    assert before <= prior_supply < after
    actual, _, _, paid = verify_rounded_instance(tied, tied_independent, alpha, beta, 61, floor)
    assert paid > 0
    print(f"  Tied price band at capacity {actual}: same-price sharing to common clones = {paid}")
    print("Exact profile, rounding, curvature, comparison and greedy replay checks passed.")

    with localcontext() as context:
        context.prec = 52
        alpha, beta = Decimal("0.9"), Decimal("0.2")
        baseline, leading = large_ratio_expression(alpha, beta)
        assert abs(baseline - Decimal("0.3107488981197365795")) < Decimal("1e-19")
        assert abs(leading - Decimal("0.0204229990099776136")) < Decimal("1e-19")
        print("Large-rho expression for (alpha, beta) = (0.9, 0.2). Certified for rho >= 85.")
        for rho in map(Decimal, (20, 100, 1000)):
            ratio, _ = large_ratio_expression(alpha, beta, rho)
            print(f"  rho={rho}: expression={ratio:.15f}, rho*(expression - limit)={rho * (ratio - baseline):.12f}")


if __name__ == "__main__":
    main()

"""Replay a three-label price profile using exact rational arithmetic."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, floor


@dataclass(frozen=True)
class Block:
    level: int
    label: int
    mass: F
    comparison: int = 0
    loss: F = F(0)

    @property
    def common(self):
        return self.label == self.comparison


@dataclass(frozen=True)
class Column:
    label: int
    mass: F
    deadline: int
    loss: F
    row: int | None
    common: bool = False


def replay(n, beta, third_capacity):
    labels = (1, 2, 3)
    p = (F(1), F(1), third_capacity)
    b = (F(1), F(4, 5), F(3, 5), F(1, 2), F(0))
    alpha = F(3, 4)
    q, r = 1 - alpha, 1 - beta
    first_loss, second_loss = (F(9, 20), F(333, 1300)) if beta else (F(3, 10), F(3, 20))
    blocks = [
        Block(0, 1, F(1, 2)),
        Block(2, 2, F(2, 5), 1, F(1, 5)),
        Block(2, 2, F(1, 10)),
        Block(2, 3, F(1, 4)),
        Block(2, 1, F(1, 2), 1, first_loss),
        Block(2, 2, F(1, 2), 2, second_loss),
        Block(4, 3, third_capacity - F(1, 4)),
    ]
    # Label 1 has a declared cutoff in an empty level after its physical cutoff.
    cutoffs = {1: 3, 2: 2, 3: 4}
    assert all(block.level <= cutoffs[block.label] for block in blocks)
    columns = [
        Column(block.comparison, block.mass, min(block.level, cutoffs[block.comparison]), block.loss, row, block.common)
        for row, block in enumerate(blocks) if block.comparison
    ]
    columns += [
        Column(1, F(1, 10), cutoffs[1], F(0), None),
        Column(2, F(1, 4), cutoffs[2], F(1, 4), None),
        Column(3, F(3, 4), cutoffs[3], F(0), None),
    ]
    target = {label: floor(n * mass) for label, mass in zip(labels, p)}
    for label, mass in zip(labels, p):
        assert sum(block.mass for block in blocks if block.label == label) == mass
        assert sum(col.mass for col in columns if col.label == label) <= mass
    source_budget = [alpha * b[block.level] * block.mass if not block.common else F(0) for block in blocks]
    assert all(0 <= col.loss <= alpha * b[col.deadline] / q for col in columns)

    weights = {}
    unused = [F(0) for _ in blocks]
    supplied = [F(0) for _ in columns]

    def fill(level, end):
        for j, col in enumerate(columns):
            if col.common:
                initial = r * b[col.deadline] + (1 + beta * q / alpha) * col.loss
                demand = col.loss if level > col.deadline or (end and level == col.deadline) else max(F(0), initial - b[level])
            else:
                demand = max(F(0), b[col.deadline] + col.loss - b[min(level, col.deadline)])
            remaining = col.mass * demand - supplied[j]
            assert remaining >= 0
            for row, supply in enumerate(unused):
                if not remaining:
                    break
                share = min(supply, remaining)
                if share:
                    weights[row, j] = weights.get((row, j), F(0)) + share
                    unused[row] -= share
                    remaining -= share
            assert remaining == 0
            supplied[j] = col.mass * demand

    for level in range(len(b)):
        fill(level, end=False)
        for row, block in enumerate(blocks):
            if block.level == level:
                unused[row] = source_budget[row]
        fill(level, end=True)
    assert supplied == [col.mass * col.loss for col in columns]
    same_price_by_column = [
        sum(amount for (row, target), amount in weights.items() if target == j and blocks[row].level == col.deadline)
        for j, col in enumerate(columns) if col.common
    ]
    if beta:
        assert all(same_price_by_column)
        assert sum(amount for (row, j), amount in weights.items() if row == 0) == source_budget[0]
    else:
        assert not any(same_price_by_column)

    count = [floor(n * block.mass) for block in blocks]
    for label in labels:
        rows = [row for row, block in enumerate(blocks) if block.label == label]
        count[rows[-1]] += target[label] - sum(count[row] + blocks[row].common for row in rows)
    assert all(size > 0 for size in count)

    actions = []

    def fresh(label):
        action = (len(actions), label)
        actions.append(action)
        return action

    main = [[fresh(block.label) for _ in range(size)] for block, size in zip(blocks, count)]
    triggers = {row: fresh(block.label) for row, block in enumerate(blocks) if block.common}
    comparators = []
    for col in columns:
        if col.row is None:
            # The extra bounded rounding deliberately exercises feasibility trimming.
            group = [fresh(col.label) for _ in range(ceil(n * col.mass) + 1)]
        else:
            group = [(element, col.label) for element, _ in main[col.row]]
        comparators.append(group)
    witnesses = {fresh(1), fresh(2)}

    holdings = {}
    resources = []

    def resource(amount, *holders):
        assert amount >= 0
        if amount:
            assert len({element for element, _ in holders}) == len(holders)
            for action in holders:
                holdings.setdefault(action, []).append(len(resources))
            resources.append((amount, holders))

    for (row, j), amount in weights.items():
        share = amount / (n * columns[j].mass * count[row])
        for source in main[row]:
            for comparison in comparators[j]:
                resource(share, source, comparison)
    correction = F(0)
    for row, block in enumerate(blocks):
        if block.common:
            continue
        for action in main[row]:
            shared = sum(resources[i][0] for i in holdings.get(action, ()))
            singleton = max(b[block.level] / n, shared / alpha)
            resource(singleton - shared, action)
            correction = max(correction, singleton - b[block.level] / n)
    for col, group in zip(columns, comparators):
        for action in group:
            resource(q * col.loss / (alpha * n), action)

    ordinary = {}
    groups = {}
    group_of = {}
    for col, group in zip(columns, comparators):
        complement = (b[col.deadline] - q * col.loss / alpha) / n
        if col.common:
            trigger = triggers[col.row]
            members = set(group) | {trigger}
            groups[col.row] = trigger, members, b[col.deadline] / n, complement
            group_of.update((action, col.row) for action in members)
        else:
            ordinary.update((action, complement) for action in group)

    scheduled = []
    bonus = {}
    tie_unit = F(1, 100 * n * n)
    jump = correction + 2 * tie_unit
    for row, group in enumerate(main):
        path = [triggers[row], *group] if row in triggers else group
        scheduled.extend((row, action) for action in path)
        for step, action in enumerate(path):
            bonus[action] = (len(blocks) - 1 - row) * jump + tie_unit * F(len(path) - step, len(path))
            resource(bonus[action], action)
    epsilon = min(bonus.values()) / (2 * (1 + 1 / r))
    for action in witnesses:
        resource(q * epsilon, action)
    resource(alpha * epsilon, *witnesses)

    def g_marginal(action, selected):
        if action in witnesses:
            return epsilon / r if selected & witnesses else epsilon
        if action in group_of:
            trigger, members, price, complement = groups[group_of[action]]
            charge = beta * complement
            full = price + charge if action == trigger else complement
            return full if selected & members else full - charge
        weight = ordinary.get(action, F(0))
        if not weight:
            return F(0)
        maximum = max((ordinary.get(old, F(0)) for old in selected), default=F(0))
        return (weight - beta * max(F(0), weight - maximum)) / r

    all_actions = {(element, label) for element, _ in actions for label in labels}
    for action in all_actions:
        held = [resources[i] for i in holdings.get(action, ())]
        singleton = sum(amount for amount, _ in held)
        shared = sum(amount for amount, owners in held if len(owners) > 1)
        assert shared <= alpha * singleton
        # The full action set, also allowing incompatible labels, bounds every legal marginal.
        assert g_marginal(action, set()) >= r * g_marginal(action, all_actions - {action})
        if action in witnesses:
            assert shared == alpha * singleton > 0
            assert g_marginal(action, set()) == r * g_marginal(action, witnesses - {action}) > 0

    def coverage_marginal(action, covered):
        return sum(resources[i][0] for i in holdings.get(action, ()) if i not in covered)

    remaining = dict(target)
    selected = set()
    occupied = set()
    covered = set()
    greedy = F(0)
    closing = []
    independent = {col.label: group for col, group in zip(columns, comparators) if col.row is None}
    for row, action in scheduled:
        label = action[1]
        margins = {
            candidate: coverage_marginal(candidate, covered) + g_marginal(candidate, selected)
            for candidate in all_actions if candidate[0] not in occupied and remaining[candidate[1]] > 0
        }
        assert action in margins and action not in witnesses and action not in ordinary
        assert all(margins[action] > gain for candidate, gain in margins.items() if candidate != action)
        if action in triggers.values():
            _, members, _, complement = groups[row]
            for clone in members - {action}:
                assert g_marginal(clone, selected) == r * complement
                assert g_marginal(clone, selected | {action}) == complement
                assert (r * complement < complement) == (beta > 0)
        if remaining[label] == 1:
            closing.append((label, blocks[row].level))
            assert all(margins[candidate] == b[cutoffs[label]] / n for candidate in independent[label])
        greedy += margins[action]
        occupied.add(action[0])
        selected.add(action)
        covered.update(holdings.get(action, ()))
        remaining[label] -= 1
    assert all(slots == 0 for slots in remaining.values())
    assert closing == [(1, 2), (2, 2), (3, 4)]

    def evaluate(assignment):
        selected = set()
        covered = set()
        value = F(0)
        for action in assignment:
            value += coverage_marginal(action, covered) + g_marginal(action, selected)
            covered.update(holdings.get(action, ()))
            selected.add(action)
        return value

    assert greedy == evaluate([action for _, action in scheduled])
    comparison = [action for group in comparators for action in group]
    assert len({action[0] for action in comparison}) == len(comparison)
    predicted = sum(
        len(group) * (b[col.deadline] + (1 - beta / alpha) * col.loss) / n
        if not col.common else len(group) * r * (b[col.deadline] + col.loss) / n
        for col, group in zip(columns, comparators)
    )
    deductions = beta * (max(ordinary.values()) + r * sum(group[3] for group in groups.values()))
    assert r * evaluate(comparison) == predicted - deductions + r * sum(bonus.get(a, 0) for a in comparison)
    comparison_by_label = {label: [action for action in comparison if action[1] == label] for label in labels}
    feasible = [action for label, group in comparison_by_label.items() for action in group[:target[label]]]
    value = evaluate(feasible)
    assert value > 0 and evaluate(comparison) >= value
    return tuple(target.values()), sum(same_price_by_column), len(comparison) - len(feasible), greedy / value


def main():
    cases = [(17, F(1, 4), F(7, 6)), (31, F(1, 4), F(7, 6)), (60, F(1, 4), F(1)), (23, F(0), F(1))]
    total_trimmed = 0
    for n, beta, p3 in cases:
        capacity, same_price, trimmed, ratio = replay(n, beta, p3)
        total_trimmed += trimmed
        print(f"capacity={capacity}, beta={beta}, same-level common coverage={same_price}, "
              f"trimmed actions={trimmed}, greedy/designated comparison={float(ratio):.10f}")
    assert total_trimmed > 0
    print("Strict replay, cutoff ties, rounding, complement activation and actual curvatures verified.")


if __name__ == "__main__":
    main()

"""Enumerate finite K-BP greedy templates and solve their interval LPs with HiGHS.

The LP formulation is exact; reported optima are floating-point approximations.
Use --compare-full to check the reduction over all compatible active-action states.
"""

import argparse
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def label_sequences(capacities, *, allow_skip):
    """Enumerate labels on the greedy elements, with zero for an unused element."""
    rank = sum(capacities)
    remaining = list(capacities)
    earlier_equal = []
    last_for_capacity = {}
    for index, capacity in enumerate(capacities):
        earlier_equal.append(last_for_capacity.get(capacity))
        last_for_capacity[capacity] = index
    sequence = []

    def visit():
        if len(sequence) == rank:
            yield tuple(sequence)
            return
        if allow_skip:
            sequence.append(0)
            yield from visit()
            sequence.pop()
        for index, left in enumerate(remaining):
            if left == 0:
                continue
            previous = earlier_equal[index]
            # In the greedy sequence, equal-capacity labels first appear in index order.
            if not allow_skip and previous is not None and remaining[previous] == capacities[previous]:
                continue
            remaining[index] -= 1
            sequence.append(index + 1)
            yield from visit()
            sequence.pop()
            remaining[index] += 1

    yield from visit()


def templates(capacities):
    rank = sum(capacities)
    for greedy_labels in label_sequences(capacities, allow_skip=False):
        greedy = tuple(enumerate(greedy_labels))
        for optimum_labels in label_sequences(capacities, allow_skip=True):
            overlap = tuple((element, label) for element, label in enumerate(optimum_labels) if label)
            outside = (
                label
                for label, capacity in enumerate(capacities, 1)
                for _ in range(capacity - optimum_labels.count(label))
            )
            yield greedy, overlap + tuple(enumerate(outside, rank))


def combination(*terms):
    coefficients = {}
    for multiplier, term in terms:
        for column, value in term.items():
            coefficients[column] = coefficients.get(column, 0) + multiplier * value
    return coefficients


class LinearProgram:
    def __init__(self):
        self.width = 0
        self.row_count = 0
        self.rows = []
        self.columns = []
        self.values = []

    def variable(self):
        column = self.width
        self.width += 1
        return column

    def leq_zero(self, coefficients):
        for column, value in coefficients.items():
            if value:
                self.rows.append(self.row_count)
                self.columns.append(column)
                self.values.append(value)
        self.row_count += 1

    def maximize(self, objective, normalization):
        constraints = coo_matrix(
            (self.values, (self.rows, self.columns)), shape=(self.row_count, self.width)
        ).tocsc()
        costs = np.zeros(self.width)
        for column, value in objective.items():
            costs[column] = -value
        equality = np.zeros((1, self.width))
        for column, value in normalization.items():
            equality[0, column] = value
        result = linprog(
            costs, A_ub=constraints, b_ub=np.zeros(self.row_count),
            A_eq=equality, b_eq=[1], bounds=(0, None), method="highs",
        )
        if not result.success:
            raise RuntimeError(result.message)
        return float(-result.fun)


def solve_trace(capacities, greedy, optimum, alpha, beta):
    """Maximize h(O) subject to h(S)=1 in one template's interval LP."""
    rank = len(greedy)
    active = tuple(dict.fromkeys(greedy + optimum))
    optimum_set = set(optimum)
    step_of_element = {action[0]: step for step, action in enumerate(greedy)}
    step_of_action = {action: step for step, action in enumerate(greedy)}
    lp = LinearProgram()

    private = {action: lp.variable() for action in active}
    shared = {action: {} for action in active}
    for step, picked in enumerate(greedy):
        if picked in optimum_set:
            continue
        for action in optimum:
            if step_of_element.get(action[0], rank) > step:
                column = lp.variable()
                shared[picked][action] = column
                shared[action][picked] = column
    for action in active:
        constraint = {column: 1 - alpha for column in shared[action].values()}
        constraint[private[action]] = -alpha
        lp.leq_zero(constraint)

    modular = {action: lp.variable() for action in active}
    external = {action: lp.variable() for action in active if action not in step_of_action}
    intervals = []
    for step, picked in enumerate(greedy):
        # Earlier greedy actions have height zero in this interval.
        row = {
            action: lp.variable() for action in active if step <= step_of_action.get(action, rank)
        }
        height = row[picked]
        for action, column in row.items():
            if action != picked:
                lp.leq_zero({column: 1, height: -1})
        intervals.append(row)
    for action in active:
        row = {interval[action]: 1 for interval in intervals if action in interval}
        if action in external:
            row[external[action]] = 1
        row[modular[action]] = -beta
        lp.leq_zero(row)

    def marginal(action, step, selected):
        result = {private[action]: 1, modular[action]: 1}
        result.update({column: 1 for partner, column in shared[action].items() if partner not in selected})
        result.update({row[action]: -1 for row in intervals[step:] if action in row})
        if action in external:
            result[external[action]] = -1
        return result

    selected = set()
    elements = set()
    filled = [0] * len(capacities)
    for step, picked in enumerate(greedy):
        chosen = marginal(picked, step, selected)
        for candidate in active:
            element, label = candidate
            if candidate == picked or element in elements or filled[label - 1] >= capacities[label - 1]:
                continue
            lp.leq_zero(combination((1, marginal(candidate, step, selected)), (-1, chosen)))
        selected.add(picked)
        elements.add(picked[0])
        filled[picked[1] - 1] += 1

    def value_before_discount(actions):
        result = {private[action]: 1 for action in actions}
        for action in actions:
            result[modular[action]] = 1
            result.update(dict.fromkeys(shared[action].values(), 1))
        return result

    normalization = value_before_discount(greedy)
    normalization.update({intervals[step][picked]: -1 for step, picked in enumerate(greedy)})
    objective = value_before_discount(optimum)
    for row in (*intervals, external):
        maximum = lp.variable()
        for action in optimum:
            if action in row:
                lp.leq_zero({row[action]: 1, maximum: -1})
        objective[maximum] = -1  # The objective sets this upper bound to the actual maximum.

    return lp.maximize(objective, normalization)


def solve_full(capacities, greedy, optimum, alpha, beta):
    """Independent LP with one f and g value per compatible subset of active actions."""
    active = tuple(dict.fromkeys(greedy + optimum))
    bits = {action: 1 << index for index, action in enumerate(active)}
    choices = {}
    for action, bit in bits.items():
        choices.setdefault(action[0], [0]).append(bit)
    element_mask = {element: sum(options) for element, options in choices.items()}
    states = tuple(map(sum, product(*choices.values())))

    lp = LinearProgram()
    f = {state: {lp.variable(): 1} if state else {} for state in states}
    g = {state: {lp.variable(): 1} if state else {} for state in states}
    for state in states:
        available = [(action, bit) for action, bit in bits.items() if not state & element_mask[action[0]]]
        for _, a in available:
            added = state | a
            lp.leq_zero(combination((1 - alpha, f[a]), (1, f[state]), (-1, f[added])))
            lp.leq_zero(combination((1, g[state]), (-1, g[added])))
            lp.leq_zero(combination((1 - beta, g[added]), (beta - 1, g[state]), (-1, g[a])))
        for (action_a, a), (action_b, b) in combinations(available, 2):
            if action_a[0] == action_b[0]:
                continue
            left, right, both = state | a, state | b, state | a | b
            lp.leq_zero(combination((1, f[both]), (1, f[state]), (-1, f[left]), (-1, f[right])))
            lp.leq_zero(combination((-1, g[both]), (-1, g[state]), (1, g[left]), (1, g[right])))

    def value(actions):
        state = sum(bits[action] for action in actions)
        return combination((1, f[state]), (1, g[state]))

    def feasible(actions):
        if len({element for element, _ in actions}) != len(actions):
            return False
        labels = [label for _, label in actions]
        return all(labels.count(label) <= capacity for label, capacity in enumerate(capacities, 1))

    prefix = ()
    for picked in greedy:
        chosen = value(prefix + (picked,))
        for candidate in active:
            alternative = prefix + (candidate,)
            if candidate != picked and feasible(alternative):
                lp.leq_zero(combination((1, value(alternative)), (-1, chosen)))
        prefix += (picked,)

    return lp.maximize(value(optimum), value(greedy))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capacities", type=int, nargs="+", help="positive capacity for each label")
    parser.add_argument("--alpha", type=float, default=0.9, help="upper bound on f curvature")
    parser.add_argument("--beta", type=float, default=0.2, help="upper bound on g curvature")
    parser.add_argument(
        "--compare-full", action="store_true", help="also solve each template in the full function domain"
    )
    args = parser.parse_args()
    capacities = tuple(args.capacities)
    if min(capacities) < 1 or not (0 <= args.alpha < 1 and 0 <= args.beta < 1):
        parser.error("Capacities must be positive and curvatures must lie in [0, 1).")

    best = 0
    best_template = None
    largest_difference = 0
    count = 0
    for greedy, optimum in templates(capacities):
        value = solve_trace(capacities, greedy, optimum, args.alpha, args.beta)
        if args.compare_full:
            full = solve_full(capacities, greedy, optimum, args.alpha, args.beta)
            difference = abs(full - value)
            if difference > 1e-7 * max(1, abs(full), abs(value)):
                raise RuntimeError(f"Template differs: S={greedy}, O={optimum}, interval={value}, full={full}")
            largest_difference = max(largest_difference, difference)
        if value > best:
            best, best_template = value, (greedy, optimum)
        count += 1

    print(f"C={capacities}, alpha={args.alpha:g}, beta={args.beta:g}, {count} interval LPs")
    if args.compare_full:
        print(f"{count} full LP comparisons, maximum absolute difference {largest_difference:.3g}")
    print(f"max h(O) = {best:.12f} for h(S) = 1; worst greedy ratio = {1 / best:.12f}")
    print(f"maximizing S={best_template[0]}, O={best_template[1]}")


if __name__ == "__main__":
    main()

"""Recompute the equal-capacity coefficient and replay finite K-BP witnesses.

Run with Python 3.10 or later. Only the standard library is needed. The
limiting coefficients use Decimal arithmetic. Finite witnesses use exact
fractions and small instances also enumerate all feasible assignments.
"""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import prod


ZERO = Decimal(0)
ONE = Decimal(1)


def first_nonnegative(function, left, right):
    """Bisect an increasing sign function with a bracketed zero."""
    assert function(left) <= 0 <= function(right)
    for _ in range(240):
        middle = (left + right) / 2
        if middle == left or middle == right:
            return middle
        if function(middle) < 0:
            left = middle
        else:
            right = middle
    return (left + right) / 2


def prefix_terms(alpha, theta):
    base = 1 - theta / 2
    weight = base**alpha
    integral = 2 * (1 - base * weight) / (1 + alpha)
    frozen = (1 - theta) * weight
    return integral, frozen


def equal_capacity_limit(alpha, beta):
    """Return the prefix optimizer (if relevant) and the limiting ratio."""
    if beta == 1 or alpha <= beta:
        return None, (1 - beta) / 2

    def derivative_sign(theta):
        # The derivative of this sign function is positive on [0, 1].
        # It simplifies to alpha * (2 - beta * integral) / (2 - theta)**2.
        integral, frozen = prefix_terms(alpha, theta)
        return (
            beta * (integral + frozen)
            - alpha * (1 - theta) / (2 - theta) * (2 - beta * integral)
        )

    theta = ONE if beta == 0 else first_nonnegative(derivative_sign, ZERO, ONE)
    integral, frozen = prefix_terms(alpha, theta)
    return theta, (1 - beta) * (integral + frozen) / (2 - beta * integral)


def unrestricted_positive_tail(alpha, beta):
    """Return the unrestricted ratio and the coefficient of its large-K correction."""
    q, r = 1 - alpha, 1 - beta

    def tail_parameters(log_scale):
        decay = (-log_scale).exp()
        tail_derivative = q + (1 - decay - q * log_scale) / alpha
        denominator = r / tail_derivative
        coefficient = denominator * decay
        gap = (beta + denominator) / coefficient - 1
        theta = ZERO if gap >= alpha / 2 else (alpha - 2 * gap) / (alpha - gap)
        integral, frozen = prefix_terms(alpha, theta)
        slack = 2 - (beta + denominator) * integral - coefficient * frozen
        return slack, denominator, integral, frozen

    log_scale = first_nonnegative(lambda x: tail_parameters(x)[0], ZERO, alpha)
    _, denominator, integral, frozen = tail_parameters(log_scale)
    tail_scale = alpha * frozen / (1 - q * log_scale.exp())
    leading_coefficient = r * q * tail_scale / (2 - beta * integral + r * tail_scale)
    return r / denominator, leading_coefficient


def beta_zero_finite_ratio(capacity, alpha):
    alpha = Fraction(alpha)
    factor = prod(1 - alpha / j for j in range(capacity, 2 * capacity))
    return (1 - factor / 2) / (1 + alpha)


def verify_witness(capacity, shared_steps, alpha, beta, perturbation=Fraction(0)):
    """Construct, score, and replay an exact finite pairwise coverage instance."""
    assert 0 <= shared_steps < capacity and 0 <= beta < 1
    greedy_actions = [(i, 1) for i in range(capacity)]
    element_choices = [(i, 2) for i in range(capacity)]
    label_choices = [(i, 1) for i in range(capacity, 2 * capacity)]
    comparison = element_choices + label_choices
    received = dict.fromkeys(comparison, Fraction(0))
    elements = 2 * capacity + (2 if not shared_steps and alpha else 0)
    actions = [(i, label) for i in range(elements) for label in (1, 2)]
    covers = {action: set() for action in actions}
    resources = []

    def add_resource(weight, *holders):
        assert weight >= 0
        if weight:
            for action in holders:
                covers[action].add(len(resources))
            resources.append((weight, holders))

    price = Fraction(1)
    active_sum = Fraction(0)
    row_sum = Fraction(0)
    for i, action in enumerate(greedy_actions):
        if i < shared_steps:
            living = element_choices[i + 1 :] + label_choices
            share = alpha * price / len(living)
            for other in living:
                add_resource(share, action, other)
                received[other] += share
            row_shared = len(living) * share
            active_sum += price
        else:
            row_shared = Fraction(0)
        row_value = price + (capacity - i) * perturbation
        add_resource(row_value - row_shared, action)
        row_sum += row_value
        if i < shared_steps:
            price -= share

    weights = {}
    for action, shared in received.items():
        singleton = shared / alpha if alpha else Fraction(0)
        add_resource(singleton - shared, action)
        weights[action] = 1 - singleton
        assert weights[action] > 0

    if elements > 2 * capacity:
        first, second = (2 * capacity, 1), (2 * capacity + 1, 1)
        probe = Fraction(1, 100)
        add_resource(alpha * probe, first, second)
        for action in (first, second):
            add_resource((1 - alpha) * probe, action)

    def evaluate(allocation):
        union = set().union(*(covers[action] for action in allocation))
        coverage = sum(resources[index][0] for index in union)
        chosen_weights = [weights.get(action, 0) for action in allocation]
        complementary = (sum(chosen_weights) - beta * max(chosen_weights, default=0)) / (1 - beta)
        return coverage, complementary

    # All other holders of one action's resources form a legal background.
    # Selecting them loses exactly the shared part of that action's singleton.
    losses = [Fraction(0)]
    for action, indices in covers.items():
        singleton = sum(resources[index][0] for index in indices)
        if not singleton:
            continue
        others = {
            holder
            for index in indices
            for holder in resources[index][1]
            if holder != action
        }
        assert len({element for element, _ in others}) == len(others)
        assert all(other[0] != action[0] for other in others)
        shared = sum(resources[index][0] for index in indices if len(resources[index][1]) == 2)
        losses.append(shared / singleton)
    assert max(losses) == alpha
    anchor, target = element_choices[0], label_choices[0]
    upper_marginal = evaluate([anchor, target])[1] - evaluate([anchor])[1]
    assert 1 - evaluate([target])[1] / upper_marginal == beta

    prefix = []
    occupied = set()
    for action in greedy_actions:
        candidates = [candidate for candidate in actions if candidate[0] not in occupied]
        scores = {candidate: sum(evaluate(prefix + [candidate])) for candidate in candidates}
        assert scores[action] == max(scores.values())
        if perturbation:
            assert sum(value == scores[action] for value in scores.values()) == 1
        prefix.append(action)
        occupied.add(action[0])

    # Once label 1 fills, every remaining action on label 2 has zero marginal.
    for element in range(elements):
        if element not in occupied:
            assert sum(evaluate(prefix + [(element, 2)])) == row_sum
    greedy_value = sum(evaluate(prefix + [(i, 2) for i in range(capacity, 2 * capacity)]))
    comparison_value = sum(evaluate(comparison))
    assert greedy_value == row_sum
    assert (1 - beta) * comparison_value == 2 * capacity - beta * (active_sum + 1)

    if elements <= 6:
        true_optimum = max(
            sum(evaluate([(i, label) for i, label in enumerate(labels) if label]))
            for labels in product((0, 1, 2), repeat=elements)
            if labels.count(1) <= capacity and labels.count(2) <= capacity
        )
        assert true_optimum >= comparison_value
        if beta == 0 and shared_steps == capacity - 1:
            certified = beta_zero_finite_ratio(capacity, alpha)
            assert greedy_value / true_optimum >= certified
            if not perturbation:
                assert true_optimum == comparison_value

    return greedy_value / comparison_value


def main():
    with localcontext() as context:
        context.prec = 60
        alpha, beta = Decimal("0.9"), Decimal("0.2")
        theta, equal_limit = equal_capacity_limit(alpha, beta)
        unrestricted, leading_coefficient = unrestricted_positive_tail(alpha, beta)
        endpoint_theta, endpoint_limit = equal_capacity_limit(ONE, ZERO)

        assert abs(theta - Decimal("0.8980758263640266")) < Decimal("1e-15")
        assert abs(equal_limit - Decimal("0.3329875447588832571")) < Decimal("1e-19")
        assert abs(unrestricted - Decimal("0.3107488981197365795")) < Decimal("1e-19")
        assert endpoint_theta == 1 and endpoint_limit == Decimal("0.375")
        assert unrestricted < equal_limit

        print(f"alpha=0.9 beta=0.2: theta={theta:.16f}, equal={equal_limit:.19f}")
        print(f"Unrestricted ratio: {unrestricted:.19f}")
        print(f"Large-K coefficient from the positive-tail parameters: {leading_coefficient:.19f}")
        print(f"alpha=1 beta=0: equal={endpoint_limit:.3f}")

        alpha, beta = Fraction("0.9"), Fraction("0.2")
        for capacity in (2, 3, 8, 16):
            shared_steps = min(capacity - 1, round(theta * capacity))
            perturbation = Fraction(1, 10**9 * capacity**2)
            ratio = verify_witness(capacity, shared_steps, alpha, beta, perturbation)
            print(f"  alpha=0.9 beta=0.2, k={capacity:>2}: greedy/comparison={float(ratio):.12f}")

        for alpha in map(Fraction, ("0", "0.3", "0.9", "1")):
            for capacity in (1, 2, 3, 8, 16):
                ratio = verify_witness(capacity, capacity - 1, alpha, Fraction(0))
                exact = beta_zero_finite_ratio(capacity, alpha)
                assert ratio == exact
                if alpha == 1:
                    assert exact == Fraction(3 * capacity - 1, 8 * capacity - 4)

        print("Exact witness, curvature, greedy, and beta=0 product checks passed.")


if __name__ == "__main__":
    main()

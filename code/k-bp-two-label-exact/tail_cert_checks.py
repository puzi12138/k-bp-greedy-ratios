"""Verify the fixed-two-label prefix, suffix, and variational bounds."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import combinations, product
from math import expm1, log
from random import Random

from tail_ratio import worst_ratio
from two_src_check import (
    actions,
    add,
    curvatures,
    optimum_state,
    random_objective,
    run_greedy,
)


TOLERANCE = Decimal("2e-35")


def decimal(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


def check_le(left, right):
    scale = max(Decimal(1), abs(left), abs(right))
    assert left <= right + TOLERANCE * scale, (left, right)


def assign(size, choices):
    state = (0,) * size
    for action in choices:
        state = add(state, action)
    return state


def extend(state, choices):
    for element, label in choices:
        assert state[element] in (0, label)
        if state[element] == 0:
            state = add(state, (element, label))
    return state


def f_value(objective, state):
    return objective.components(state)[0]


def f_marginal(objective, state, action):
    return f_value(objective, add(state, action)) - f_value(objective, state)


def potential(alpha, time, batch, floor):
    """Evaluate the integral of the maximum of an exponential and its floor."""
    time, batch, floor = map(decimal, (time, batch, floor))
    floor = max(Decimal(0), floor)
    if not time or batch <= floor:
        return time * floor
    active = min(time, (batch / floor).ln() / alpha) if floor else time
    exponential = batch * (1 - (-alpha * active).exp()) / alpha
    return exponential + (time - active) * floor


def verify_prefix(objective, prefixes, chosen, gains, optimum, retained, stripped, m, alpha, beta):
    size = len(prefixes[0])
    stripped_state = assign(size, stripped)
    optimum_value = objective.value(optimum)
    tail_f = f_value(objective, stripped_state)
    retained_f, retained_g = objective.components(retained)
    conditioned_f = f_value(objective, optimum) - tail_f
    g_single = sum(objective.components(assign(size, [o]))[1] for o in stripped)
    r, q = 1 - beta, 1 - alpha
    remaining_value = r * (conditioned_f + retained_g)
    assert 0 <= conditioned_f <= retained_f
    assert r * optimum_value <= remaining_value + r * tail_f + g_single

    def conditional_tail_f(state):
        return f_value(objective, extend(state, stripped)) - f_value(objective, state)

    f_losses = [tail_f - conditional_tail_f(prefix) for prefix in prefixes[:m + 1]]
    assert f_losses[0] == 0
    assert 0 <= f_losses[m] <= alpha * min(tail_f, f_value(objective, prefixes[m]))
    removals_f = removals_g = shared_loss = Q(0)
    for t, (state, pick) in enumerate(zip(prefixes, chosen[:m])):
        element, _ = pick
        f_before, g_before = objective.components(state)
        pending = [o for o in actions(retained) if not state[o[0]]]
        assert len(pending) <= 2 * m - t
        hybrid = extend(state, pending)
        X, Y = removals_f, removals_g
        for o in pending:
            f_after, g_after = objective.components(add(state, o))
            X += f_after - f_before
            Y += g_after - g_before
        assert X + Y <= objective.value(state) + (2 * m - t) * gains[t]
        assert q * conditioned_f <= X
        assert r * retained_g <= Y
        k = f_value(objective, optimum) - retained_f
        assert shared_loss >= max(0, k - conditional_tail_f(state))
        assert retained_f <= X + alpha * f_before - max(0, k - conditional_tail_f(state))
        assert conditioned_f <= X + alpha * f_before - f_losses[t]
        tail_prefix_loss = f_losses[m] - f_losses[t]
        assert 0 <= tail_prefix_loss <= alpha * (f_value(objective, prefixes[m]) - f_before)
        penalty = min(
            alpha * objective.value(state) - beta * conditioned_f,
            alpha * objective.value(prefixes[m]) - f_losses[m] - beta * conditioned_f,
            (alpha - beta) * conditioned_f,
        )
        assert remaining_value <= objective.value(state) + (2 * m - t) * gains[t] + penalty

        old_label = retained[element]
        if old_label:
            f_after, g_after = objective.components(add(state, (element, old_label)))
            assert f_after + g_after - f_before - g_before <= gains[t]
            removals_f += f_after - f_before
            removals_g += g_after - g_before
        if old_label != pick[1]:
            removed = hybrid[:element] + (0,) + hybrid[element + 1:]
            base_gain = f_marginal(objective, removed, pick)
            with_tail_gain = f_marginal(objective, extend(removed, stripped), pick)
            delta = base_gain - with_tail_gain
            assert delta >= 0
            assert with_tail_gain >= q * f_marginal(objective, state, pick)
            shared_loss += delta
    return tail_f, g_single, f_losses[m], remaining_value


def verify_tail(objective, prefixes, chosen, gains, stripped, m, alpha, q, seen):
    size = len(prefixes[0])
    tail_steps = len(chosen) - m
    remaining = set(stripped)
    singletons = {o: objective.components(assign(size, [o])) for o in stripped}

    def records(state):
        batch = f_value(objective, extend(state, remaining)) - f_value(objective, state)
        modular = sum(singletons[o][1] for o in remaining)
        floor = sum(q * singletons[o][0] + singletons[o][1] for o in remaining)
        return batch + modular, floor

    alpha_dec = decimal(alpha)
    start_batch, start_floor = records(prefixes[m])
    matches = 0
    for t in range(m, len(chosen)):
        state, next_state = prefixes[t:t + 2]
        pick, gain = chosen[t], gains[t]
        slots, denominator = len(chosen) - t, tail_steps - matches
        batch, floor = records(state)
        assert len(remaining) <= denominator
        assert 0 <= floor <= batch <= denominator * gain
        matching = pick in remaining
        if matching:
            remaining.remove(pick)
            matches += 1
        next_batch, next_floor = records(next_state)
        if matching:
            step_floor = q * singletons[pick][0] + singletons[pick][1]
            surrogate = f_marginal(objective, state, pick) + singletons[pick][1]
            assert batch - next_batch == surrogate <= gain
            assert floor - next_floor == step_floor <= gain
            seen["matched tail steps"] += 1
        else:
            assert next_floor == floor
            assert 0 <= batch - next_batch <= alpha * gain
            seen["unmatched tail steps"] += 1

        before = potential(alpha_dec, Q(slots, denominator), batch, floor)
        # Check the relaxed transition both at the actual marginal and at the
        # smallest marginal permitted by the current batch value.
        future_count = denominator - int(matching)
        future_time = Q(slots - 1, future_count) if future_count else Q(0)
        for trial in (Q(batch, denominator), gain):
            trial_batch = batch - (trial if matching else alpha * trial)
            trial_floor = floor - trial if matching else floor
            after = potential(alpha_dec, future_time, trial_batch, trial_floor)
            check_le(before, decimal(trial) + after)
        after = potential(alpha_dec, future_time, next_batch, next_floor)
        check_le(before, decimal(gain) + after)

    tail_value = sum(gains[m:], Q(0))
    check_le(potential(alpha_dec, Q(1), start_batch, start_floor), decimal(tail_value))
    return tail_value


def variational_coefficient(alpha, beta, theta, conditional):
    """Compute the two-variable coefficient directly, independently of the scalar solver."""
    base = 1 - theta / 2
    power = base**alpha
    integral = 2 * (1 - base * power) / (1 + alpha)
    frozen = (1 - theta) * power
    prefix = integral + frozen
    if conditional is None:
        return (2 - beta * integral) / prefix
    tail_mass = alpha * frozen / (1 - conditional)
    q = 1 - alpha
    tail = potential(alpha, Q(1), Q(conditional), Q(q))
    return (2 - beta * integral + (1 - beta) * tail_mass) / (prefix + tail_mass * tail)


def verify_coefficient(alpha, beta, seen):
    a, b = decimal(alpha), decimal(beta)
    theta, conditional, coefficient, guarantee = worst_ratio(a, b)
    direct = variational_coefficient(a, b, theta, conditional)
    check_le(direct, coefficient)
    check_le(coefficient, direct)
    if conditional is not None:
        seen["positive-tail coefficient"] += 1
    else:
        seen["prefix-only coefficient"] += 1
    return theta, coefficient, guarantee


def verify_variational_grid(alpha, beta, coefficient):
    a, b, bound = float(alpha), float(beta), float(coefficient)
    q, r = 1 - a, 1 - b
    for i in range(41):
        theta = i / 40
        base = 1 - theta / 2
        integral = 2 * (1 - base ** (1 + a)) / (1 + a)
        frozen = (1 - theta) * base**a
        for j in range(41):
            loss = a * j / 40
            conditional = 1 - loss
            active = min(1, max(0, log(conditional / q) / a))
            tail = conditional * -expm1(-a * active) / a + (1 - active) * q
            tail_mass = a * frozen
            numerator = (2 - b * integral) * loss + r * tail_mass
            denominator = (integral + frozen) * loss + tail_mass * tail
            if denominator:
                assert numerator / denominator <= bound + 2e-11


def verify_trajectory(objective, capacities, optima, alpha, beta, favor_high, coefficient, seen):
    prefixes, chosen = run_greedy(objective, capacities, favor_high)
    values = [objective.value(state) for state in prefixes]
    gains = [after - before for before, after in zip(values, values[1:])]
    m, full = next(
        (t, label)
        for t, state in enumerate(prefixes[1:], 1)
        for label in (1, 2)
        if state.count(label) == capacities[label - 1]
    )
    other = 3 - full
    size = len(prefixes[0])
    available = len(chosen) - m
    for original in optima:
        optimum = original + (0,) * (size - len(original))
        residual = [o for o in actions(optimum) if o[1] == other and not prefixes[m][o[0]]]
        for subset in combinations(residual, min(available, len(residual))):
            retained = assign(size, [o for o in actions(optimum) if o not in subset])
            tail_f, singleton_g, loss, _ = verify_prefix(
                objective, prefixes, chosen, gains, optimum, retained, subset, m, alpha, beta
            )
            tail = verify_tail(objective, prefixes, chosen, gains, subset, m, alpha, 1 - alpha, seen)
            state_potential = potential(
                decimal(alpha), Q(1), tail_f - loss + singleton_g, (1 - alpha) * tail_f + singleton_g
            )
            check_le(state_potential, decimal(tail))
            check_le(decimal((1 - beta) * objective.value(optimum)), coefficient * decimal(values[-1]))
            seen["strip choices"] += 1
            seen["prefix steps"] += m
    seen["greedy trajectories"] += 1


def main():
    rng = Random(61358)
    seen = Counter()
    with localcontext() as context:
        context.prec = 65
        for case in range(60):
            n = rng.randint(2, 5)
            capacities = rng.randint(1, n + 1), rng.randint(1, n + 1)
            objective = random_objective(n, rng, case % 2 == 0)
            states = tuple(product(range(3), repeat=n))
            alpha, beta = curvatures(objective, states)
            if not 0 <= beta < alpha < 1:
                continue
            best = optimum_state(objective, capacities, states)
            optimum = objective.value(best)
            optima = [
                state for state in states
                if all(state.count(i) <= capacities[i - 1] for i in (1, 2))
                and objective.value(state) == optimum
            ]
            _, coefficient, _ = verify_coefficient(alpha, beta, seen)
            for favor_high in (False, True):
                verify_trajectory(
                    objective, capacities, optima, alpha, beta, favor_high, coefficient, seen
                )
            seen["random instances"] += 1

        coefficient_cases = (
            (Q(1, 2), Q(0)),
            (Q(3, 5), Q(0)),
            (Q(7, 10), Q(1, 5)),
            (Q(9, 10), Q(0)),
            (Q(9, 10), Q(1, 5)),
            (Q(99, 100), Q(97, 100)),
        )
        for alpha, beta in coefficient_cases:
            theta, coefficient, guarantee = verify_coefficient(alpha, beta, seen)
            verify_variational_grid(alpha, beta, coefficient)
            print(f"alpha={alpha}, beta={beta}, theta={theta:.10f}, guarantee={guarantee:.12f}")
    assert seen["matched tail steps"] > 0 and seen["unmatched tail steps"] > 0
    assert seen["positive-tail coefficient"] > 0 and seen["prefix-only coefficient"] > 0
    print(dict(sorted(seen.items())))


if __name__ == "__main__":
    main()

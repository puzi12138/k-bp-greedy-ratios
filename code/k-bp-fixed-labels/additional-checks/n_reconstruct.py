"""Reconstruct the stage variational optimum from the fixed-label scalar solution."""

import argparse
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation, localcontext
from itertools import pairwise

from n_exact_ratio import exact_ratio, prefix_terms


ZERO = Decimal(0)
ONE = Decimal(1)
DEFAULT_CASES = (("0.9", "0.2"), ("0.6", "0"), ("0.6", "0.2"))


@dataclass(frozen=True)
class Stage:
    theta: Decimal
    scale: Decimal
    integral: Decimal
    frozen: Decimal
    incoming: Decimal
    outgoing: Decimal


@dataclass(frozen=True)
class Reconstruction:
    stages: tuple[Stage, ...]
    tail_weight: Decimal
    tail_loss: Decimal
    tail_cost: Decimal
    denominator: Decimal
    ratio: Decimal


def reconstruct(alpha: Decimal, beta: Decimal, result) -> Reconstruction:
    """Recover the coefficients of the adjacent-flow extremizer in equation (5)."""
    q, r = 1 - alpha, 1 - beta
    trial = result.trial
    angles = (trial.first_theta, *reversed(trial.intermediate_thetas))
    if any(theta is None for theta in angles):
        raise ArithmeticError("no stage is skipped at the exact root; increase working precision")

    stages = []
    supply = ZERO
    numerator = cost = internal_flow = ZERO
    for index, theta in enumerate(angles):
        integral, frozen = prefix_terms(alpha, theta)
        scale = ONE if index == 0 else q * supply / (alpha * (2 - integral))
        outgoing = alpha * scale * frozen
        stages.append(Stage(theta, scale, integral, frozen, supply, outgoing))
        numerator += scale * (2 - beta * integral)
        cost += scale * (integral + frozen)
        internal_flow += supply
        supply = outgoing

    tail_weight = tail_loss = tail_cost = ZERO
    if trial.tail_s is not None:
        tail_loss = supply
        tail_weight = tail_loss / (1 - trial.tail_s)
        initial = tail_weight - tail_loss
        floor = q * tail_weight
        # Split the tail integral where its exponential reaches the floor.
        crossing = (initial / floor).ln() / alpha
        tail_cost = (initial - floor) / alpha + (1 - crossing) * floor

    numerator += (1 - beta / alpha) * internal_flow + r * tail_weight
    coefficient = numerator / (cost + tail_cost)
    return Reconstruction(tuple(stages), tail_weight, tail_loss, tail_cost, coefficient, r / coefficient)


def verify_case(labels: int, alpha: Decimal, beta: Decimal, digits: int):
    result = exact_ratio(labels, alpha, beta, digits=digits)
    with localcontext() as context:
        context.prec = max(digits + 20, len(result.denominator.as_tuple().digits) + 5)
        rebuilt = reconstruct(alpha, beta, result)
        tolerance = ONE.scaleb(-digits)
        q = 1 - alpha
        if len(rebuilt.stages) != labels - 1:
            raise ArithmeticError("incorrect number of early stages")
        for previous, stage in pairwise(rebuilt.stages):
            capacity = alpha * stage.scale * (2 - stage.integral) / q
            if stage.incoming != previous.outgoing or abs(stage.incoming - capacity) > tolerance:
                raise ArithmeticError("the adjacent flow does not saturate the receiving stage")
        if not 0 <= rebuilt.tail_loss <= alpha * rebuilt.tail_weight + tolerance:
            raise ArithmeticError("the tail violates the coverage budget")
        if result.trial.tail_s is not None:
            if not q < result.trial.tail_s < q * alpha.exp():
                raise ArithmeticError("the exponential must reach the floor within the tail interval")
            if rebuilt.tail_loss != rebuilt.stages[-1].outgoing or rebuilt.tail_cost <= 0:
                raise ArithmeticError("positive tail must use the final stage's full supply")
        if abs(rebuilt.denominator - result.denominator) > tolerance:
            raise ArithmeticError("reconstructed coefficient differs from the scalar solution")
        if abs(rebuilt.ratio - result.ratio) > tolerance:
            raise ArithmeticError("reconstructed ratio differs from the scalar solution")
        return rebuilt, abs(rebuilt.denominator - result.denominator)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", nargs="*", help="optional N alpha beta; defaults to N=2–5 in three curvature pairs")
    parser.add_argument("--digits", type=int, default=40, help="significant digits and check precision")
    args = parser.parse_args()
    try:
        if args.case:
            if len(args.case) != 3:
                parser.error("supply either no positional arguments or N alpha beta")
            pairs = [(int(args.case[0]), Decimal(args.case[1]), Decimal(args.case[2]))]
        else:
            pairs = [(labels, Decimal(alpha), Decimal(beta)) for alpha, beta in DEFAULT_CASES for labels in range(2, 6)]
        max_difference = ZERO
        for labels, alpha, beta in pairs:
            rebuilt, difference = verify_case(labels, alpha, beta, args.digits)
            max_difference = max(max_difference, difference)
            tail = "positive" if rebuilt.tail_weight else "zero"
            print(f"N={labels} alpha={alpha} beta={beta} tail={tail} r/R={rebuilt.ratio:.{args.digits}g}")
    except InvalidOperation:
        parser.error("alpha and beta must be finite decimals")
    except ValueError as error:
        parser.error(str(error))
    print(f"Checked {len(pairs)} reconstructions; maximum absolute difference in R: {max_difference:.3g}")


if __name__ == "__main__":
    main()

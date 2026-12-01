"""Solve the K-BP price variational problem on a supplied finite grid.

Requires NumPy and SciPy. HiGHS estimates the maximum of V/H on the grid.
The program also reconstructs an exactly feasible rational profile from
the returned point. Its rH/V bounds the worst ratio at the specified
capacity proportion from above. Allowing additional prices can improve the witness.

Repeat the cutoff price in --prices to allow a separate level at the same
price after the first label fills. Levels and labels use one-based indexes
in command-line arguments and JSON output.

Use --eta for the uniform geometric grid and a rigorous interval for the
worst ratio along the specified capacity direction. The solver proposes
a primal point and dual multipliers that the program checks rationally.
"""

import argparse
from collections import defaultdict
from dataclasses import dataclass, replace
from fractions import Fraction
import json

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


ZERO = Fraction(0)
ONE = Fraction(1)
LABELS = (1, 2)
DEFAULT_PRICES = tuple(
    map(Fraction, ("1", ".9", ".82", ".74", ".66", ".58", ".5", ".42", ".3", ".2", ".1", "0"))
)


@dataclass(frozen=True)
class Grid:
    alpha: Fraction
    beta: Fraction
    rho: Fraction
    prices: tuple[Fraction, ...]
    first_label: int
    cutoff: int

    @property
    def capacities(self):
        return {1: ONE, 2: self.rho}

    def last_level(self, label):
        return self.cutoff if label == self.first_label else len(self.prices) - 1


@dataclass(frozen=True)
class Row:
    level: int
    label: int
    comparison_label: int


@dataclass(frozen=True)
class Column:
    label: int
    deadline: int
    row: Row | None

    @property
    def common(self):
        return self.row is not None and self.row.label == self.label


@dataclass
class Profile:
    rows: dict
    columns: dict
    greedy_value: Fraction
    effective_comparison: Fraction


@dataclass
class DualCertificate:
    inequality_multipliers: tuple[Fraction, ...]
    equality_multipliers: tuple[Fraction, ...]
    residual_correction: Fraction
    upper_bound: Fraction


def grid_types(grid):
    rows, columns = [], []
    for level in range(len(grid.prices)):
        for label in LABELS:
            if level > grid.last_level(label):
                continue
            rows.append(Row(level, label, 0))
            for compared in LABELS:
                deadline = min(level, grid.last_level(compared))
                if grid.prices[deadline] > 0:
                    row = Row(level, label, compared)
                    rows.append(row)
                    columns.append(Column(compared, deadline, row))
    for label in LABELS:
        deadline = grid.last_level(label)
        if grid.prices[deadline] > 0:
            columns.append(Column(label, deadline, None))
    return rows, columns


def loss_limit(grid, column):
    return grid.alpha * grid.prices[column.deadline] / (1 - grid.alpha)


def affine_demand(grid, column, level, at_end):
    """Return A and B for the unit-mass requirement max(0, A + B * loss)."""
    deadline = column.deadline
    price = grid.prices[deadline]
    if not column.common:
        return price - grid.prices[min(level, deadline)], ONE
    if level > deadline or (level == deadline and at_end):
        return ZERO, ONE
    initial_offset = (1 - grid.beta) * price - grid.prices[level]
    loss_multiplier = ONE + grid.beta * (1 - grid.alpha) / grid.alpha
    return initial_offset, loss_multiplier


def objective_terms(grid, column):
    price = grid.prices[column.deadline]
    if column.common:
        r = 1 - grid.beta
        return r * price, r
    return price, 1 - grid.beta / grid.alpha


def sparse_matrix(constraints, width):
    data, row_ids, column_ids, bounds = [], [], [], []
    for row_id, (terms, bound) in enumerate(constraints):
        bounds.append(float(bound))
        for column_id, coefficient in terms:
            if coefficient:
                data.append(float(coefficient))
                row_ids.append(row_id)
                column_ids.append(column_id)
    matrix = coo_matrix((data, (row_ids, column_ids)), shape=(len(bounds), width)).tocsc()
    return matrix, bounds


def optimize_grid(grid, *, certify=False):
    price_scale = grid.prices[0]
    grid = replace(grid, prices=tuple(price / price_scale for price in grid.prices))
    rows, columns = grid_types(grid)
    objective = [ZERO]
    scale = 0
    capacities = grid.capacities
    loss_limits = {column: loss_limit(grid, column) for column in columns}
    if certify and grid.prices[-1] <= 0:
        raise ValueError("dual certification requires a positive minimum price")
    scale_bound = ONE / (sum(capacities.values()) * grid.prices[-1]) if certify else None
    variable_bounds = [scale_bound]

    def variable(coefficient=ZERO, upper_bound=None):
        index = len(objective)
        objective.append(-coefficient)
        variable_bounds.append(upper_bound)
        return index

    row_mass = {}
    for row in rows:
        bound = min(capacities[row.label] * scale_bound, ONE / grid.prices[row.level]) if certify else None
        row_mass[row] = variable(upper_bound=bound)
    slot_columns = {}
    for column in columns:
        value_mass, value_loss = objective_terms(grid, column)
        if column.row is None:
            bound = capacities[column.label] * scale_bound if certify else None
            mass = variable(value_mass, bound)
        else:
            mass = row_mass[column.row]
            objective[mass] = -value_mass
        # The final budget contains every loss and all supply is at most alpha.
        bound = min(loss_limits[column] * variable_bounds[mass], grid.alpha) if certify else None
        slot_columns[column] = mass, variable(value_loss, bound)

    equalities, inequalities = [], []
    for label, capacity in capacities.items():
        equalities.append(
            ([(row_mass[row], ONE) for row in rows if row.label == label] + [(scale, -capacity)], ZERO)
        )
        inequalities.append(
            ([(slot_columns[col][0], ONE) for col in columns if col.label == label] + [(scale, -capacity)], ZERO)
        )
    equalities.append(([(row_mass[row], grid.prices[row.level]) for row in rows], ONE))

    for column, (mass, total_loss) in slot_columns.items():
        inequalities.append(([(total_loss, ONE), (mass, -loss_limits[column])], ZERO))

    noncommon_supply = [
        (row.level, row_mass[row], -grid.alpha * grid.prices[row.level])
        for row in rows
        if row.comparison_label != row.label
    ]
    for level in range(len(grid.prices)):
        for at_end in (False, True):
            supply_cutoff = level + 1 if at_end else level
            budget = [
                (mass, supply) for row_level, mass, supply in noncommon_supply if row_level < supply_cutoff
            ]
            for column, (mass, total_loss) in slot_columns.items():
                intercept, slope = affine_demand(grid, column, level, at_end)
                if intercept == 0:
                    budget.append((total_loss, slope))
                elif intercept + slope * loss_limits[column] > 0:
                    demand = variable(upper_bound=grid.alpha)
                    inequalities.append(([(mass, intercept), (total_loss, slope), (demand, -ONE)], ZERO))
                    budget.append((demand, ONE))
            inequalities.append((budget, ZERO))

    width = len(objective)
    lhs_ub, rhs_ub = sparse_matrix(inequalities, width)
    lhs_eq, rhs_eq = sparse_matrix(equalities, width)
    result = linprog(
        np.asarray(objective, dtype=float),
        A_ub=lhs_ub,
        b_ub=rhs_ub,
        A_eq=lhs_eq,
        b_eq=rhs_eq,
        bounds=(0, None),
        method="highs",
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    if not result.success:
        raise RuntimeError(f"HiGHS could not solve the grid ({result.message})")

    values = [rational_value(value) for value in result.x]
    if values[scale] == 0:
        values[scale] = Fraction(str(result.x[scale]))
    raw_rows = {row: values[index] / values[scale] for row, index in row_mass.items()}
    raw_columns = {
        col: (
            values[mass] / values[scale],
            price_scale * values[loss] / values[mass] if values[mass] else ZERO,
        )
        for col, (mass, loss) in slot_columns.items()
    }
    solution = (-result.fun, raw_rows, raw_columns)
    if certify:
        certificate = exact_dual_upper_bound(result, objective, inequalities, equalities, variable_bounds)
        return (*solution, certificate)
    return solution


def rational_approximation(value):
    exact = Fraction(str(value))
    simple = exact.limit_denominator(10**6)
    if abs(simple - exact) <= Fraction("1e-13") * max(ONE, abs(exact)):
        return simple
    return exact


def rational_value(value):
    return max(ZERO, rational_approximation(value))


def exact_dual_upper_bound(result, objective, inequalities, equalities, variable_bounds):
    """Certify max c*x with inequalities A*x <= b and equalities E*x = d.

    HiGHS minimizes -c*x, so negate its multipliers and clip inequality
    multipliers to nonnegative values. For any x in [0, U], each positive
    residual of c - A.T*y - E.T*z contributes at most residual*U.
    """
    inequality_multipliers = tuple(rational_value(-value) for value in result.ineqlin.marginals)
    equality_multipliers = tuple(rational_approximation(-value) for value in result.eqlin.marginals)
    residuals = [-coefficient for coefficient in objective]
    base = ZERO
    for constraints, multipliers in (
        (inequalities, inequality_multipliers),
        (equalities, equality_multipliers),
    ):
        for (terms, bound), multiplier in zip(constraints, multipliers, strict=True):
            if not multiplier:
                continue
            base += multiplier * bound
            for column, coefficient in terms:
                residuals[column] -= multiplier * coefficient
    correction = sum(
        residual * bound for residual, bound in zip(residuals, variable_bounds, strict=True) if residual > 0
    )
    return DualCertificate(inequality_multipliers, equality_multipliers, correction, base + correction)


def supplies(grid, rows):
    additions = [ZERO] * len(grid.prices)
    for row, mass in rows.items():
        if row.comparison_label != row.label:
            additions[row.level] += grid.alpha * grid.prices[row.level] * mass
    cumulative = ZERO
    for level, addition in enumerate(additions):
        yield level, False, cumulative
        cumulative += addition
        yield level, True, cumulative


def total_demand(grid, columns, level, at_end):
    demand = ZERO
    for column, (mass, loss) in columns.items():
        intercept, slope = affine_demand(grid, column, level, at_end)
        demand += mass * max(ZERO, intercept + slope * loss)
    return demand


def rational_witness(grid, raw_rows, raw_columns):
    """Restore exact capacities and cover every cumulative requirement."""
    factor = {
        label: capacity / sum(mass for row, mass in raw_rows.items() if row.label == label)
        for label, capacity in grid.capacities.items()
    }
    rows = {row: mass * factor[row.label] for row, mass in raw_rows.items()}
    compared_by_label = defaultdict(Fraction)
    for column, (mass, _) in raw_columns.items():
        compared_by_label[column.label] += rows[column.row] if column.row is not None else mass
    comparison_factor = {
        label: min(ONE, capacity / compared_by_label[label]) if compared_by_label[label] else ONE
        for label, capacity in grid.capacities.items()
    }
    columns = {}
    for column, (raw_mass, loss) in raw_columns.items():
        row = column.row
        old_mass = rows[row] if row is not None else raw_mass
        mass = old_mass * comparison_factor[column.label]
        if row is not None:
            rows[row] = mass
            rows[Row(row.level, row.label, 0)] += old_mass - mass
        if mass:
            columns[column] = mass, min(loss, loss_limit(grid, column))

    budgets = list(supplies(grid, rows))
    for level, at_end, supply in budgets:
        if supply == 0:
            # A positive requirement with no supply must be repaired locally.
            for column, (mass, loss) in columns.items():
                intercept, slope = affine_demand(grid, column, level, at_end)
                columns[column] = mass, min(loss, -intercept / slope)
    loss_scale = ONE
    for level, at_end, supply in budgets:
        required = total_demand(grid, columns, level, at_end)
        if required > supply:
            loss_scale = min(loss_scale, supply / required)
    # Each requirement is convex in the loss and equals zero at zero loss.
    columns = {column: (mass, loss * loss_scale) for column, (mass, loss) in columns.items()}

    return check_witness(grid, rows, columns)


def check_witness(grid, rows, columns):
    allowed_rows, allowed_columns = map(set, grid_types(grid))
    if any(row not in allowed_rows or mass < 0 for row, mass in rows.items()):
        raise ValueError("invalid greedy row")
    if any(col not in allowed_columns or mass < 0 for col, (mass, _) in columns.items()):
        raise ValueError("invalid comparison column")
    corresponding_rows = {col.row for col in columns if col.row is not None}
    if any(row.comparison_label and mass and row not in corresponding_rows for row, mass in rows.items()):
        raise ValueError("missing same-element comparison column")
    for label, capacity in grid.capacities.items():
        if sum(mass for row, mass in rows.items() if row.label == label) != capacity:
            raise ValueError("incorrect greedy mass")
        if sum(mass for col, (mass, _) in columns.items() if col.label == label) > capacity:
            raise ValueError("comparison capacity exceeded")
    for column, (mass, loss) in columns.items():
        if not 0 <= loss <= loss_limit(grid, column):
            raise ValueError("comparison loss outside its curvature bound")
        if column.row is not None and rows[column.row] != mass:
            raise ValueError("the shared element mass differs in the two solutions")
    for level, at_end, supply in supplies(grid, rows):
        if total_demand(grid, columns, level, at_end) > supply:
            raise ValueError("the comparison demand exceeds the available budget")

    greedy_value = sum(mass * grid.prices[row.level] for row, mass in rows.items())
    effective_comparison = ZERO
    for column, (mass, loss) in columns.items():
        value_mass, value_loss = objective_terms(grid, column)
        effective_comparison += mass * (value_mass + loss * value_loss)
    if greedy_value <= 0 or effective_comparison <= 0:
        raise ValueError("the witness must have positive values")
    return Profile(rows, columns, greedy_value, effective_comparison)


def witness_json(grid, coefficient, profile):
    rows = [
        {
            "level": row.level + 1,
            "label": row.label,
            "comparison_label": row.comparison_label,
            "mass": str(mass),
        }
        for row, mass in profile.rows.items()
        if mass
    ]
    columns = [
        {
            "label": column.label,
            "deadline": column.deadline + 1,
            "row_level": column.row.level + 1 if column.row is not None else None,
            "row_label": column.row.label if column.row is not None else None,
            "mass": str(mass),
            "loss_per_unit": str(loss),
        }
        for column, (mass, loss) in profile.columns.items()
    ]
    return {
        "alpha": str(grid.alpha),
        "beta": str(grid.beta),
        "rho": str(grid.rho),
        "prices": [str(price) for price in grid.prices],
        "first_label": grid.first_label,
        "cutoff": grid.cutoff + 1,
        "grid_coefficient_highs": coefficient,
        "greedy_value": str(profile.greedy_value),
        "effective_comparison_value": str(profile.effective_comparison),
        "witness_upper_bound": str((1 - grid.beta) * profile.greedy_value / profile.effective_comparison),
        "rows": rows,
        "columns": columns,
    }


def geometric_prices(alpha, beta, eta):
    universal_upper = 2 + alpha - beta
    target = (1 - beta + universal_upper) / ((1 - alpha) * eta)
    prices = [eta]
    while prices[-1] < target:
        prices.append(prices[-1] * (1 + eta))
    return tuple(reversed(prices))


def geometric_grids(alpha, beta, rho, prices):
    for label in LABELS:
        for cutoff in range(len(prices)):
            split = prices[: cutoff + 1] + prices[cutoff:]
            yield Grid(alpha, beta, rho, split, label, cutoff)


def outward_decimal(value, *, upper):
    """Return a decimal rational rounded in the indicated safe direction."""
    places = 15
    scale = 10**places
    scaled, remainder = divmod(scale * value.numerator, value.denominator)
    if upper and remainder:
        scaled += 1
    sign = "-" if scaled < 0 else ""
    whole, fractional = divmod(abs(scaled), scale)
    return f"{sign}{whole}.{fractional:0{places}d}"


def dual_certificate_json(grid, certificate):
    return {
        "first_label": grid.first_label,
        "cutoff": grid.cutoff + 1,
        "nonzero_inequality_multipliers": [
            [index, str(value)] for index, value in enumerate(certificate.inequality_multipliers, 1) if value
        ],
        "equality_multipliers": [str(value) for value in certificate.equality_multipliers],
        "residual_correction_upper_decimal": outward_decimal(certificate.residual_correction, upper=True),
        "coefficient_upper_decimal": outward_decimal(certificate.upper_bound, upper=True),
    }


def solve_geometric_grid(alpha, beta, rho, eta, *, primal, dual):
    prices = geometric_prices(alpha, beta, eta)
    universal_upper = 2 + alpha - beta
    truncation_factor = (1 + 2 * eta) * (1 + (2 + rho) * eta)
    grid_upper = ZERO
    best = None
    certificates = []
    for grid in geometric_grids(alpha, beta, rho, prices):
        coefficient, rows, columns, certificate = optimize_grid(grid, certify=True)
        grid_upper = max(grid_upper, certificate.upper_bound)
        if best is None or coefficient > best[0]:
            best = coefficient, grid, rows, columns
        if dual:
            certificates.append(dual_certificate_json(grid, certificate))
    coefficient, grid, rows, columns = best
    profile = rational_witness(grid, rows, columns)
    grid_lower = profile.effective_comparison / profile.greedy_value
    grid_upper = min(grid_upper, universal_upper)
    if grid_lower > grid_upper:
        raise RuntimeError("the checked primal lies above the certified grid upper bound")

    r = 1 - beta
    full_lower = max(Fraction(2), grid_lower)
    full_upper = min(universal_upper, truncation_factor * grid_upper)
    grid_interval = [outward_decimal(grid_lower, upper=False), outward_decimal(grid_upper, upper=True)]
    ratio_interval = [outward_decimal(r / full_upper, upper=False), outward_decimal(r / full_lower, upper=True)]
    if primal or dual:
        output = witness_json(grid, coefficient, profile)
        output["geometric_grid"] = {
            "eta": str(eta),
            "levels_before_cutoff_split": len(prices),
            "cutoff_branches": 2 * len(prices),
            "truncation_factor": str(truncation_factor),
            "certified_grid_coefficient_interval": grid_interval,
            "certified_capacity_direction_ratio_interval": ratio_interval,
        }
        if dual:
            output["geometric_grid"]["dual_certificates"] = certificates
        print(json.dumps(output, indent=2))
    else:
        print(f"alpha={alpha} beta={beta} rho={rho} eta={eta}")
        print(f"geometric levels={len(prices)} cutoff branches={2 * len(prices)}")
        print(f"grid maximum V/H (HiGHS) = {coefficient:.12f}")
        print(f"certified grid coefficient interval = [{grid_interval[0]}, {grid_interval[1]}]")
        print(f"uniform truncation factor = {truncation_factor}")
        print(f"certified worst ratio interval = [{ratio_interval[0]}, {ratio_interval[1]}]")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alpha", type=Fraction, default=Fraction(".9"))
    parser.add_argument("--beta", type=Fraction, default=Fraction(".2"))
    parser.add_argument("--rho", type=Fraction, default=Fraction(2))
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--prices", nargs="+", type=Fraction, default=DEFAULT_PRICES)
    modes.add_argument("--eta", type=Fraction, help="uniform geometric grid with a certified ratio interval")
    parser.add_argument("--first-label", choices=("1", "2", "both"), default="both")
    parser.add_argument("--cutoff", type=int, help="one-based cutoff level, with all levels searched by default")
    parser.add_argument("--primal", action="store_true", help="print the checked rational profile as JSON")
    parser.add_argument("--dual", action="store_true", help="include all rational dual certificates in --eta JSON")
    args = parser.parse_args()
    if not 0 <= args.beta < args.alpha < 1 or args.rho <= 1:
        parser.error("require 0 <= beta < alpha < 1 and rho > 1")
    if args.eta is not None:
        if not 0 < args.eta < Fraction(1, 2):
            parser.error("require 0 < eta < 1/2")
        if args.cutoff is not None or args.first_label != "both":
            parser.error("--eta checks every cutoff and both labels")
        solve_geometric_grid(args.alpha, args.beta, args.rho, args.eta, primal=args.primal, dual=args.dual)
        return
    if args.dual:
        parser.error("--dual requires --eta")
    prices = tuple(args.prices)
    if prices[0] <= 0 or prices[-1] < 0 or any(a < b for a, b in zip(prices, prices[1:])):
        parser.error("prices must be nonincreasing and nonnegative with a positive first level")
    if args.cutoff is not None and not 1 <= args.cutoff <= len(prices):
        parser.error("cutoff must be a level on the given grid")

    first_labels = LABELS if args.first_label == "both" else (int(args.first_label),)
    cutoffs = range(len(prices)) if args.cutoff is None else (args.cutoff - 1,)
    best = None
    for label in first_labels:
        for cutoff in cutoffs:
            grid = Grid(args.alpha, args.beta, args.rho, prices, label, cutoff)
            coefficient, rows, columns = optimize_grid(grid)
            if best is None or coefficient > best[0]:
                best = coefficient, grid, rows, columns
    coefficient, grid, rows, columns = best
    profile = rational_witness(grid, rows, columns)

    if args.primal:
        print(json.dumps(witness_json(grid, coefficient, profile), indent=2))
    else:
        witness = (1 - grid.beta) * profile.greedy_value / profile.effective_comparison
        print(f"alpha={float(grid.alpha):g} beta={float(grid.beta):g} rho={float(grid.rho):g}")
        print(f"levels={len(prices)} first_label={grid.first_label} cutoff={grid.cutoff + 1}")
        print(f"grid maximum V/H (HiGHS) = {coefficient:.12f}")
        print(f"rational witness upper bound on the worst ratio = {float(witness):.12f}")


if __name__ == "__main__":
    main()

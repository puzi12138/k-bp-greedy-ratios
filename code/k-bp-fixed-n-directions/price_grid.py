"""Certify finite K-BP price-grid programs at a fixed capacity direction.

Requires NumPy and SciPy. HiGHS supplies candidate primal and dual points.
The reported intervals are checked using exact fractions. Labels and
deadline levels in the command line and JSON output are one-based.
Use --verify to check JSON certificates using only the standard library.
"""

import argparse
from collections import defaultdict
from dataclasses import dataclass, replace
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import ceil
from pathlib import Path


ZERO = Fraction(0)
ONE = Fraction(1)
DEFAULT_PRICES = tuple(
    map(Fraction, ("1", ".94", ".87", ".8", ".73", ".66", ".60", ".55", ".50", ".44", ".36", ".28", ".2", ".1", "0"))
)


@dataclass(frozen=True)
class Grid:
    alpha: Fraction
    beta: Fraction
    capacities: tuple[Fraction, ...]
    prices: tuple[Fraction, ...]
    deadlines: tuple[int, ...]

    @property
    def labels(self):
        return range(1, len(self.capacities) + 1)

    def deadline(self, label):
        return self.deadlines[label - 1]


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

    @property
    def coefficient(self):
        return self.effective_comparison / self.greedy_value


@dataclass
class DualCertificate:
    inequality_multipliers: tuple[Fraction, ...]
    equality_multipliers: tuple[Fraction, ...]
    residual_correction: Fraction
    upper_bound: Fraction


@dataclass
class LinearProgram:
    objective: list
    inequalities: list
    equalities: list
    upper_bounds: list
    row_variables: dict
    column_variables: dict


def grid_types(grid):
    rows, columns = [], []
    for level in range(len(grid.prices)):
        for label in grid.labels:
            if level > grid.deadline(label):
                continue
            rows.append(Row(level, label, 0))
            for compared in grid.labels:
                deadline = min(level, grid.deadline(compared))
                if grid.prices[deadline]:
                    row = Row(level, label, compared)
                    rows.append(row)
                    columns.append(Column(compared, deadline, row))
    for label in grid.labels:
        deadline = grid.deadline(label)
        if grid.prices[deadline]:
            columns.append(Column(label, deadline, None))
    return rows, columns


def loss_limit(grid, column):
    return grid.alpha * grid.prices[column.deadline] / (1 - grid.alpha)


def affine_demand(grid, column, level):
    """Return A, B for max(0, A + B * loss) at a level's start."""
    deadline = column.deadline
    price = grid.prices[deadline]
    if not column.common:
        return price - grid.prices[min(level, deadline)], ONE
    if level > deadline:
        return ZERO, ONE
    return (1 - grid.beta) * price - grid.prices[level], ONE + grid.beta * (1 - grid.alpha) / grid.alpha


def objective_terms(grid, column):
    price = grid.prices[column.deadline]
    if column.common:
        r = 1 - grid.beta
        return r * price, r
    return price, 1 - grid.beta / grid.alpha


def sparse_matrix(constraints, width):
    from scipy.sparse import coo_matrix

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


def rational_approximation(value):
    exact = Fraction(str(value))
    simple = exact.limit_denominator(10**6)
    if abs(simple - exact) <= Fraction("1e-13") * abs(exact):
        return simple
    return exact


def rational_value(value):
    return max(ZERO, rational_approximation(value))


def check_dual(program, inequality_multipliers, equality_multipliers):
    """For max c*x, bound the positive residual c-A.T*y-E.T*z on each variable."""
    if any(multiplier < 0 for multiplier in inequality_multipliers):
        raise ValueError("inequality multipliers must be nonnegative")
    residuals = [-coefficient for coefficient in program.objective]
    base = ZERO
    for constraints, multipliers in (
        (program.inequalities, inequality_multipliers),
        (program.equalities, equality_multipliers),
    ):
        for (terms, bound), multiplier in zip(constraints, multipliers, strict=True):
            if multiplier:
                base += multiplier * bound
                for variable_index, coefficient in terms:
                    residuals[variable_index] -= multiplier * coefficient
    correction = sum(
        residual * bound for residual, bound in zip(residuals, program.upper_bounds, strict=True) if residual > 0
    )
    return DualCertificate(inequality_multipliers, equality_multipliers, correction, base + correction)


def normalized_grid(grid):
    return replace(grid, prices=tuple(price / grid.prices[0] for price in grid.prices))


def build_program(grid):
    rows, columns = grid_types(grid)
    price_floor = sum(capacity * grid.prices[level] for capacity, level in zip(grid.capacities, grid.deadlines))
    if price_floor:
        scale_bound = ONE / price_floor
    else:
        # Every label admits an unpaired zero-price row. All retained columns
        # are tied to positive-price rows, whose total mass at H = 1 is at most
        # 1/min_positive_price. This bounds the scale needed to fit both the
        # positive rows and columns. Any remaining mass may be filled at zero.
        min_positive_price = min(price for price in grid.prices if price)
        scale_bound = ONE / (min(grid.capacities) * min_positive_price)

    objective = [ZERO]
    scale = 0
    upper_bounds = [scale_bound]

    def variable(coefficient=ZERO, upper_bound=None):
        index = len(objective)
        objective.append(-coefficient)
        upper_bounds.append(upper_bound)
        return index

    row_mass = {}
    for row in rows:
        price = grid.prices[row.level]
        cap_bound = grid.capacities[row.label - 1] * scale_bound
        row_mass[row] = variable(upper_bound=min(cap_bound, ONE / price) if price else cap_bound)
    column_variables = {}
    limits = {column: loss_limit(grid, column) for column in columns}
    for column in columns:
        value_mass, value_loss = objective_terms(grid, column)
        if column.row is None:
            mass = variable(value_mass, grid.capacities[column.label - 1] * scale_bound)
        else:
            mass = row_mass[column.row]
            objective[mass] = -value_mass
        bound = min(limits[column] * upper_bounds[mass], grid.alpha)
        column_variables[column] = mass, variable(value_loss, bound)

    equalities = []
    inequalities = []
    if not price_floor:
        inequalities.append(([(scale, ONE)], scale_bound))
    for label, capacity in enumerate(grid.capacities, 1):
        equalities.append(
            ([(row_mass[row], ONE) for row in rows if row.label == label] + [(scale, -capacity)], ZERO)
        )
        inequalities.append(
            ([(column_variables[col][0], ONE) for col in columns if col.label == label] + [(scale, -capacity)], ZERO)
        )
    equalities.append(([(row_mass[row], grid.prices[row.level]) for row in rows], ONE))
    for column, (mass, total_loss) in column_variables.items():
        inequalities.append(([(total_loss, ONE), (mass, -limits[column])], ZERO))

    supply = [
        (row.level, row_mass[row], -grid.alpha * grid.prices[row.level])
        for row in rows
        if row.comparison_label != row.label and grid.prices[row.level]
    ]
    for level in range(len(grid.prices)):
        budget = [(mass, weight) for row_level, mass, weight in supply if row_level < level]
        for column, (mass, total_loss) in column_variables.items():
            intercept, slope = affine_demand(grid, column, level)
            if not intercept:
                budget.append((total_loss, slope))
            elif intercept + slope * limits[column] > 0:
                demand = variable(upper_bound=grid.alpha)
                inequalities.append(([(mass, intercept), (total_loss, slope), (demand, -ONE)], ZERO))
                budget.append((demand, ONE))
        if budget:
            inequalities.append((budget, ZERO))

    # A start-of-level constraint dominates the previous end-of-level constraint.
    # The last end-of-level budget includes the entire loss of each column.
    final_budget = [(total_loss, ONE) for _, total_loss in column_variables.values()]
    final_budget.extend((mass, weight) for _, mass, weight in supply)
    inequalities.append((final_budget, ZERO))

    return LinearProgram(objective, inequalities, equalities, upper_bounds, row_mass, column_variables)


def optimize_grid(grid):
    import numpy as np
    from scipy.optimize import linprog

    program = build_program(normalized_grid(grid))
    width = len(program.objective)
    lhs_ub, rhs_ub = sparse_matrix(program.inequalities, width)
    lhs_eq, rhs_eq = sparse_matrix(program.equalities, width)
    result = linprog(
        np.asarray(program.objective, dtype=float),
        A_ub=lhs_ub,
        b_ub=rhs_ub,
        A_eq=lhs_eq,
        b_eq=rhs_eq,
        bounds=(0, None),
        method="highs",
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    if not result.success:
        raise RuntimeError(f"HiGHS could not solve deadlines {grid.deadlines} ({result.message})")

    values = [rational_value(value) for value in result.x]
    normalized_size = values[0]
    raw_rows = {row: values[index] / normalized_size for row, index in program.row_variables.items()}
    raw_columns = {
        col: (
            values[mass] / normalized_size,
            grid.prices[0] * values[loss] / values[mass] if values[mass] else ZERO,
        )
        for col, (mass, loss) in program.column_variables.items()
    }
    inequality_multipliers = tuple(rational_value(-value) for value in result.ineqlin.marginals)
    equality_multipliers = tuple(rational_approximation(-value) for value in result.eqlin.marginals)
    dual = check_dual(program, inequality_multipliers, equality_multipliers)
    return -result.fun, raw_rows, raw_columns, dual


def supplies(grid, rows):
    by_level = [ZERO] * len(grid.prices)
    for row, mass in rows.items():
        if row.comparison_label != row.label:
            by_level[row.level] += grid.alpha * grid.prices[row.level] * mass
    cumulative = ZERO
    for addition in by_level:
        yield cumulative
        cumulative += addition
    yield cumulative


def total_demand(grid, columns, level):
    if level == len(grid.prices):
        return sum(mass * loss for mass, loss in columns.values())
    demand = ZERO
    for column, (mass, loss) in columns.items():
        intercept, slope = affine_demand(grid, column, level)
        demand += mass * max(ZERO, intercept + slope * loss)
    return demand


def rational_witness(grid, raw_rows, raw_columns):
    """Restore exact capacities and cover all cumulative requirements."""
    greedy_by_label = defaultdict(Fraction)
    for row, mass in raw_rows.items():
        greedy_by_label[row.label] += mass
    factor = {label: cap / greedy_by_label[label] for label, cap in enumerate(grid.capacities, 1)}
    rows = {row: mass * factor[row.label] for row, mass in raw_rows.items()}
    compared_by_label = defaultdict(Fraction)
    for column, (mass, _) in raw_columns.items():
        compared_by_label[column.label] += rows[column.row] if column.row is not None else mass
    comparison_factor = {
        label: min(ONE, cap / compared_by_label[label]) if compared_by_label[label] else ONE
        for label, cap in enumerate(grid.capacities, 1)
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
    for level, supply in enumerate(budgets):
        if supply:
            continue
        if level == len(grid.prices):
            columns = {column: (mass, ZERO) for column, (mass, _) in columns.items()}
        else:
            for column, (mass, loss) in columns.items():
                intercept, slope = affine_demand(grid, column, level)
                columns[column] = mass, min(loss, -intercept / slope)
    loss_scale = ONE
    for level, supply in enumerate(budgets):
        required = total_demand(grid, columns, level)
        if required > supply:
            loss_scale = min(loss_scale, supply / required)
    # Scaling losses by a factor in [0, 1] reduces each convex demand by that factor or more.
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
    for label, capacity in enumerate(grid.capacities, 1):
        if sum(mass for row, mass in rows.items() if row.label == label) != capacity:
            raise ValueError("incorrect greedy mass")
        if sum(mass for col, (mass, _) in columns.items() if col.label == label) > capacity:
            raise ValueError("comparison capacity exceeded")
    for column, (mass, loss) in columns.items():
        if not 0 <= loss <= loss_limit(grid, column):
            raise ValueError("comparison loss outside its curvature bound")
        if column.row is not None and rows[column.row] != mass:
            raise ValueError("the shared element mass differs in the two solutions")
    for level, supply in enumerate(supplies(grid, rows)):
        if total_demand(grid, columns, level) > supply:
            raise ValueError("the comparison demand exceeds the available budget")

    greedy_value = sum(mass * grid.prices[row.level] for row, mass in rows.items())
    effective_comparison = ZERO
    for column, (mass, loss) in columns.items():
        value_mass, value_loss = objective_terms(grid, column)
        effective_comparison += mass * (value_mass + loss * value_loss)
    if greedy_value <= 0 or effective_comparison <= 0:
        raise ValueError("the witness must have positive values")
    return Profile(rows, columns, greedy_value, effective_comparison)


def geometric_prices(alpha, beta, eta):
    universal_upper = 2 + alpha - beta
    target = (1 - beta + universal_upper) / ((1 - alpha) * eta)
    prices = [eta]
    while prices[-1] < target:
        prices.append(prices[-1] * (1 + eta))
    return tuple(reversed(prices))


def arithmetic_prices(alpha, beta, capacities, step):
    q, r = 1 - alpha, 1 - beta
    price_bound = (2 * r + (1 + alpha) * q) / (q * q * min(capacities))
    return tuple(index * step for index in range(ceil(price_bound / step), 0, -1))


def deadline_choices(capacities, levels, *, use_last):
    equal_labels = defaultdict(list)
    for label, capacity in enumerate(capacities):
        equal_labels[capacity].append(label)
    groups = tuple(equal_labels.values())
    deadlines = [0] * len(capacities)

    def enumerate_groups(group_index):
        if group_index == len(groups):
            if not use_last or max(deadlines) == levels - 1:
                yield tuple(deadlines)
            return
        labels = groups[group_index]
        for values in combinations_with_replacement(range(levels), len(labels)):
            for label, value in zip(labels, values, strict=True):
                deadlines[label] = value
            yield from enumerate_groups(group_index + 1)

    yield from enumerate_groups(0)


def outward_decimal(value, *, upper, places=15):
    """Return a decimal rational rounded in the indicated safe direction."""
    scale = 10**places
    scaled, remainder = divmod(scale * value.numerator, value.denominator)
    if upper and remainder:
        scaled += 1
    sign = "-" if scaled < 0 else ""
    whole, fractional = divmod(abs(scaled), scale)
    return f"{sign}{whole}.{fractional:0{places}d}"


def interval(lower, upper):
    return [outward_decimal(lower, upper=False), outward_decimal(upper, upper=True)]


def witness_json(grid, profile):
    return {
        "alpha": str(grid.alpha),
        "beta": str(grid.beta),
        "direction": [str(capacity) for capacity in grid.capacities],
        "prices": [str(price) for price in grid.prices],
        "deadlines": [deadline + 1 for deadline in grid.deadlines],
        "greedy_value": str(profile.greedy_value),
        "effective_comparison_value": str(profile.effective_comparison),
        "witness_upper_bound": str((1 - grid.beta) / profile.coefficient),
        "rows": [
            [row.level + 1, row.label, row.comparison_label, str(mass)]
            for row, mass in profile.rows.items() if mass
        ],
        "columns": [
            [col.label, col.deadline + 1, col.row.level + 1 if col.row else None,
             col.row.label if col.row else None, str(mass), str(loss)]
            for col, (mass, loss) in profile.columns.items()
        ],
    }


def dual_json(deadlines, dual):
    return {
        "deadlines": [deadline + 1 for deadline in deadlines],
        "nonzero_inequality_multipliers": [
            [index, str(value)] for index, value in enumerate(dual.inequality_multipliers, 1) if value
        ],
        "equality_multipliers": [str(value) for value in dual.equality_multipliers],
        "residual_correction": str(dual.residual_correction),
        "coefficient_upper_bound": str(dual.upper_bound),
    }


def certify_intervals(grid, grid_lower, grid_upper, eta, step):
    r = 1 - grid.beta
    universal_upper = 2 + grid.alpha - grid.beta
    grid_upper = min(grid_upper, universal_upper)
    if grid_lower > grid_upper:
        raise ValueError("the checked primal lies above the certified grid upper bound")
    full_upper = universal_upper
    truncation = None
    if eta is not None:
        truncation = (1 + 2 * eta / min(grid.capacities)) * (1 + (1 + sum(grid.capacities)) * eta)
    if step is not None:
        truncation = 1 + sum(grid.capacities) * step
    if truncation is not None:
        full_upper = min(full_upper, truncation * grid_upper)
    full_lower = max(Fraction(2), grid_lower)
    return interval(grid_lower, grid_upper), interval(r / full_upper, r / full_lower), truncation


def validate_inputs(alpha, beta, capacities, prices, deadlines=None):
    if not 0 <= beta < alpha < 1 or len(capacities) < 2 or any(cap <= 0 for cap in capacities):
        raise ValueError("require 0 <= beta < alpha < 1 and at least two positive capacities")
    if not prices or prices[0] <= 0 or prices[-1] < 0 or any(a <= b for a, b in zip(prices, prices[1:])):
        raise ValueError("prices must be strictly decreasing and nonnegative with a positive first price")
    if deadlines is not None and (
        len(deadlines) != len(capacities) or any(not 0 <= value < len(prices) for value in deadlines)
    ):
        raise ValueError("deadlines must give a valid level for each label")


def verify_certificate(path):
    case = json.loads(path.read_bytes())
    grid = Grid(
        Fraction(case["alpha"]),
        Fraction(case["beta"]),
        tuple(map(Fraction, case["direction"])),
        tuple(map(Fraction, case["prices"])),
        tuple(value - 1 for value in case["deadlines"]),
    )
    validate_inputs(grid.alpha, grid.beta, grid.capacities, grid.prices, grid.deadlines)
    rows = {Row(level - 1, label, compared): Fraction(mass) for level, label, compared, mass in case["rows"]}
    columns = {
        Column(label, deadline - 1, Row(row_level - 1, row_label, label) if row_level is not None else None):
        (Fraction(mass), Fraction(loss))
        for label, deadline, row_level, row_label, mass, loss in case["columns"]
    }
    profile = check_witness(grid, rows, columns)
    ratio = (1 - grid.beta) / profile.coefficient
    print(f"verified witness upper bound = {ratio}")
    print(f"verified witness upper bound rounded up = {outward_decimal(ratio, upper=True)}")

    if "dual_certificates" not in case:
        return
    certificates = {}
    eta = Fraction(case["eta"]) if "eta" in case else None
    step = Fraction(case["step"]) if "step" in case else None
    if eta is not None and step is not None:
        raise ValueError("a certificate must use a single grid mode")
    for record in case["dual_certificates"]:
        deadlines = tuple(value - 1 for value in record["deadlines"])
        validate_inputs(grid.alpha, grid.beta, grid.capacities, grid.prices, deadlines)
        branch = replace(grid, deadlines=deadlines)
        program = build_program(normalized_grid(branch))
        multipliers = [ZERO] * len(program.inequalities)
        for index, value in record["nonzero_inequality_multipliers"]:
            if not 1 <= index <= len(multipliers):
                raise ValueError("invalid inequality index")
            multipliers[index - 1] = Fraction(value)
        equalities = tuple(map(Fraction, record["equality_multipliers"]))
        dual = check_dual(program, tuple(multipliers), equalities)
        if dual.upper_bound != Fraction(record["coefficient_upper_bound"]):
            raise ValueError("reported branch bound differs from recomputed bound")
        certificates[deadlines] = dual.upper_bound

    if eta is not None:
        if not 0 < eta < min(ONE, min(grid.capacities) / 2):
            raise ValueError("geometric-grid eta is outside the theorem's range")
        if grid.prices != geometric_prices(grid.alpha, grid.beta, eta):
            raise ValueError("price list does not match the geometric grid")
    if step is not None:
        if step <= 0:
            raise ValueError("arithmetic-grid step must be positive")
        if grid.prices != arithmetic_prices(grid.alpha, grid.beta, grid.capacities, step):
            raise ValueError("price list does not match the arithmetic grid")
    all_choices = set(deadline_choices(grid.capacities, len(grid.prices), use_last=eta is not None))
    if all_choices <= certificates.keys():
        grid_upper = max(certificates[choice] for choice in all_choices)
    elif eta is None and step is None and len(certificates) == 1 and grid.deadlines in certificates:
        grid_upper = certificates[grid.deadlines]
    else:
        raise ValueError("missing dual certificates for the required deadline branches")

    grid_interval, ratio_interval, _ = certify_intervals(grid, profile.coefficient, grid_upper, eta, step)
    print(f"verified dual certificates for {len(certificates)} cutoff branches")
    print(f"verified grid coefficient interval = [{grid_interval[0]}, {grid_interval[1]}]")
    print(f"verified fixed-direction ratio interval = [{ratio_interval[0]}, {ratio_interval[1]}]")


def solve(args, prices):
    if args.deadlines:
        choices = [tuple(deadline - 1 for deadline in args.deadlines)]
    else:
        choices = deadline_choices(args.p, len(prices), use_last=args.eta is not None)
    grid_upper = ZERO
    best = None
    num_branches = 0
    certificates = []
    for deadlines in choices:
        grid = Grid(args.alpha, args.beta, tuple(args.p), prices, deadlines)
        coefficient, rows, columns, dual = optimize_grid(grid)
        grid_upper = max(grid_upper, dual.upper_bound)
        if best is None or coefficient > best[0]:
            best = coefficient, grid, rows, columns
        if args.dual:
            certificates.append(dual_json(deadlines, dual))
        num_branches += 1

    coefficient, grid, rows, columns = best
    profile = rational_witness(grid, rows, columns)
    grid_interval, ratio_interval, truncation = certify_intervals(grid, profile.coefficient, grid_upper, args.eta, args.step)

    if args.primal or args.dual:
        output = witness_json(grid, profile)
        output["grid_coefficient_highs"] = coefficient
        output["searched_branches"] = num_branches
        output["certified_grid_coefficient_interval"] = grid_interval
        output["certified_capacity_direction_ratio_interval"] = ratio_interval
        if args.eta is not None:
            output["eta"] = str(args.eta)
        if args.step is not None:
            output["step"] = str(args.step)
        if truncation is not None:
            output["truncation_factor"] = str(truncation)
        if args.dual:
            output["dual_certificates"] = certificates
        print(json.dumps(output, indent=2))
        return

    print(f"alpha={grid.alpha} beta={grid.beta} p=({', '.join(map(str, grid.capacities))})")
    print(f"levels={len(prices)} cutoff branches={num_branches}, best deadlines={tuple(d + 1 for d in grid.deadlines)}")
    print(f"grid maximum V/H (HiGHS) = {coefficient:.12f}")
    print(f"certified grid coefficient interval = [{grid_interval[0]}, {grid_interval[1]}]")
    if args.eta is not None:
        print(f"eta={args.eta}, uniform truncation factor={truncation}")
    if args.step is not None:
        print(f"step={args.step}, uniform truncation factor={truncation}")
    print(f"certified fixed-direction ratio interval = [{ratio_interval[0]}, {ratio_interval[1]}]")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alpha", type=Fraction, default=Fraction(".9"))
    parser.add_argument("--beta", type=Fraction, default=Fraction(".2"))
    parser.add_argument("--p", nargs="+", type=Fraction, default=(ONE, ONE, ONE))
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--prices", nargs="+", type=Fraction, default=DEFAULT_PRICES)
    modes.add_argument("--eta", type=Fraction, help="geometric grid and analytic truncation bound")
    modes.add_argument("--step", type=Fraction, help="arithmetic grid and linear truncation bound")
    modes.add_argument("--verify", type=Path, help="check the rational contents of a JSON certificate")
    parser.add_argument("--deadlines", nargs="+", type=int, help="one deadline for each label, indexed from one")
    parser.add_argument("--primal", action="store_true", help="print the checked rational profile as JSON")
    parser.add_argument("--dual", action="store_true", help="include rational dual multipliers in JSON")
    args = parser.parse_args()
    if args.verify is not None:
        verify_certificate(args.verify)
        return
    if not 0 <= args.beta < args.alpha < 1 or len(args.p) < 2 or any(cap <= 0 for cap in args.p):
        parser.error("require 0 <= beta < alpha < 1 and at least two positive capacities")
    if args.eta is not None:
        if not 0 < args.eta < min(ONE, min(args.p) / 2):
            parser.error("require 0 < eta < min(1, min(p)/2)")
        if args.deadlines:
            parser.error("--eta requires all deadline branches")
        prices = geometric_prices(args.alpha, args.beta, args.eta)
    elif args.step is not None:
        if args.step <= 0:
            parser.error("require a positive arithmetic-grid step")
        if args.deadlines:
            parser.error("--step requires all deadline branches")
        prices = arithmetic_prices(args.alpha, args.beta, args.p, args.step)
    else:
        prices = tuple(args.prices)
    deadlines = tuple(value - 1 for value in args.deadlines) if args.deadlines else None
    try:
        validate_inputs(args.alpha, args.beta, args.p, prices, deadlines)
    except ValueError as error:
        parser.error(str(error))
    solve(args, prices)


if __name__ == "__main__":
    main()

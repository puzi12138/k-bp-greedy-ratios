# Finite phases, exact evaluation, and proportional scaling at curvature one

**English** · [简体中文](REPRODUCE.zh-CN.md) · [Repository overview](../../README.md)

These proofs determine how the sharp greedy ratio changes with complementary curvature and integer capacities when submodular curvature is one. The guarantees cover every tie rule, and the matching instances preserve the capacities and actual curvatures. [General finite theorem](../k-bp-alpha-one-capacities/general.md)

| Question | Result |
|---|---|
| Which two-label profiles attain the worst case? | Every candidate is uniquely optimal on an open interval, with rational switches between consecutive profiles. For capacities (3,5), the unique switch is 16/21. [Finite formula and switches](two-label.md) |
| How can one evaluate a prescribed capacity vector at one curvature? | Given a label order, testing a proposed inverse coefficient takes a quadratic number of arithmetic operations in the last possible positive-price row. The algorithm recovers the sharp ratio and a matching price chain. [Dynamic program](chain-dp.md) |
| What happens when all capacities are multiplied by the same integer? | For three or more labels and a fixed curvature below one, the coefficient eventually has an exact expression in terms of capacity subset sums. [Dilation theorem and thresholds](dilation.md) |

## Reproduce the examples

Run the following commands in this directory with Python 3.10 or later. All three programs use the standard library. [Two-label phase evaluator](two_label_phases.py) · [General evaluator](capacity_dp.py) · [Independent checks](verify_followup.py)

```sh
python -B two_label_phases.py 3 5 1/2 --switches
python -B two_label_phases.py 3 5 16/21 --switches
python -B capacity_dp.py 2,2,5 1/2
python -B capacity_dp.py 3,3,3,3 3/4 --method crossing
python -B verify_followup.py
```

The first two calls give ratios 19/86 and 1/8. Both neighboring profiles attain the latter ratio. The general evaluator gives 61/279 and 43/345, along with the label order, price levels, and last row at each level. Its default method uses rational bisection and exact fraction recovery. The crossing method compares affine functions at the unknown optimum.

The verifier compares both evaluation methods to independently computed cut vertices on 66 table–curvature combinations. It also checks 3,250 open-interval midpoints and switches, 20,154 quotes for feasible comparison actions, and 16 examples at or beyond the sufficient dilation threshold.

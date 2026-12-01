"""Verify the rational inequalities separating the two size-ratio constructions."""

from fractions import Fraction as F


alpha, beta = F(9, 10), F(1, 5)
q, r = 1 - alpha, 1 - beta
old_coefficient = F(303, 125)
sigma = r - q * old_coefficient
intercept = 2 - 2 * (beta + old_coefficient) / (1 + alpha)
linear_intercept = old_coefficient + sigma / 20
linear_slope = 2 * (old_coefficient - (beta + old_coefficient) / (1 + alpha))
stationary = alpha * linear_intercept / ((1 + alpha) * linear_slope)
assert F(21, 40) < stationary < 1
assert stationary == F(551673, 990800)
assert stationary**9 < F(5904, 10000)**10
old_margin = intercept + (linear_intercept - linear_slope * stationary) * F(5904, 10000)
assert old_margin == -F(6407, 29687500)

other_intercept = old_coefficient - sigma
other_slope = 2 * (other_intercept - (beta + old_coefficient) / (1 + alpha))
other_stationary = alpha * other_intercept / ((1 + alpha) * other_slope)
assert other_slope > 0 and other_stationary == F(20997, 23054) > F(21, 40)

x, y, eta = F(49, 1000), F(1, 1000), F(1, 10000)
theta, cutoff = F(9, 10), F(3, 10)
v_base = 1 - cutoff / 2
w_base = v_base * (2 + x - theta) / (2 + x - cutoff)
v_upper, w_lower = F(8640, 10000), F(5919, 10000)
assert v_base**9 < v_upper**10
assert w_base**9 > w_lower**10
assert w_lower > q * v_upper

new_coefficient = F(4851, 2000)
intercept = 2 - 2 * (beta + new_coefficient) / (1 + alpha) + r * y * eta
intercept -= new_coefficient * (1 + y) * eta
v_coefficient = x * (-(beta + new_coefficient) / (1 + alpha) + beta / alpha + r - new_coefficient * q)
w_coefficient = (beta + new_coefficient) * (2 + x - theta) / (1 + alpha)
w_coefficient -= beta * x / alpha + new_coefficient * (1 - theta)
assert v_coefficient < 0 < w_coefficient
mixed_margin = intercept + v_coefficient * v_upper + w_coefficient * w_lower
assert mixed_margin == F(399473671, 1140000000000) > 0
assert r / new_coefficient < r / old_coefficient
print(f"Old envelope negative surplus upper bound: {old_margin}")
print(f"Mixed construction positive surplus lower bound: {mixed_margin}")

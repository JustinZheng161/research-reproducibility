"""A two-service numerical check for a capped subsidy and fixed total."""
from fractions import Fraction
from scipy.optimize import linprog

# Service counts are (x, 20-x), with x in [8,12].
# The respective contribution before subsidy is 6 and 7 per visit.
# Only the first service attracts a subsidy: 2 per visit, capped at 20.
lo, hi, cap_at, daily_cost = 8, 12, 10, 140
contribution = lambda x: 6*x + 7*(20-x) + min(2*x, 20)
values = list(map(contribution, (lo, cap_at, hi)))
assert min(values) == 148 and max(values) == 150
# Maximize 140 - x + z subject to z <= min(2x,20).
fit = linprog([1, -1], A_ub=[[-2, 1]], b_ub=[0],
              bounds=[(lo, hi), (0, 20)], method='highs')
assert fit.success and abs(140-fit.fun-max(values)) < 1e-10
margins = [Fraction(v-daily_cost, daily_cost) for v in [min(values), max(values)]]
assert margins == [Fraction(2, 35), Fraction(1, 14)]
print(f'Synthetic extrema: {min(values)}, {max(values)}; margin fractions: {margins}')

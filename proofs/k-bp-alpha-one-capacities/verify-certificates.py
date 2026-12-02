"""Verify the rational cut certificates and payment schedules of both supplements."""
from fractions import Fraction as F

def residuals(counts, beta, coefficient, weights, last_price_step):
    assert sum(weights.values()) == 1 and min(weights.values()) >= 0
    total = counts[-1]
    slack = []
    for j in range(1, last_price_step + 1):
        weighted_cut = sum(weight * (j if j < e else e - 1 + total - counts[j - 1])
                           for e, weight in weights.items())
        slack.append(coefficient * j - counts[j - 1] + beta - (1 - beta) * weighted_cut)
    assert min(slack) >= 0
    return slack

def four_equal_checks():
    coordinates = 0
    for n in range(2, 81):
        counts = [j + n * (j >= n) + n * (j == 2 * n) for j in range(1, 2 * n + 1)]
        b1 = F(n * (2*n*n - 4*n + 3), 2*n**3 - 2*n*n + 1)
        b2 = F(8*n*(n-1), 8*n*n - 3*n - 2)
        b3 = F(4*n,4*n+1)
        assert 0 < b1 <= b2 < b3 < 1 and (b1 == b2) == (n == 2)
        weights1 = F(n*n-n+1,(n-1)*(2*n-1))
        weights2 = F(4*n,5*n-2)
        for beta, weights, which in (
            (b1, {n+1:weights1, n+2:1-weights1}, 0),
            (b2, {n+1:weights2, 1:1-weights2}, 1),
            (b3, {1:F(1)}, 2),
            (F(1), {1:F(1)}, 3)):
            lines = (3-(1+F(1,n))*beta,
                     F(2*n-1,6*n*n-4*n+1)*(8*n-(2*n+3)*beta),
                     F(8,3)-F(2*(n+1),3*n)*beta, 2-beta/(2*n))
            assert max(lines) == lines[which]
            if which < 3:
                assert lines[which] == lines[which+1]
            slack = residuals(counts, beta, lines[which], weights, 2*n)
            if which < 2:
                assert all(slack[j-1] == 0 for j in (n,n+1,2*n))
            coordinates += len(slack)
    return coordinates


def unequal_checks():
    counts = (1,4,5,8,9)
    knots = [
        (F(0),F(3),{4:F(1)},(1,0,1,0)),
        (F(2,7),F(18,7),{3:F(2,5),4:F(3,5)},(F(8,7),0,0,0)),
        (F(15,22),F(45,22),{1:F(1,7),3:F(6,7)},(F(12,11),0,0,0)),
        (F(9,10),F(9,5),{1:F(1)},(F(9,10),0,F(9,10),0)),
        (F(1),F(7,4),{1:F(1)},(F(7,4),F(1,2),F(5,4),0))]
    for beta, R, weights, expected in knots:
        assert tuple(residuals(counts, beta, R, weights, 4)) == expected

    deadlines = [1,2,2,2,3,4,4,4,5]
    levels = ((1,1,0,0,0),(1,1,F(3,5),F(9,20),0),
              (1,1,F(3,5),F(3,5),0),(1,1,1,1,0))
    expected_totals = [(2,4,2),(F(61,20),F(119,20),F(61,20)),
                       (F(16,5),F(32,5),F(13,5)),(4,8,1)]
    for branch, b in enumerate(levels):
        rows = [[F(0) for _ in deadlines] for _ in b]
        if branch < 3:
            for i in range(2):
                for o in range(4,9):
                    rows[i][o] = F(1,5)
        if branch == 1:
            for o in range(5,9):
                rows[2][o] = F(3,20)
            rows[3][8] = F(9,20)
        if branch == 2:
            rows[2][8] = F(3,5)
        if branch == 3:
            rows[0][8] = F(1)
        y = [b[d-1] for d in deadlines]
        x = [sum(row[o] for row in rows) for o in range(9)]
        for i, row in enumerate(rows):
            assert sum(row) <= b[i]
            for o, deadline in enumerate(deadlines):
                if row[o]:
                    assert i + 1 < deadline
                if i + 1 <= deadline:
                    already_paid = sum(old[o] for old in rows[:i])
                    assert x[o] + y[o] - already_paid <= b[i]
        assert (sum(b),sum(y),sum(x)) == expected_totals[branch]
    return len(knots)*4

if __name__ == "__main__":
    print(f"Four equal capacities: {four_equal_checks()} rational dual coordinates verified, n=2,...,80.")
    print(f"Capacities (2,2,5): {unequal_checks()} rational dual coordinates and four payment schedules verified.")

"""Independent rational checks for switches, shared-weight cuts, and both DP methods."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from capacity_dp import at_level, exact_table, profile, solve, tables
from two_label_phases import coefficient, switches


def linear_solution(matrix, rhs):
    size = len(matrix)
    rows = [[F(v) for v in row] + [F(b)] for row, b in zip(matrix, rhs)]
    for i in range(size):
        pivot = next((j for j in range(i, size) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        divisor = rows[i][i]
        rows[i] = [v / divisor for v in rows[i]]
        for j in range(size):
            if j != i and rows[j][i]:
                factor = rows[j][i]
                rows[j] = [x - factor*y for x, y in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


@lru_cache(maxsize=None)
def vertices(P, M):
    # Coordinates are unit-step price drops on a support, and the height W.
    L = len(M)-1
    result = set()
    for n in range(1, L+1):
        for support in combinations(range(1,L+1),n):
            cuts = list(dict.fromkeys(
                tuple(j if j < e else e-1+P-M[j] for j in support)
                for e in range(1,L+2)))
            for selected in combinations(cuts,n):
                rows = [[1]*n+[0]] + [list(row)+[-1] for row in selected]
                sol = linear_solution(rows,[1]+[0]*n)
                if sol is None or min(sol[:-1]) <= 0:
                    continue
                u, W = sol[:-1], sol[-1]
                H = sum(x*j for x,j in zip(u,support))
                B = sum(x*M[j] for x,j in zip(u,support))
                if W == min(sum(v*x for v,x in zip(cut,u)) for cut in cuts):
                    result.add((H,B,W))
    return result


def check_tables():
    checked = 0
    shapes = ((1,1),(2,3),(1,3,3),(2,2,5),(1,1,1,1),(1,1,3,6),(2,2,2,2))
    for C in shapes:
        for tab in tables(C):
            corners = vertices(tab.total, tab.counts)
            for beta in (F(0),F(2,7),F(1,2),F(3,4),F(9,10),F(99,100)):
                def val(B,W):
                    return B-beta+(1-beta)*W
                exact = max(val(B,W)/H for H,B,W in corners)
                for mode in ("bisection","crossing"):
                    value, path = exact_table(tab,beta,mode)
                    assert profile(tab,path,beta)[1] == value == exact
                for query in (F(-1),F(0),exact,F(3),F(7,2)):
                    line, _ = at_level(tab,beta,query)
                    assert line.at(query) == max(val(B,W)-H*query for H,B,W in corners)
                checked += 1
    return checked


def all_two_scores(s,c,beta):
    # Independent backward recursion with the last positive row priced at one.
    P, Fgap, r = s+c, c-s, 1-beta
    results = {}
    for p in range(max(1,Fgap),s+1):
        prices = [max(1,F(P-e,c+p-1)) for e in range(1,s+1)]
        H = sum(prices)
        B = H+s
        W = H-(p-Fgap)
        results[s-p]=(B-beta*prices[0]+r*W)/H
    return results


def check_switches():
    count = 0
    for s in range(1,21):
        for c in range(s,2*s):
            points = list(switches(s,c))
            cuts = [F(0)]+[b for b,_,_ in points]+[F(1)]
            assert cuts == sorted(set(cuts))
            T=min(s-1,2*s-c)
            assert len(points)==T
            for i,(lo,hi) in enumerate(zip(cuts,cuts[1:])):
                beta=(lo+hi)/2
                direct=all_two_scores(s,c,beta)
                R, winners=coefficient(s,c,beta)
                assert winners==(T-i,) and R==max(direct.values())
                assert tuple(t for t,value in direct.items() if value==R)==winners
                count+=1
            for beta,left,right in points:
                direct=all_two_scores(s,c,beta)
                R,winners=coefficient(s,c,beta)
                assert winners==(left,right)
                assert R==max(direct.values())
                assert set(winners)=={t for t,value in direct.items() if value==R}
                count+=1
    for s,c,beta in ((1,1,F(0)),(1,4,F(7,8)),(3,5,F(16,21)),
                     (3,5,F(1,2)),(4,4,F(1,8)),(5,9,F(7,19)),(3,6,F(1,5))):
        assert coefficient(s,c,beta)[0]==solve((s,c),beta)[0]
    return count


def check_payments():
    quotes = 0
    for s in range(1,10):
        for c in range(s,2*s):
            P, extra = s+c, c-s
            for t in range(min(s-1,s-extra)+1):
                a = F(P-1-t,P-1)
                prices = [F(P-i,P-1) if i<=t else a for i in range(1,s+1)] + [F(0)]
                deadlines = list(range(1,s+1)) + [s]*s + [s+1]*extra
                y = [prices[d-1] for d in deadlines]
                paid = [F(0)]*P
                supplied = F(0)
                for i, price in enumerate(prices,1):
                    for o, due in enumerate(deadlines):
                        if i<=due:
                            assert 1-paid[o] <= price
                            quotes += 1
                    used = F(0)
                    for o, due in enumerate(deadlines):
                        amount = F(0)
                        if i<=t and due>i:
                            amount = F(1,P-1)
                        elif t<i<=t+extra and o==2*s+i-t-1:
                            amount = a
                        if amount:
                            assert i<due
                        used += amount
                        paid[o] += amount
                    assert used <= price
                    supplied += used
                assert all(p+y0==1 for p,y0 in zip(paid,y))
                assert supplied==P-sum(y)
    return quotes


def check_dilation():
    # Each direction fails the nested condition. Include equality in the
    # sufficient threshold at beta=S/(4P^2+2P+1), and a strict instance.
    for C in ((2,2,3),(2,2,5),(1,4,4),(1,1,1,1)):
        P=sum(C)
        sums=[sum(C[i] for i in range(len(C)) if mask>>i&1)
              for mask in range(1<<len(C))]
        S=max(x for x in sums if 3*x<=P)
        assert not any((i & j)==i and 3*sums[i]<=P<=3*sums[j]
                       and 2*sums[j]<=P and 3*sums[j]<=P+sums[i]
                       for i in range(len(sums)) for j in range(len(sums)))
        for k in (1,2):
            for divisor in (1,2):
                beta=F(k*S,divisor*(4*P*P+2*P+1))
                assert k*S>=beta*max(4*P*P+2*P+1,2*P/(1-beta))
                score=solve(tuple(k*c for c in C),beta)[0]
                assert score==3-beta-beta/(k*S)
    return 16


if __name__=="__main__":
    print("Exact table/parameter checks against independent cut vertices:",check_tables())
    print("Two-label open intervals and switch ties checked:",check_switches())
    print("Feasible-step quotes in explicit two-label witnesses:",check_payments())
    print("Threshold and strict-threshold dilation examples:",check_dilation())

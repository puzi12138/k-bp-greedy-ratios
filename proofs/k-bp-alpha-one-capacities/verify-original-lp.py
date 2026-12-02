"""Independent checks against the unreduced serial linear programs (S3)-(S4)."""
from itertools import permutations
from fractions import Fraction as F
import runpy
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

here = Path(__file__).resolve().parent
chain = runpy.run_path(str(here / "endpoint-chains.py"))

def solve_original(order, beta):
    P = sum(order)
    due = []
    start = 0
    for cap in order:
        due.extend(range(start+1,start+cap+1))
        due.extend([start+cap]*cap)
        start += cap
    due = due[:P]
    D = due[-1]
    x = list(range(D,D+P))
    y = list(range(D+P,D+2*P))
    z = D+2*P
    w = {(h,o):i for i,(h,o) in enumerate(
        ((h,o) for o,d in enumerate(due) for h in range(d-1)),z+1)}
    nvar = z+1+len(w)
    rowidx, colidx, coeffs = [], [], []
    nrows = 0
    def add(coeff):
        nonlocal nrows
        for i,value in coeff:
            rowidx.append(nrows)
            colidx.append(i)
            coeffs.append(value)
        nrows += 1
    for j in range(D-1):
        add([(j,-1),(j+1,1)])
    for o,d in enumerate(due):
        add([(y[o],1),(z,-1)])
        add([(w[h,o],1) for h in range(d-1)]+[(x[o],-1)])
        for j in range(d):
            add([(x[o],1),(y[o],1),(j,-1)]+[(w[h,o],-1) for h in range(j)])
    for h in range(D):
        add([(h,-1)]+[(i,1) for (j,o),i in w.items() if h==j])
    A = coo_matrix((coeffs,(rowidx,colidx)),shape=(nrows,nvar)).tocsr()
    b = np.zeros(nrows)
    H=np.zeros(nvar)
    H[:D]=1
    objective=np.zeros(nvar)
    objective[x]=-(1-float(beta))
    objective[y]=-1
    objective[z]=float(beta)
    ans=linprog(objective,A_ub=A,b_ub=b,A_eq=[H],b_eq=[1],bounds=(0,None),method="highs")
    assert ans.success, ans.message
    return -ans.fun

def main():
    shapes=[(1,2),(1,1,1),(1,1,3),(2,2,5),(1,4,4),(2,3,4),
            (1,2,6),(2,4,6),(1,2,3,4),(1,1,2,5),(3,3,3,3)]
    tests=0
    programs=0
    discrepancy=0.0
    for capacities in shapes:
        orders=sorted(set(permutations(capacities)))
        for beta in (F(0),F(1,5),F(2,7),F(1,2),F(15,22),F(3,4),F(9,10),F(99,100)):
            ref=max(solve_original(order,beta) for order in orders)
            res,_=chain['solve'](capacities,beta)
            err=abs(ref-float(res))
            assert err<1e-9,(capacities,beta,ref,res)
            discrepancy=max(discrepancy,err)
            tests+=1
            programs+=len(orders)
    print(f"{tests} parameter sets, {programs} full serial LPs, maximum difference {discrepancy:.3g}")

if __name__=='__main__':
    main()

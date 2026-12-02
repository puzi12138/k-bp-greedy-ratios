"""Exact finite two-label phases at actual curvatures (1,beta)."""
from argparse import ArgumentParser
from fractions import Fraction as F


def adjacent(s, c, x, beta):
    P = s + c
    r = 1 - beta
    denom = x*x - (2*c-1)*x + P*(P-1)
    numer = (P-1)*(r*P-beta) + beta*s*x
    return beta*s*denom - numer*(2*x+2-2*c)


def switches(s, c):
    """Yield (beta, t on its left, t on its right), in increasing order."""
    s, c = sorted((s, c))
    if s < 1:
        raise ValueError("capacities must be positive integers")
    if c >= 2*s:
        return
    P = s + c
    T = min(s-1, 2*s-c)
    for x in range(P-1-T, P-1):
        left = adjacent(s, c, x, 0)
        right = adjacent(s, c, x, 1)
        yield F(-left, right-left), P-1-x, P-2-x


def coefficient(s, c, beta):
    """Return (inverse coefficient, all maximizing t); t=0 denotes a flat prefix."""
    s, c = sorted((s, c))
    beta = F(beta)
    if s < 1 or not 0 <= beta < 1:
        raise ValueError("expected positive capacities and 0 <= beta < 1")
    P, Fgap = s+c, c-s
    r = 1-beta
    if Fgap >= s:
        return 2+r-beta/s, (0,)
    low, high = P-1-min(s-1, s-Fgap), P-1
    while low < high:
        x = (low+high)//2
        if adjacent(s,c,x,beta) > 0:
            low = x+1
        else:
            high = x
    t = P-1-low
    winners = (t,t-1) if t > 0 and adjacent(s,c,low,beta) == 0 else (t,)
    a = F(P-1-t,P-1)
    H = (P-(Fgap+t)*a)/2
    return 1+r+((beta*s+r*(Fgap+t))*a-beta)/H, winners


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("first", type=int)
    parser.add_argument("second", type=int)
    parser.add_argument("beta", type=F)
    parser.add_argument("--switches", action="store_true")
    args = parser.parse_args()
    if min(args.first,args.second)<1 or not 0<=args.beta<=1:
        parser.error("need positive capacities and 0 <= beta <= 1")
    if args.beta == 1:
        print("Gamma = 0")
    else:
        R, winners = coefficient(args.first,args.second,args.beta)
        print("r/Gamma =", R)
        print("Gamma =", (1-args.beta)/R)
        print("maximizing t =", ", ".join(map(str, winners)))
    if args.switches:
        for b, a, c in switches(args.first,args.second):
            print(f"switch {b}: t={a} to t={c}")


if __name__ == "__main__":
    main()

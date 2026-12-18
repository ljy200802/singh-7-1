"""Interval verification of Singh 7.1. Requires python-flint 0.9.0."""
from flint import ctx, arb, arb_series
from itertools import product
import sys, time, csv


def powers(p, n):
    a = [1]
    while a[-1] * p <= n:
        a.append(a[-1] * p)
    return a


def solve(N, signed):
    """Return T_n/n! or D_n/n! for all n <= N."""
    ctx.cap = N + 1
    primes = [p for p in range(2, N+1) if all(p % j for j in range(2, int(p**0.5)+1))]
    one = arb_series([1])
    layer, old_bounds = {(): one}, ()
    start = time.monotonic()
    for i in range(len(primes)-1, -1, -1):
        p = primes[i]
        L = N // p
        small = [q for q in primes[:i] if q <= L]
        choices = [powers(q, L) for q in small]
        caps = powers(p, N)
        lengths = []
        for j in range(1, L+1):
            m = p*j
            rest = j
            while rest % p == 0:
                rest //= p
            vp = m // rest
            req = []
            for pos, q in enumerate(small):
                if rest % q == 0:
                    v = 1
                    while rest % q == 0:
                        rest //= q
                        v *= q
                    req.append((pos,v))
            if rest == 1:
                lengths.append((j, vp, req, arb(-1 if signed and m%2==0 else 1)/m))
        fresh = {}
        for key in product(*choices):
            allowed = [(j, vp, w) for j,vp,req,w in lengths
                       if all(key[pos] >= v for pos,v in req)]
            pieces = {}
            for limit in caps:
                prev = tuple(min(u,v) for u,v in zip(key+(limit,), old_bounds))
                mult = limit if limit == caps[-1] else (1-p)*limit
                if limit == 1:
                    part = one
                else:
                    f = arb_series([],prec=L+1)
                    for j, vp, w in allowed:
                        if vp <= limit:
                            f[j] = w
                    short = f.exp()
                    part = arb_series([])
                    for j in range(L+1):
                        part[p*j] = short[j]
                pieces[prev] = pieces.get(prev,0) + mult*part
            fresh[key] = sum(layer[k]*v for k,v in pieces.items())
        layer = fresh
        old_bounds = tuple(c[-1] for c in choices)
        if p in (2, 7, 13, 19, 23, 29, 31, 37, 41, 47, 59, 73, 97):
            print('signed',signed,'p',p,'profiles',len(layer),'seconds',round(time.monotonic()-start,1),flush=True)
    return layer[()] * arb_series([0,1]).exp()


def check(N, bits, filename):
    ctx.prec = bits
    T, D = solve(N,False), solve(N,True)
    # Small exact checks via the cycle containing 1.
    from math import factorial, lcm
    rows = [{1:(1,1)}]
    for n in range(0,min(N,35)+1):
        if n:
            row = {}
            weight = 1
            for j in range(1,n+1):
                for d,(x,y) in rows[n-j].items():
                    k = lcm(j,d)
                    a,b = row.get(k,(0,0))
                    row[k] = (a+weight*x, b+(-1)**(j-1)*weight*y)
                weight *= n-j
            rows.append(row)
        for i, series in enumerate((T,D)):
            exact = sum(k*v[i] for k,v in rows[n].items())
            if (series[n]*factorial(n)).unique_fmpz() != exact:
                raise ArithmeticError(('small check',n,i))
    ratios = {}
    with open(filename,'w',newline='',encoding='utf-8') as f:
        out = csv.writer(f)
        out.writerow(('n','T/n!','D/n!','T/E','(O-E)/T'))
        for n in range(3,N+1):
            t,d = T[n],D[n]
            if not (t>0 and t+3*d>0 and (n==3 or d<0)):
                raise ArithmeticError((n,t,d))
            ratios[n] = 2*t/(t+d)
            out.writerow([n]+[x.str(20) for x in (t,d,ratios[n],-d/t)])
    if N>=13:
        if not all(ratios[13]>v for n,v in ratios.items() if n!=13):
            raise ArithmeticError('ratio comparison failed')
        print('largest ratio at 13',ratios[13].str(20))
    print('verified through',N,'last ratio',ratios[N].str(20))
    if N>150:
        for key in (min,max):
            j=key(range(151,N+1),key=ratios.get)
            if not all((ratios[j]>ratios[n] if key==max else ratios[j]<ratios[n])
                       for n in range(151,N+1) if n!=j):
                raise ArithmeticError('extrema overlap')
            print(key.__name__,j,ratios[j].str(20))


if __name__ == '__main__':
    check(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])

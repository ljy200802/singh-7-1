"""Check the dyadic projection with exact rational arithmetic, standard library only."""
from fractions import Fraction
from math import factorial, lcm


def projection(n):
    total, gap = Fraction(1), Fraction(0)
    r = 2
    while r <= n:
        absent, signed = Fraction(1), Fraction(1)
        for j in range(1, n//r+1):
            absent *= Fraction(j*r-1, j*r)
            signed *= Fraction((j-1)*r+1, j*r)
        total += (r//2)*(1-absent)
        if n % r in (0, 1):
            gap += (r//2)*signed
        r *= 2
    return total, gap


def independent_check(limit):
    rows = [{1: (1,1)}]
    for n in range(1, limit+1):
        row = {}
        c = 1
        for j in range(1, n+1):
            for d, (x,y) in rows[n-j].items():
                order = lcm(j,d)
                a,b = row.get(order, (0,0))
                row[order] = (a+c*x, b+(-1)**(j-1)*c*y)
            c *= n-j
        rows.append(row)
        if n>=2:
            t = sum((d & -d)*x for d,(x,y) in row.items())
            g = -sum((d & -d)*y for d,(x,y) in row.items())
            assert projection(n) == (Fraction(t,factorial(n)), Fraction(g,factorial(n)))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Please run without -O.')
    independent_check(40)
    for n in (2,4,6,8,10,12,14,16,32,64):
        t,g = projection(n)
        print(n, 'T =',t,'G =',g,'T - 3G =',t-3*g)
    assert projection(64)[0] > 6
    assert [n for n in range(2,64) if (lambda t,g: t<=3*g)(*projection(n))] == [2,3,4,5,8,9]

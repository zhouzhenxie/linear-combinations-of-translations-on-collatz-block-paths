"""Exact finite checks for the three-factor construction in Section 4.

Run python3 -B check_windows.py. Legal paths are made from prescribed words
using a large positive representative. Offsets are scaled and the small
initial-height condition is *not* imposed. The tests verify identities and
some numerical inequalities, not the asymptotic or conditional claims.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd
from random import Random


def valuation(q):
    def order(n):
        assert n
        return (n & -n).bit_length()-1
    return order(q.numerator)-order(q.denominator)


def linear(v, u, a, b):
    return {i: a*v.get(i, 0) + b*u.get(i, 0) for i in v.keys() | u.keys()}


def bezout(a, b):
    g = gcd(a, b)
    p = pow(a//g, -1, b//g)
    q = (g-p*a)//b
    assert p*a+q*b == g and abs(p) <= b and abs(q) <= a
    return p, q, g


def legal(w):
    P, Q, T = 1, 1, 0
    for e in w:
        p, q, t = 81*3**e, 64*2**e, 65+146*e
        P, Q, T = p*P, q*Q, p*T+Q*t
    x = [Q+(-T*pow(P, -1, Q)) % Q]
    b = [0]
    for e in w:
        assert x[-1] % (64*2**e) == (15, 95)[e]
        x.append((81*3**e*x[-1]+65+146*e)//(64*2**e))
        b.append(b[-1]+e)
    return x, b


def check(h, period, rng):
    H, D, A, B = 32, 64, 80, 300
    lengths = (401, 802)
    width = D+h-1
    w = [rng.randrange(2) for _ in range(max(lengths)+B+width)]
    for j in (0, A, B):
        base = [rng.randrange(2) for _ in range(period)]
        for L in lengths:
            w[L+j:L+j+width] = [base[t % period] for t in range(width)]
    x, b = legal(w)

    def slope(i, k):
        c = b[i+k]-b[i]
        return F(3**(4*k+c), 2**(6*k+c))

    def X(v):
        return sum(x[i]*t for i, t in v.items())

    def S(v):
        return sum(slope(0, i)*t for i, t in v.items())

    def Z(v, k):
        return sum(x[k+i]*t/slope(i, k) for i, t in v.items())

    def local(j, L):
        # Columns 0 and "period" agree in every requested increment row.
        Bc = [b[L+i]-b[i] for i in range(j, j+D)]
        m, M = min(Bc), max(Bc)
        v = {j+t: sign*3**(Bc[t]-m)*2**(M-Bc[t])
             for t, sign in ((0, -1), (period, 1))}
        sigma = S(v)/slope(0, j)
        assert sigma == 2**(M-Bc[0])*3**(Bc[0]-m)*(slope(L+j, period)-1)
        assert 1 <= sigma*2**(14*H) < 2**(23*H)
        assert (sigma*2**(14*H)).denominator == 1
        assert abs(X(v)-sigma*x[j]) < 2**(15*H//2)
        assert x[j] <= X(v)*2**(15*H) < x[j]*2**(24*H)
        return v

    triples = [[local(j, L) for j in (0, A, B)] for L in lengths]
    assert triples[0] == triples[1]
    u, y, r = triples[0]
    assert valuation(X(y)/S(y)) > valuation(X(u)/S(u))
    Q = 2**(7*(A+2*H))
    assert (Q*S(y)).denominator == (Q*S(u)).denominator == 1
    w0 = linear(u, y, int(Q*S(y)), -int(Q*S(u)))
    w0 = {i: t if X(w0)>0 else -t for i, t in w0.items()}
    assert S(w0) == 0 < X(w0)
    Q = 2**(7*(B+2*H))
    a, d = Q*S(u), Q*S(r)
    assert a.denominator == d.denominator == 1
    p, q, g = bezout(int(a), int(d))
    v = linear(u, r, p, q)
    assert S(v) == F(g, Q)
    assert F(1, Q) <= S(v) <= F(1, 2**(6*B-46*H))
    z = linear(v, w0, X(w0), -X(v))
    assert X(z) == 0 and S(z) == X(w0)*F(g, Q) > 0
    for L in lengths:
        vals = {Z(z, L+t) for t in range(h+1)}
        assert len(vals) == 1
        target = vals.pop()
        assert target and valuation(target) >= 6*(L+h)


def constants():
    assert 3**8 < 2**13 and 8*32 <= 2**8
    assert 81**3 > 2*64**3 and 81**1000 > 2**339*64**1000
    assert 81**179 > 2**60*64**179
    assert 72 > 46 and 6*72-23 > 10+14
    assert 8*72+34 < 9*72 and 23+10+1 < 3*72
    assert 9*9+10*32+1 < 507 and 10*9-6*32+F(12,8) < -35
    assert 10900+1 < 11000
    r = F(73, 10000)
    assert r*r > F(1,19200) and 1/(1+26*r) > F(84,100)
    assert r+F(31,19200) < F(9,1000)
    assert r+F(7,19200)+F(225,2400) < F(103,1000)
    assert 12*r+F(2,19200)+F(32,2400) < F(1,9)
    assert F(507,2400) < F(212,1000)
    assert F(84,100)*F(330,1000)-F(103,1000) > F(17,100)
    assert F(84,100)*F(5991,1000)-F(103,1000) > F(49,10)


if __name__ == '__main__':
    constants()
    for a, b in product(range(1, 101), repeat=2):
        bezout(a, b)
    rng = Random(731)
    for h, d in product((0, 1, 2, 3, 5, 7), (1, 2, 4, 7)):
        check(h, d, rng)
    print('PASS: constant inequalities, 10000 Bezout pairs, 24 legal paths, 48 windows')

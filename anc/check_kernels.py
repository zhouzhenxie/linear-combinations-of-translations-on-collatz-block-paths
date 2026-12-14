"""Exact short-word tests for recurrences and the reduction in kernelcost.tex.
No finite test checks the asymptotic Subspace Theorem.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm

s, lam = F(2, 3), F(81, 64)


def data(w):
    p, q, t = 1, 1, 0
    for bit in w:
        a, b = 81*3**bit, 64*2**bit
        p, q, t = a*p, b*q, a*t+(65+146*bit)*q
    return p, q, t


def c(w):
    p, _, t = data(w)
    return F(t, p)


def legal(w):
    p, q, t = data(w)
    x = [q + (-t * pow(p, -1, q)) % q]
    for bit in w:
        p, q, t = data((bit,))
        assert x[-1] % q == (15, 95)[bit]
        x.append((p*x[-1]+t)//q)
    return x


def compression():
    count = 0
    for d in range(1, 7):
        for u in product((0, 1), repeat=d):
            # A periodic continuation after a prefix, with polynomial
            # Q=3^k X^d - 2^k. The prefix does not have to resemble u.
            k = sum(u)
            for prefix in ((0, 1, 1), (1, 0, 0)):
                w = prefix + u*6
                n, h = len(prefix), 4*d-1
                x = legal(w)
                z = (-2**k * 3**d, 3**(k+d) * s**sum(w[:d]))
                assert z[1].denominator == 1
                assert len({z[0]*c(w[:j])+z[1]*c(w[d:d+j])
                            for j in range(n, n+h+1)}) == 1
                p, q, t = data(w[n:n+h])
                a = 64**d * 3**d
                def v(j):
                    return a * 3**k * lam**d * c(w[j:j+d])
                b = a * (3**k * lam**d - 2**k)
                left, right = v(n), v(n+h)
                assert all(z.denominator == 1 for z in (b, left, right))
                assert b*t == p*left-q*right
                assert p*(b*x[n]+left) == q*(b*x[n+h]+right)
                assert (b*x[n]+left) % q == 0
                assert max(b, left, right) <= 4*1458**d
                # Compression on a shortened prefix followed by an
                # arbitrary d-letter suffix, not assumed periodic.
                suffix = tuple(1-i for i in u)
                pp, qq, tt = data(suffix)
                whole = w[n:n+h]+suffix
                p2,q2,_ = data(whole)
                assert qq*b*c(whole) == qq*left - F(q2,p2)*(pp*right-b*tt)
                count += 1
    return count


def two_totals():
    count = 0
    for d in range(2, 6):
        for u in product((0, 1), repeat=d):
            k = sum(u)
            for n in (0, 2):
                w = (1, 0)[:n] + u*5
                x = legal(w)
                end = n+3*d
                f = [F(p,q) for p,q,_ in (data(w[:i]) for i in range(d+1))]
                def row(j):
                    return [fi*c(w[j:j+i]) for i,fi in enumerate(f)]
                def dot(a,b):
                    return sum(i*j for i,j in zip(a,b,strict=True))
                def total(j,v):
                    return dot(v,[x[i]+c(w[i:i+j]) for i in range(d+1)])
                z = [-2**k * 3**d]+[0]*(d-1)+[3**(k+d)*s**sum(w[:d])]
                r = row(end)
                v = [f[(i+1)%3]*r[(i+2)%3]-f[(i+2)%3]*r[(i+1)%3]
                     for i in range(3)] + [F(0)]*(d-2)
                scale = lcm(*(i.denominator for i in v))
                zz = [a+b*scale for a,b in zip(z,v)]
                assert z != zz and all(F(a).denominator == 1 for a in zz)
                assert total(n,z) == total(end,zz) != 0
                slope = dot(z,f)
                assert dot(zz,f) == slope != 0
                left = dot(z,row(n))/slope
                right = dot(zz,row(end))/slope
                y = -left
                den = lcm(left.denominator,right.denominator)
                for bit in w[n:end]:
                    p,q,t = data((bit,))
                    y = (p*y+t)/q
                    assert (den*y).denominator == 1
                assert y == -right
                count += 1
    return count


def extreme_null(rows, d):
    piv = {}
    for row in rows:
        for j in range(d+1):
            if not row[j]:
                continue
            if j not in piv:
                piv[j] = [x/row[j] for x in row]
                break
            row = [x-row[j]*y for x, y in zip(row, piv[j])]
    basis = []
    for j in range(d+1):
        if j in piv:
            continue
        v = [F(int(i == j)) for i in range(d+1)]
        for k in sorted(piv, reverse=True):
            v[k] = -sum(x*y for x, y in zip(piv[k], v))
        basis.append(v)
    if not any(v[0] for v in basis) or not any(v[-1] for v in basis):
        return None
    return next(q for q in (basis + [[x+y for x,y in zip(a,b)]
                                      for a in basis for b in basis])
                if q[0] and q[-1])


def extensions():
    cases, recurrent = 0, 0
    for d in range(1, 4):
        length = (d+1)*(d+2)//2
        for w in product((0, 1), repeat=length):
            cases += 1
            y = [s**sum(w[:i]) for i in range(length+1)]
            a = [v*(195+16*b) for v,b in zip(y, w)]
            q = extreme_null([a[i:i+d+1] for i in range(length-d)], d)
            if q is None:
                continue
            recurrent += 1
            # Continue with Q(X)(243-48X), then check a period.
            r = [243*x-48*z for x,z in zip(q+[0], [0]+q)]
            for j in range(length, length+2**d+d):
                y.append(-sum(x*t for x,t in zip(r,y[j-d:]))/r[-1])
            ratios = [b/a for a,b in zip(y,y[1:])]
            assert set(ratios) <= {1,s}
            p = next(i for i in range(1,2**d+1) if ratios[i:]==ratios[:-i])
            k = ratios[:p].count(s)
            g = gcd(k,p)
            b, e = p//g, k//g
            assert b <= d
            # Exact reduction of Q(s^(e/b)) modulo X^b-s^e.
            for j in range(b):
                assert sum(q[i]*s**(e*(i//b)) for i in range(j,d+1,b)) == 0
    return cases, recurrent


if __name__ == '__main__':
    for d in range(1,513):
        # The pigeonhole comparison after taking d-th roots.
        assert 212*(2*d+1)*3**(2*d) < 2**(8*(d+1))
        assert 211*3**(2*d)*2**(10*d) < 2**(24*d)
        assert max(4*3**(25*d), 20*3**(5*d)*243**(2*d)*2**(10*d)) < 2**(42*d)
    print('kernel compression on legal paths', compression())
    print('two distinct vectors at equal totals', two_totals())
    print('threshold words and recurrent cases', *extensions())
    print('PASS')

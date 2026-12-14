"""Independent exact tests for P08 Sections 3 and 4. Python 3.8+, stdlib.

The prescribed words have actual, very high positive starts.  The ladder
uses the exact ratio 8 with a scaled base M.  We test the algebra, not the
large-length hypotheses or the bounds for the final translation.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from math import gcd, prod
from random import Random

if not __debug__:
    raise RuntimeError("This checker requires assertions. Run without -O.")

s, lam = Q(2, 3), Q(81, 64)


def parity(letter):
    return (1,) * (4 + letter) + (0, 0)


class Orbit:
    def __init__(self, word):
        assert all(bit in (0, 1) for bit in word)
        self.w = tuple(word)
        # Lift one required input parity at a time. Changing the initial
        # value by stride shifts the current endpoint by the odd shift.
        start, y, stride, shift = 0, 0, 1, 1
        self.b = [0]
        for bit in self.w:
            self.b.append(self.b[-1] + bit)
            for odd in parity(bit):
                if y % 2 != odd:
                    start += stride
                    y += shift
                if odd:
                    y = 3*y + 1
                    shift *= 3
                y //= 2
                stride *= 2
        # Take the next positive lift and replay only elementary steps.
        self.x = [start + stride]
        for bit in self.w:
            x = self.x[-1]
            assert x > 0 and x % (64 << bit) == (15, 95)[bit]
            for odd in parity(bit):
                assert x % 2 == odd
                x = (3*x + 1 if odd else x) // 2
            self.x.append(x)
        assert self.x[-1] == y + shift
        self.C = lru_cache(None)(self._translation)
        self.S = lru_cache(None)(self._slope)

    def _slope(self, i, k):
        assert i >= 0 and k >= 0 and i+k <= len(self.w)
        b = self.b[i+k] - self.b[i]
        return Q(3**(4*k+b), 1 << (6*k+b))

    def _translation(self, i, k):
        # Compose elementary maps on this interval, independently of
        # the lifted orbit and of the increment and interpolation formulas.
        assert i >= 0 and k >= 0 and i+k <= len(self.w)
        num, p, d = 0, 1, 1
        for bit in self.w[i:i+k]:
            for odd in parity(bit):
                if odd:
                    num, p = 3*num + d, 3*p
                d *= 2
        c = Q(num, p)
        assert self.x[i] + c == self.x[i+k] / self.S(i, k)
        return c

    def X(self, v):
        return sum(a*self.x[i] for i, a in v.items())

    def F(self, v):
        return sum(a*self.S(0, i) for i, a in v.items())

    def U(self, v, k):
        return sum(a*self.C(i, k) for i, a in v.items())


def exact_int(n):
    assert n.denominator == 1
    return n.numerator


def v2(x):
    assert x
    def ord_int(n):
        return (n & -n).bit_length() - 1
    return ord_int(x.numerator) - ord_int(x.denominator)


def combine(a, v, b, w):
    z = {i: exact_int(a*v.get(i, 0) + b*w.get(i, 0)) for i in v.keys() | w.keys()}
    return {i: c for i, c in z.items() if c}


def bezout(q0, q1, bits):
    scale = 1 << bits
    a, b = (exact_int(q*scale) for q in (q0, q1))
    assert a and b
    g = gcd(a, b)
    u = pow(a // g, -1, abs(b // g))
    v = exact_int(Q(g-a*u, b))
    assert u*q0 + v*q1 == Q(g, scale)
    return u, v, Q(g, scale)


def det(cols, rows):
    assert len(rows) == len(cols)
    n = len(rows)
    ans = 0
    for perm in permutations(range(n)):
        inv = sum(perm[j] > perm[k] for j in range(n) for k in range(j+1, n))
        ans += (-1)**inv * prod(cols[perm[j]][r] for j, r in enumerate(rows))
    return ans


def sparse(name, M, lengths, source, expected):
    q = len(lengths)
    indices = [M*8**j for j in range(q+3)]
    D = indices[-1]
    word = source(D + max(lengths) + 1)
    p = Orbit(word)
    log_height = (p.x[0] + 3).bit_length()
    M_actual = 12 + log_height + (q + 2).bit_length()
    assert M < M_actual and min(lengths) < 120*D
    r = q + 1
    # Build each column and compare it to direct translation differences.
    matrix = {}
    for i in indices:
        scale = 6**i
        col = [scale*p.x[i]]
        for k in lengths:
            value = s**(p.b[i+k] - p.b[k] - p.b[i]) * (195 + 16*word[i+k])
            assert value == (p.C(i,k+1)-p.C(i,k))*243*p.S(0,k)
            col.append(exact_int(scale*value))
        matrix[i] = col

    # Maintain an invertible square minor. A nonsingular one-row
    # extension exists exactly when the new column raises the rank.
    pivots, rows, rel, scan = [], [], [], ""
    for n in indices:
        old = [matrix[i] for i in pivots]
        for row in range(r):
            if row not in rows and det(old + [matrix[n]], rows + [row]):
                pivots.append(n)
                rows.append(row)
                scan += "+"
                break
        else:
            scan += "-"
            d = det(old, rows)
            assert d
            c = {n: d}
            for j, i in enumerate(pivots):
                c[i] = -det(old[:j] + [matrix[n]] + old[j+1:], rows)
            assert all(sum(a*matrix[i][j] for i,a in c.items()) == 0 for j in range(r))
            v = {i: a*6**i for i,a in c.items() if a}
            assert p.X(v) == 0
            assert all(p.U(v,k) == p.U(v,k+1) for k in lengths)
            f = p.F(v)
            e = v2(d)-5*n-p.b[n]
            if name == "uniform-B":
                # For this homogeneous word, X=0 and sum(v)=0 force
                # F=0. Here the determinant estimate does not apply.
                assert not f and sum(v.values()) == 0 and abs(d)**7 > 2**(5*n)
            else:
                assert all(v2(a*p.S(0,i)) > e for i,a in v.items() if i != n)
                assert f and v2(f) == e and -6*n <= e < -4*n
            rel.append((n, v, f))

    assert scan == expected, (name, scan)
    assert len(rel) >= 2
    if name == "uniform-B":
        print(f"Scaled control: D={D} scan={scan} all {len(rel)} slopes zero (no Bezout step)")
        return len(rel), 0
    _, v, f = rel[0]
    n, w, g = rel[1]
    a, b, gamma = bezout(f, g, 6*n)
    z = combine(a, v, b, w)
    assert z.keys() <= set(indices) and len(z) <= q+3
    assert p.X(z) == 0 and p.F(z) == gamma > 0
    assert v2(gamma) == min(v2(f), v2(g))
    values = {}
    for k in lengths:
        assert p.U(z,k) == p.U(z,k+1)
        for j in (k,k+1):
            u = p.U(z,j)
            values[j] = u
            assert 3**(5*j) % u.denominator == 0
            assert u == 0 or v2(u) >= 6*j
            H = sum(t*p.S(0,i)*p.C(j,i) for i,t in z.items())
            assert u == (gamma*p.x[j] + H)/p.S(0,j)
    if name == "gapped":
        assert len(set(values.values())) == 2
    print(f"{name}: M={M} D={D} lengths={lengths} bits(x0)={p.x[0].bit_length()} "
          f"scan={scan} relations={len(rel)} nnz(z)={len(z)}")
    return len(rel), len(lengths)


def mixed(seed):
    def build(n):
        rng = Random(seed)
        return [rng.randrange(2) for _ in range(n)]
    return build


def ladders():
    # With w[3] = w[i+3] = w[i+4] = A the two increment rows
    # coincide at column i. Split the rows at column 512 in 'delayed'.
    def rank_two(n):
        w = mixed(17)(n)
        w[3] = 0
        for i in (1,8,64,512,4096):
            w[i+3:i+5] = [0,0]
        return w

    def delayed(n):
        w = rank_two(n)
        w[516] = 1
        return w
    cases = [
        ("single", 1, (9,), mixed(70), "++--"),
        ("double-base", 2, (21,), mixed(71), "++--"),
        ("adjacent", 1, (11,12), mixed(72), "+++--"),
        ("gapped", 1, (7,29), mixed(73), "+++--"),
        ("rank-two", 1, (3,4), rank_two, "++---"),
        ("uniform-B", 1, (3,4), lambda n:[1]*n, "++---"),
        ("delayed", 1, (3,4), delayed, "++-+-"),
    ]
    totals = [sparse(*case) for case in cases]
    print("Section 3:", len(cases), "legal ladders,", sum(a for a,b in totals),
          "relations,", sum(b for a,b in totals), "final prescribed increments")


def window():
    # The local lemmas use their full H=32. Only the subsequent assembly
    # is an auxiliary check with scaled K and L.
    H, K, L, h = 32, 32, 89, 4
    D = 32*K
    a = D-2*H
    word = mixed(304)(L+D+H-1)
    root = [1,0,0,1,1,0,1]
    word[:11] = root + [1,0,0,0]
    for shift, motif in ((0,root), (a,[0,1,0,1,1,1,0,0,1,0,1])):
        for j in range(3*H-1):
            word[L+shift+j] = motif[j % len(motif)]
    p = Orbit(word)

    def limit(v):
        return max(map(abs, v.values()))

    def local(offset, width, f):
        assert max(f) < width and limit(f) < 2**(2*H)
        start = L+offset
        for r in range(H):
            row = sum(c*s**(p.b[start+i+r]-p.b[start+i]) *
                      (195 + 16*word[start+i+r]) for i,c in f.items())
            assert not row
        value = sum(c*p.S(start,i) for i,c in f.items())
        assert abs(value) >= Q(1, 2**(14*H))
        return value

    def move(offset, width, f, value):
        B = [p.b[L+i]-p.b[i] for i in range(offset, offset+width)]
        m, M = min(B), max(B)
        v = {offset+i: c * 3**(B[i]-m) * 2**(M-B[i]) for i,c in f.items()}
        assert p.F(v) == p.S(0,offset)*Q(2**M,3**m)*s**(-B[0])*value
        assert len({p.U(v,L+r) for r in range(H+1)}) == 1
        return v

    # Supply explicit witnesses from repeated mixed words. No search
    # for a shortest witness and no pigeonhole estimate are needed here.
    f0, f1 = {0:2,1:-3,7:-2,8:3}, {0:3,1:2,11:-3,12:-2}
    F0, F1 = local(0,2*H,f0), local(a,2*H,f1)
    for offset, f, F in ((0,f0,F0), (a,f1,F1)):
        v = move(offset, 2*H, f, F)
        assert p.x[offset] >= 2**(22*H) and len(word) >= offset+2*H-1+L+H
        assert limit(v) < 2**(6*H) and abs(p.U(v,L)) < 2**(7*H)
        if p.X(v) < 0:
            v = {i:-c for i,c in v.items()}
        assert Q(p.x[offset], 2**(15*H)) <= p.X(v) < p.x[offset]*2**(9*H)
    print("Lemmas 4.1-4.2: 2 supplied mixed-word kernels, H=h=32, 33 lengths per move")

    assert K < 1024 and L < 2400*K
    short = {0:1,7:-1}
    v = move(0, 3*K//2, short, local(0,3*K//2,short))
    assert p.X(v)
    t = next(j for j in range(K-h) if p.U(v,j+1) != p.U(v,j))
    assert t == 3
    w = Counter()
    for i, c in v.items():
        j = i+t
        scale = exact_int(c * 3**(t+1-word[j]) * s**(p.b[j]-p.b[i]))
        w[j] -= scale * 81 * 3**word[j]
        w[j+1] += scale * 64 * 2**word[j]
    for k in (0,1,*range(L,L+h+1)):
        delta = p.U(v,t+k+1)-p.U(v,t+k)
        assert p.X(w)+p.U(w,k) == 81*3**(t+1)*lam**t * delta
    if p.X(w) < 0:
        w = {i:-c for i,c in w.items()}
    assert p.X(w) > 0 and not p.F(w)
    assert all(p.X(w)+p.U(w,L+r) == 0 for r in range(h+1))

    u0, u1, gamma = bezout(F0, p.S(L,a)*F1, 7*D)
    f = combine(u0, f0, u1, {a+i:c for i,c in f1.items()})
    vstar = move(0,D,f,gamma)
    z = combine(p.X(w), vstar, -p.X(vstar), w)
    assert p.X(z) == 0 and p.F(z) == p.X(w)*p.F(vstar) > 0
    assert max(z) < D and len({p.U(z,L+r) for r in range(h+1)}) == 1
    print(f"Scaled auxiliary assembly: K={K} L={L} h={h} t={t} nnz(z)={len(z)}")


if __name__ == "__main__":
    ladders()
    window()
    print("PASS: finite arithmetic only. No final translation size or sign test.")

"""Finite exact checks for sparse.tex, using only Python's standard library.
The examples test identities on legal high-input paths, not the
large-length positivity assertion at fixed low input.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm
from random import Random


def det(cols):
    if not cols:
        return 1
    return sum((-1)**j*c[0]*det([d[1:] for d in cols[:j]+cols[j+1:]])
               for j,c in enumerate(cols))


def bezout(a,b):
    x,y,u,v = 1,0,0,1
    while b:
        q = a//b
        a,b = b,a-q*b
        x,y,u,v = u,v,x-q*u,y-q*v
    return (x,y,a) if a>0 else (-x,-y,-a)


def order(n):
    if isinstance(n,F):
        return order(n.numerator)-order(n.denominator)
    return (n & -n).bit_length()-1


def sample(w,K):
    p,q,t = 1,1,0
    ps,qs = [1],[1]
    for c in w:
        p,q,t = p*81*3**c,q*64*2**c,t*81*3**c+q*(65+146*c)
        ps.append(p)
        qs.append(q)
    x = [(-t*pow(p,-1,q))%q+q]
    for c in w:
        y,r = divmod(81*3**c*x[-1]+65+146*c,64*2**c)
        assert not r and x[-1]%(64*2**c)==(15,95)[c]
        x.append(y)
    S = [F(p,q) for p,q in zip(ps,qs)]
    b = [sum(w[:i]) for i in range(len(w)+1)]
    def col(i):
        c = [F(x[i])]+[F(2,3)**(b[k+i]-b[k]-b[i])*(195+16*w[k+i]) for k in K]
        assert all((v*6**i).denominator==1 for v in c)
        return [int(v*6**i) for v in c]
    for I in combinations(range(10),len(K)+1):
        A = [col(i) for i in I]
        D = det(A)
        if D:
            break
    else:
        return False
    vectors,slopes = [],[]
    for j in (24,96):
        v = {j:D*6**j}
        for t,i in enumerate(I):
            v[i] = -6**i*det(A[:t]+[col(j)]+A[t+1:])
        f = sum(a*S[i] for i,a in v.items())
        assert order(D)+j-order(qs[j]) < -7*max(I)
        assert f and order(f)==order(D)+j-order(qs[j])
        vectors.append(v)
        slopes.append(f)
    Q = lcm(*(f.denominator for f in slopes))
    A,B = (int(f*Q) for f in slopes)
    u,v,g = bezout(A,B)
    assert g==gcd(A,B)
    z = {i:u*vectors[0].get(i,0)+v*vectors[1].get(i,0) for i in set().union(*vectors)}
    assert len(z)<=len(K)+3 and sum(a*x[i] for i,a in z.items())==0
    assert sum(a*S[i] for i,a in z.items())==F(g,Q)
    def target(k):
        return sum(a*(S[i]*x[i+k]/S[i+k]-x[i]) for i,a in z.items())
    for k in K:
        assert target(k)==target(k+1)
    return True


if __name__=='__main__':
    rng = Random(30051)
    K = (12,13,44,78)
    n = sum(sample([rng.randrange(2) for _ in range(176)],K) for _ in range(16))
    assert n>=12
    print('legal sparse vectors',n,'prescribed equalities',n*len(K))
    print('PASS')

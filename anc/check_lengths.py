"""Finite checks for interpolation, all lengths and the positive counts.

Run python3 -B check_lengths.py. Only the standard library is used.
Legal finite paths test the correction identities. The sparse inverse
test uses a legal high input to check exact interpolation and integrality,
without imposing the upper size bound for low inputs.
The tests do not assert that any long low-height legal path exists.
"""
from fractions import Fraction as F
from itertools import product
from math import lcm
from random import Random

s, lam = F(2,3), F(81,64)


def coeff(bit):
    return 81*3**bit,64*2**bit,65+146*bit


def path(w,x0=None):
    P,Q,t = 1,1,0
    for bit in w:
        p,q,b = coeff(bit)
        P,Q,t = p*P,q*Q,p*t+b*Q
    legal = x0 is None
    if legal:
        x0 = (-t*pow(P,-1,Q))%Q+Q
    x = [F(x0)]
    for bit in w:
        p,q,b = coeff(bit)
        if legal:
            assert x[-1].denominator==1 and x[-1] % q == (15,95)[bit]
        x.append((p*x[-1]+b)/q)
    return x


def S(w,i,k):
    return lam**k / s**sum(w[i:i+k])


def c(w,i,k):
    y = F()
    for bit in reversed(w[i:i+k]):
        p,q,b = coeff(bit)
        y = (b+q*y)/p
    return y


def X(x,z):
    return sum(x[i]*v for i,v in z.items())


def slope(w,z):
    return sum(S(w,0,i)*v for i,v in z.items())


def Z(w,x,z,k):
    return X(x,z)+sum(v*c(w,i,k) for i,v in z.items())


def add(z,y,a):
    for i,v in y.items():
        z[i] = z.get(i,0)+a*v


def edge(w,i):
    p,q,_ = coeff(w[i])
    return {i:-p,i+1:q}


def integerize(z):
    q = lcm(*(a.denominator for a in z.values()))
    return {j:int(a*q) for j,a in z.items()}


def checks():
    rng = Random(2905)
    count = [0,0]
    for rep in range(36):
        K,L,h = 8,35,3
        w = ((0,1) + tuple(rng.randrange(2) for _ in range(L-2))
             + (rep%2,)*11 + tuple(rng.randrange(2) for _ in range(4)) + (0,)*8)
        x = path(w)
        a,b,d = (s**sum(w[i:i+L]) for i in range(3))
        for branch in range(2):
            if not branch:
                v = integerize({0:b,1:-a})
            else:
                v = integerize({0:b*x[2]-d*x[1],
                                1:d*x[0]-a*x[2],2:a*x[1]-b*x[0]})
            assert slope(w,v) and bool(X(x,v)) == (branch==0)
            assert len({Z(w,x,v,k) for k in range(L,L+K+1)})==1
            if not branch:
                for t in range(K-h):
                    y = {}
                    for i,a0 in v.items():
                        scale = F(3**(t+1),3**w[i+t])*s**sum(w[i:i+t])
                        add(y,edge(w,i+t),a0*scale)
                    assert all(c0.denominator==1 for c0 in y.values())
                    assert slope(w,y)==0
                    for k in [0,1,L,L+h]:
                        delta = Z(w,x,v,k+t+1)-Z(w,x,v,k+t)
                        assert Z(w,x,y,k) == 81*3**(t+1)*lam**t*delta
                    count[0]+=1
            else:
                v1 = integerize({15:s**sum(w[16:16+L]),16:-s**sum(w[15:15+L])})
                y = {}
                add(y,v1,slope(w,v))
                add(y,v,-slope(w,v1))
                y = integerize(y)
                assert slope(w,y)==0 and X(x,y)
                assert len({Z(w,x,y,k) for k in range(L,L+h+1)})==1
                count[1]+=1
    return tuple(count)


def interpolation():
    # Determine a common integer clearing the two edge columns.
    C = lcm(65,211)
    for b0,b1,b2,b3 in product((0,1),repeat=4):
        for eta in (-1,0,1):
            p,q = 65+146*b0,65+146*b1
            r = F(3**b0,3)*(195+16*b2)
            t = F(3**b1,3)*(195+16*b3)*s**eta
            det = p*t-r*q
            if det:
                C = lcm(C,*((a/det).denominator for a in (p,q,r,t)))
    d,L = 64,70
    cases = 0
    for bit in range(2):
        q = 81*3**bit-64*2**bit
        target = -F(65+146*bit,q)
        for mismatch in range(0,13):
            w = ((bit,)*mismatch+(1-bit,)+(0,)*(L-1-mismatch)+(bit,)*(d+12))
            x = path(w)
            Q = 2**(6*d+sum(w[:d]))
            P = 3**(4*d+sum(w[:d]))
            a = pow(P,-1,Q)
            base = {d:a,0:(1-a*P)//Q}
            assert slope(w,base)==F(1,Q)
            targets = []
            for j in (L,L+4,L+10):
                def H(z):
                    return sum(val*S(w,0,i)*(c(w,j,i)+target) for i,val in z.items())
                z = {}
                add(z,base,C*q*6**d)
                e,g = edge(w,0),edge(w,max(1,mismatch))
                x1,x2,y1,y2 = X(x,e),X(x,g),H(e),H(g)
                det = x1*y2-x2*y1
                assert det
                b1,b2 = -X(x,z),-H(z)
                add(z,e,(b1*y2-b2*x2)/det)
                add(z,g,(x1*b2-y1*b1)/det)
                assert len(z)<=5 and all(a0.denominator==1 for a0 in z.values())
                assert X(x,z)==H(z)==0
                value = Z(w,x,z,j)
                assert value==slope(w,z)*(x[j]-target)/S(w,0,j)
                targets.append(value)
                cases+=1
            assert len(set(targets))==1 and targets[0]>0
    return cases


def constants():
    assert lam**3>2 and (3*lam)**40 < 2**77
    assert 3**200 < 2**317
    assert 1024*318 < 2**32 and 1536 < 2**16
    assert 2+F(1,32)+F(3,2)*F(77,40) < 5 < 6*F(7,8)
    assert 32*(6-F(317,200))-F(50,8)>134
    assert 507+32+1-800 < -225
    u = F(73,10000)
    assert u**2 > F(1,19200)
    assert 1/(1+26*u)>F(84,100)
    assert u+F(31,19200)<F(9,1000)
    assert u+F(7,19200)+F(225,2400)<F(103,1000)
    assert 12*u+F(2,19200)+F(32,2400)<F(1,9)
    assert F(507,2400)<F(212,1000)
    assert F(84,100)*F(330,1000)-F(103,1000)>F(17,100)
    assert F(84,100)*F(5991,1000)-F(103,1000)>F(49,10)


if __name__ == '__main__':
    constants()
    print('legal shifted edge and slope cancellation checks',checks())
    print('legal sparse interpolation checks',interpolation())
    print('PASS')

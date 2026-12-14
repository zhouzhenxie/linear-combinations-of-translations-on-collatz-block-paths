"""Exact checks for the terminal shift and normalized groups.

Finite examples only. The asymptotic density bounds use the Subspace
Theorem, not enumeration.
"""
from fractions import Fraction as F
from itertools import product
from math import prod

letter={"A":(81,64,65),"B":(243,128,211)}
def aff(word):
    P,D,t=1,1,0
    for w in word:
        p,d,r=letter[w]
        P,D,t=p*P,d*D,p*t+D*r
    return P,D,t

def legal(word):
    P,D,t=aff(word)
    x=[-t*pow(P,-1,D)%D+D]
    for w in word:
        p,d,r=letter[w]
        a,b=divmod(p*x[-1]+r,d)
        assert not b
        x.append(a)
    return x

def cost(word):
    P,D,t=aff(word)
    return F(P,D),F(t,P)

def val(q,p):
    assert q
    x,y=abs(q.numerator),q.denominator
    a=0
    while x%p==0:x//=p;a+=1
    while y%p==0:y//=p;a-=1
    return a

def part(q,S):
    return prod(F(p)**val(q,p) for p in S)

def examine(word,x,z,L):
    h=len(z)-1
    sl,c=zip(*(cost(word[:j]) for j in range(h+1)))
    windows=[cost(word[i:i+L])[1] for i in range(h+1)]
    A=sum(t*s for t,s in zip(z,sl))
    B=sum(t*s*cost(word[L:L+i])[1] for i,(t,s) in enumerate(zip(z,sl)))
    U=sum(t*(x[i]+windows[i]) for i,t in enumerate(z))
    S,_=cost(word[:L])
    assert U*S==A*x[L]+B
    den=aff(word[:h])[1]*aff(word[L:L+h])[0]
    assert den%A.denominator==den%B.denominator==0
    if U:
        assert U.denominator==3**max(0,-val(U,3))
    if not U or not A:return A,U,None
    y=-B/A
    assert U/A==(x[L]-y)/S
    for primes in ((2,3),(2,3,5,7,11,13)):
        mu=abs(U)/part(U,primes)
        assert mu.denominator==1 and all(mu.numerator%p for p in primes)
        assert mu==S*abs(U)/part(x[L]-y,primes)/part(A,primes)
    return A,U,y

checks=zero=degenerate=0
for n in range(3,10):
    for s in product("AB",repeat=n):
        word="".join(s)
        x=legal(word)
        p,d,t=letter[word[0]]
        for z in ((x[1],-x[0],0),(2,-1,3),(-p,d,0)):
            for L in (1,n-2):
                A,U,y=examine(word,x,z,L)
                checks+=1
                if sum(t*x[i] for i,t in enumerate(z))==0:
                    assert A and U
                    zero+=1
                if not A:
                    assert U==0 or y is None
                    degenerate+=1
assert (checks,zero,degenerate)==(6096,2032,2032)

# A fixed nonzero zero-boundary vector giving one class at many lengths.
word="AB"+"A"*55
x=legal(word)
z=(3*x[1]-2*x[2],2*x[2]-3*x[0],2*x[0]-2*x[1])
assert sum(t*x[i] for i,t in enumerate(z))==0
records=[examine(word,x,z,L) for L in range(2,len(word)-1)]
assert all(A and U and y==F(-65,17) for A,U,y in records)
assert len({U/A for A,U,y in records})==1
assert len({examine(word,x,[2*t for t in z],L)[1] for L in range(2,len(word)-1)})==1
# Test the first/last valuation shifts on this exact group.
n=len(records)-1
u0=x[2]+F(65,17)
u1=x[len(word)-2]+F(65,17)
assert val(u1,3)-val(u0,3)==4*n
assert val(u0,2)-val(u1,2)==6*n

# The numerical bound on natural upper density uses log2(3)<317/200.
assert 3**200<2**317
g=5*F(317,200)-7
assert g/(6+g)<F(1336,10000)
for b in range(1,100):
    for k in range(1,100):
        a=F(k,100)
        assert 1-b*(1-a)<=a**b
print("Terminal transport checks, zero boundary, degenerate",checks,zero,degenerate)
print("Lengths in one exact nonzero group",len(records))
print("Simultaneous group-count inequalities",99**2)

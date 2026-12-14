"""Finite identities used in the prefix mass argument. No asymptotic claims."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial, prod

if not __debug__:
    raise RuntimeError("Assertions required")

def valuation(n,p):
    assert n
    v=0
    while n%p==0:
        v+=1
        n//=p
    return v

def states(word):
    P=D=1
    t=0
    data=[(P,D,t)]
    for w in word:
        p,d,c=((81,64,65),(243,128,211))[w]
        P,D,t=P*p,D*d,t*p+D*c
        data.append((P,D,t))
    x=(-t*pow(P,-1,D))%D
    result=[]
    for i,(p,d,c) in enumerate(data):
        y,r=divmod(x*p+c,d)
        assert not r and y>0
        if i<len(word):
            assert (y%128==95 if word[i] else y%64==15)
        result.append((p,d,c,y))
    return result

counts=[0,0,0]
H=3
for word in product(range(2),repeat=5):
    rows=[]
    for P,D,t,x in states(word):
        for a in range(1,H+1):
            for b in range(-H,H+1):
                z=a*x+b
                if not z:continue
                joint=2**valuation(z,2)*3**valuation(z,3)
                prime=5**valuation(z,5)
                gamma=valuation(z,3)-valuation(a,3)-valuation(P,3)
                norm=Fraction(D*z,P*a)
                rows.append((P,D,t,x,a,b,z,joint,prime,gamma,norm))
    for row,nextrow in combinations(rows,2):
        P,D,t,x,a,b,z,joint,prime,gamma,norm=row
        Q,E,c,y,A,B,Z,other,extra,eta,new=nextrow
        p,d=Q//P,E//D
        T,rem=divmod(c-p*t,D)
        assert not rem
        R=d*a*Z-p*A*z
        assert R==a*A*T+d*a*B-p*A*b
        assert R*D*norm.denominator*new.denominator==Q*a*A*(
            new.numerator*norm.denominator-norm.numerator*new.denominator)
        if R==0:
            counts[1]+=1
            continue
        assert abs(R)<=8*p*H**2
        U=8*H**3*3**abs(gamma-eta)
        assert min(joint,other)<=U**5
        assert min(prime,extra)<=U
        counts[0]+=1
        counts[2]+=gamma==eta
assert min(counts)>0
print("Distinct pairs, coincidences, ternary ties",*counts)

def det(matrix):
    n=len(matrix)
    result=0
    for perm in permutations(range(n)):
        sign=(-1)**sum(perm[i]>perm[j] for i,j in combinations(range(n),2))
        result+=sign*prod(matrix[i][perm[i]] for i in range(n))
    return result

bases=choices=0
for d in range(2,5):
    for r in range(1,d):
        for bits in product(range(2),repeat=d*r):
            coordinates=[bits[i*r:i*r+r] for i in range(d)]
            local=[coordinates[0]]
            for i in range(1,d):
                local.append(tuple(x-y for x,y in zip(coordinates[i],coordinates[i-1])))
            for idx in combinations(range(d),r):
                pivot=det([coordinates[i] for i in idx])
                if not pivot: continue
                bases+=1
                ranges=[range(i+1,j+1) for i,j in zip((-1,)+idx,idx)]
                total=valid=0
                for selected in product(*ranges):
                    v=det([local[j] for j in selected])
                    total+=v
                    if v:
                        valid+=1
                        # Unrounded telescoping with G_i = i^2, log x_0 = 1.
                        arch=sum(1 if j==0 else -(j-1)**2 for j in selected)
                        finite=sum(i*i for i in idx)
                        assert arch+finite<=1+idx[-1]**2
                assert valid and total==pivot
                choices+=valid
print("Restricted bases and independent interval choices",bases,choices)

for k in range(2,101):
    K=2**(6*k)*k**3
    # Twice the logarithmic minor bound, overestimating log_2 k by k.
    assert 2*factorial(k).bit_length()+k*k*4**k<=K
    assert 20*(k+3)<=100*k
    loss=Fraction(4*k,100*k**4)
    assert -Fraction(1,k*k)+loss<0
    assert (-Fraction(1,k)+loss)/k<=-Fraction(100*k,200*k**3)
    assert 100*k*K>200*k**4
print("Rounding and minor bounds k=2,...,100")

# The growing-prime corollary uses the same integer shifts after conversion.
converted=zero=0
for word in product(range(2),repeat=6):
    data=states(word)
    def C(i,j):
        p,d,t,_=data[i]
        q,e,u,_=data[j]
        return Fraction(u-t*(q//p),d*(q//p))
    for j in range(1,5):
        P,D,t,X=data[j]
        vectors=list(product(range(-1,2),repeat=3))
        vectors.append((data[1][3],-data[0][3],0))
        for vector in vectors:
            S=[Fraction(p,d) for p,d,t,x in data[:3]]
            A=sum(v*s for v,s in zip(vector,S))
            B=sum(v*s*C(j,j+i) for i,(v,s) in enumerate(zip(vector,S)))
            U=sum(v*(data[i][3]+C(i,i+j)) for i,v in enumerate(vector))
            scale=data[2][1]*(data[j+2][0]//P)
            assert U==Fraction(D,P)*(A*X+B)
            assert (scale*A).denominator==(scale*B).denominator==1
            if not A or not U:continue
            z=int(scale*A)*X+int(scale*B)
            assert Fraction(z,1)/U==Fraction(scale*P,D)
            for p in (5,7,11):
                assert valuation(z,p)==valuation(U.numerator,p)-valuation(U.denominator,p)
            converted+=1
            zero+=sum(v*data[i][3] for i,v in enumerate(vector))==0
assert zero
print("Converted affine observations and zero boundary sums",converted,zero)

from math import comb
for m in range(2,10):
    for M in range(21):
        for eta in (Fraction(1,4),Fraction(1,100)):
            tau=eta/(100*m*m*(M+3))
            assert m*(M+3)*tau<=eta/(100*m)
            R=int(3*m/tau)
            assert comb(R+m*M,m*M).bit_length()<=R+m*M+1
            assert (-eta+eta/(100*m))/m<=-eta/(2*m)
print("Composition and grid estimates m=2,...,9, M=0,...,20")

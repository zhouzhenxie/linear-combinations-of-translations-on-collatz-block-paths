"""Section 2. Exact enumeration of rank events and independent legal lifts.

No experiment below estimates the asymptotic limit. The large test words
use the actual theorem range, not a shortened L. Python standard library.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O")
lam=Q(81,64)
s=Q(2,3)

def count(w):
    values=[0]
    for bit in w:
        values.append(values[-1]+bit)
    return values

def entries(w):
    b=count(w)
    return [s**b[i]*(195+16*bit) for i,bit in enumerate(w)]

def pivots(rows):
    a=[[Q(x) for x in row] for row in rows]
    used=[]
    for j in range(len(a[0])):
        i=len(used)
        r=next((r for r in range(i,len(a)) if a[r][j]),None)
        if r is None:
            continue
        used.append(j)
        a[i],a[r]=a[r],a[i]
        for k in range(i+1,len(a)):
            q=a[k][j]/a[i][j]
            a[k]=[x-q*y for x,y in zip(a[k],a[i])]
    return used

def det(a):
    # Fraction-free elimination with pivoting.
    a=[row.copy() for row in a]
    sign=last=1
    for j in range(len(a)-1):
        k=next((k for k in range(j,len(a)) if a[k][j]),None)
        if k is None:
            return 0
        if j!=k:
            sign=-sign
            a[k],a[j]=a[j],a[k]
        for i in range(j+1,len(a)):
            for r in range(j+1,len(a)):
                a[i][r],rem=divmod(a[i][r]*a[j][j]-a[i][j]*a[j][r],last)
                assert rem==0
        last=a[j][j]
    return sign*a[-1][-1]

def ranks():
    # For each terminal sequence, test recurrences with every possible
    # degree d. Test the extra initial row by exact conditional counting.
    samples=0
    for h,t in [(1,2),(2,2),(3,1)]:
        n=h+1+t
        left=[(entries(w),2**(n-sum(w))) for w in product((0,1), repeat=n)]
        bad=bad_w=0
        for w in product((0,1), repeat=n+h):
            a=entries(w)
            rows=[a[j:j+n] for j in range(h+1)]
            if len(pivots(rows))<=h:
                bad+=1
                bad_w+=2**(n+h-sum(w))
            cuts=[a[j:j+h] for j in range(h)]
            d=next((d for d in range(h) if len(pivots([r[:d+1] for r in cuts]))<d+1),h)
            assert d>=0
            fails=[wt for row,wt in left if len(pivots(rows+[row]))==len(pivots(rows))]
            assert len(fails)*2**t<=2**n
            assert sum(fails)*3**t<=3**n*2**t
            samples+=len(left)
        assert bad*2**t<=2**(n+h)
        assert Q(bad_w,3**(n+h))<=2*Q(2,3)**t
    print("Exact initial/terminal row tests",samples)
    for N in range(1,11):
        assert sum(comb(N,b)*2**(N-b) for b in range(N+1))==3**N

def integral(x):
    assert x.denominator==1
    return x.numerator

def one(h,t,den,generator):
    n=h+1+t
    L=36*n*n
    N=L+n+h
    w=tuple(int(generator.randrange(den)==0) for _ in range(N))
    b=count(w)
    u=w[L:]
    bp=count(u)
    rows=[entries(w[:n])]+[entries(u)[j:j+n] for j in range(h+1)]
    chosen=pivots(rows)
    if len(chosen)<h+2:
        return False
    # Compare the rescaled Cramer solution directly to C_i computed
    # by composing the individual affine maps, including the long middle.
    D=max(abs(bp[r+i]-bp[r]-b[i]) for i in range(n) for r in range(h+1))
    M=[[integral(6**D*s**(-b[i]-(bp[j-1] if j else 0))*row[i])
        for i in chosen] for j,row in enumerate(rows)]
    rhs=[0]+[integral(6**D*2**(7*h)*lam**j*s**(-bp[j])) for j in range(h+1)]
    value=det(M)
    assert value
    z=[0]*(n+1)
    for k,i in enumerate(chosen):
        a=[row.copy() for row in M]
        for row,v in zip(a,rhs):
            row[k]=v
        d=det(a)*(1 if value>0 else -1)
        z[i]-=243*d
        z[i+1]+=(192 if w[i]==0 else 128)*d
    p=1
    c=0
    shift=0
    sub={}
    for j,bit in enumerate(w,1):
        a,d,e=(81,6,65) if not bit else (243,7,211)
        p,c,shift=a*p,a*c+(e<<shift),shift+d
        if j<=n or j>=L:
            sub[j]=(p,c,shift)
    sub[0]=(1,0,0)
    # Independently lift by solving the single final congruence.
    x=-c*pow(p,-1,1<<shift)%(1<<shift)
    assert x>0
    states=[x]
    for j,bit in enumerate(w):
        y=states[-1]
        assert y%(128 if bit else 64)==(95 if bit else 15)
        states.append((243*y+211)//128 if bit else (81*y+65)//64)
    assert sum(v*y for v,y in zip(z,states))==0
    assert sum(v*Q(sub[i][0],1<<sub[i][2]) for i,v in enumerate(z))==0
    cand=Q(2**(6*L+b[L]+7*h)*abs(value),3**(4*L+b[L]))
    assert 0<cand<1
    for k in range(L,L+h+1):
        term=Q(0)
        for i,v in enumerate(z):
            if not v:
                continue
            p0,c0,e0=sub[i]
            p1,c1,e1=sub[i+k]
            # Compose the long prefix with the inverse of the short one.
            term+=v*Q(c1*p0-c0*p1,p1<<e0)
        assert term==cand
    assert max(map(abs,z)).bit_length()<=12*n*n
    return True

if __name__=="__main__":
    ranks()
    g=Random(81364)
    for den in [2,3]:
        ok=sum(one(h,3,den,g) for h in range(1,6) for _ in range(2))
        assert ok>=1
        print('B probability 1/'+str(den), 'full-rank legal witnesses',ok,'of 10')

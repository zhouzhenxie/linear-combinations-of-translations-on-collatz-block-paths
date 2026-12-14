"""Finite tests for the local products, stars and scale bookkeeping."""
from itertools import product, combinations
from fractions import Fraction as F
from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions.")

def order(x,p):
    assert x
    n=0
    while x%p==0:
        x//=p
        n+=1
    return n

def determinant(A):
    B=[list(r) for r in A]
    d=len(A)
    old=sign=1
    for i in range(d-1):
        if not B[i][i]:
            j=next(j for j in range(i+1,d) if B[j][i])
            B[i],B[j]=B[j],B[i]
            sign=-sign
        for j in range(i+1,d):
            for k in range(i+1,d):
                num=B[i][i]*B[j][k]-B[j][i]*B[i][k]
                B[j][k],r=divmod(num,old)
                assert not r
        old=B[i][i]
    return sign*B[-1][-1]

def check_tree(d,nodes,anchor):
    rows=[]
    for a in nodes:
        if a==anchor: continue
        rows.append([int(j<a)-int(j<anchor) for j in range(d)])
    for a in range(d+1):
        if a not in nodes:
            j=a if a<min(nodes) else a-1
            rows.append([int(i==j) for i in range(d)])
    assert len(rows)==d and abs(determinant(rows))==1

trees=0
for d in range(1,9):
    for m in range(2,d+2):
        for nodes in combinations(range(d+1),m):
            for a in nodes:
                check_tree(d,nodes,a)
                trees+=1
print("Unimodular star extensions",trees)

table={'A':(81,64,65),'B':(243,128,211)}
def walk(word):
    P=D=1
    t=0
    L=[(P,t,D)]
    for c in word:
        p,d,b=table[c]
        t,P,D=p*t+D*b,P*p,D*d
        L.append((P,t,D))
    x=(-t*pow(P,-1,D))%D
    states=[]
    for i,(p,c,d) in enumerate(L):
        y,r=divmod(p*x+c,d)
        assert not r and y>0
        if i<len(word):
            assert y%table[word[i]][1]==(15 if word[i]=='A' else 95)
        states.append(y)
    return L,states

def excess(points):
    return sum(v for i,v in points)-max((v for i,v in points),default=0)

def tree_sum(points,width):
    cost=0
    while any(i for i,v in points):
        groups={}
        for i,v in points:
            groups.setdefault(i//width,[]).append((i,v))
        cost+=sum(excess(g) for g in groups.values())
        points=[(key,max(v for i,v in g)) for key,g in groups.items()]
    return cost

pairs=ties=empty=0
for word in product('AB',repeat=6):
    L,x=walk(word)
    data=[]
    for p in (5,7,11):
        same={}
        for i,X in enumerate(x):
            v,a,b=max((order(a*X+b,p),a,b) for a in range(1,5)
                      for b in range(-4,5) if a*X+b)
            P,_,D=L[i]
            node=F(D,P)*(X+F(b,a))
            same[node]=max(same.get(node,(-1,)),(v,i,a,b))
        local=[]
        for node,(v,i,a,b) in same.items():
            data.append((node,p,v,i,a,b))
            local.append((i,v))
        assert all(tree_sum(local,m)==excess(local) for m in (2,3,4,5))
    A=prod(a for node,p,v,i,a,b in data)
    reps={node:(i,a,b) for node,p,v,i,a,b in data}
    ties+=len(data)-len(reps)
    obs=sorted((i,node,a,b) for node,(i,a,b) in reps.items())
    Q=L[obs[-1][0]][0]
    assert obs[0][0]==0
    V={node:int(A*Q*node) for node in reps}
    for node,p,v,i,a,b in data:
        assert A*Q*node==V[node] and order(V[node],p)>=v
    T=1
    for k,(i,u,a,b) in enumerate(obs):
        P,t,D=L[i]
        for l,(j,v,c,e) in enumerate(obs[k+1:],k+1):
            P2,t2,D2=L[j]
            p,d=P2//P,D2//D
            r,rem=divmod(t2-t*p,D)
            assert not rem
            n=A*(r+d*F(e,c)-p*F(b,a))
            assert n and n.denominator==1 and abs(n)<=24*A*p
            U=V[v]-V[u]
            assert U==D*(Q//P2)*n
            if i==j:empty+=1
            if l==k+1:
                T*=abs(U)//(2**order(U,2)*3**order(U,3))
            pairs+=1
    assert T<=(24*A)**(len(obs)-1)*Q
print("Node pairs, empty-word pairs, merged labels",pairs,empty,ties)
assert ties and empty
for D in range(2,101):
    K=2**(6*D)*D**3
    # d! <= d^d and log_2 d <= d.
    assert 2*D**2+4**D*D**2<=K
    assert 2**(16*D)*D**10>2*D*(K+3+D+1)
    assert 20*(D//2+3)<=100*D
    assert 9-F(23,2)+F(4*D,100*D)<-2
print("Scale inequalities D=2,...,100")

cases=copies=0
for w in product('AB',repeat=6):
    L,x=walk(w+('A',))
    D=L[-1][2]
    x0=x[0]+D*((911-x[0])*pow(D,-1,243)%243)
    assert x0%3888==911
    X=[]
    for p,t,d in L[:7]:
        xi=(p*x0+t)//d
        assert xi%3888==911
        X.append(127*(115*xi+211)//3888)
    for j,c in enumerate(w):
        p,d,b=table[c]
        assert d*X[j+1]-p*X[j]==127*(c=='A')
    for i,j in combinations(range(1,7),2):
        p=L[j][0]//L[i][0]
        d=L[j][2]//L[i][2]
        assert d*(X[j]-12)>p*(X[i]-10)
        for r in range(i):
            for s in range(j):
                repeated=p*(X[i]-X[r])==d*(X[j]-X[s])
                assert repeated==(s-r==j-i and w[r:s]==w[i:j])
                if repeated:
                    assert s and w[s-1]==w[j-1]
                    copies+=1
                cases+=1
assert copies
print("Source comparisons and copies",cases,copies)

legal_pairs=suffix_tests=0
for w in product('AB',repeat=6):
    for i in range(6):
        starts=set(range(1,301))
        P=D=1
        u=0
        for c in w[i:]:
            p,b,t=table[c]
            u,P,D=p*u+127*D*(c=='A'),p*P,b*D
            starts.add((-u*pow(P,-1,D)-1)%D+1)
        for y in starts:
            n,d=y,1
            for j,c in enumerate(w[i:],i+1):
                p,b,t=table[c]
                n,d=p*n+127*d*(c=='A'),d*b
                if n%d:continue
                z=n//d
                assert (64*z-127)%81==0 if c=='A' else z%243==0
                legal_pairs+=1
                a=q=1
                offset=0
                for k in range(1,j-i+1):
                    cc=w[j-k]
                    p,b,t=table[cc]
                    offset,a,q=b*offset+a*127*(cc=='A'),a*p,q*b
                    assert z*64**k>=81**k
                    assert (q*z-offset)%a==0
                    suffix_tests+=1
assert suffix_tests>legal_pairs>0
print("Integral shifted target images and suffixes",legal_pairs,suffix_tests)

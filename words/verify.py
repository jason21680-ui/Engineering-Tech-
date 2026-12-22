"""CPython 3.12.16. Run python verify.py, assertions enabled. Keys 0,-22,22 mean through 30, through 22, exactly 22. Signed counts use both signs. Simulation uses one shared seed."""
from itertools import permutations
from functools import cache
from math import comb, factorial as F
from collections import Counter
parts=[(a,b,22-a-b) for a in range(1,8) for b in range(a,(22-a)//2+1)]
assert len(parts)==40
assert [(a,b,c) for a,b,c in parts if (a-1)*(b-1)*(c-1)==132]==[(3,7,12)]
print("Partitions:",len(parts))
# Edges 0,1,2 internal; 3,4,5 cross. H2 is present only at state {3,4,5}.
print("Orders with H2:",sum(set(p[:3])=={3,4,5} for p in permutations(range(6))))
# Anchor one named A. Count color words by remaining inventory and last color.
@cache
def words(rem,last):
    if not sum(rem):
        return Counter({(int(last==0),-int(last==1)):1})
    out=Counter()
    for j,n in enumerate(rem):
        if not n: continue
        r=list(rem); r[j]-=1
        delta=int((last,j)==(0,1))-int((last,j)==(1,0))
        for (d,f),v in words(tuple(r),j).items():
            out[d+int(last==j),f+delta]+=v
    return out
from itertools import product
from math import prod
# P=1-det(I-M); terms (inventory, d, f, coefficient)
P=[]
for v in product(range(2),repeat=3):
    for d,f,w in [[],[(1,0,1)],[(0,0,1),(2,0,-1)],[(3,0,1),(1,0,-3),(0,1,1),(0,-1,1)]][sum(v)]:
        P.append((v,d,f,w))
@cache
def trace(t):
    z=Counter()
    for v,d,f,w in P:
        r=tuple(x-y for x,y in zip(t,v))
        if min(r)<0:continue
        if not sum(r): z[d,f]+=sum(t)*w
        else:
            for (i,j),q in trace(r).items(): z[i+d,j+f]+=w*q
    assert min(z.values(),default=0)>=0
    return +z
def formula(t,d,f,linear=None):
    """Last-exit count; optionally add cuts at every transition."""
    a,b,c=t; r=abs(f); s=0
    for i in range(min(a,d)+1):
        for j in range(min(b,d-i)+1):
            h=d-i-j
            u,v,w=a-i-r,b-j-r,c-h-r
            if min(u,v,w)<0 or (u+v+w)%2:continue
            l=(u+v+w)//2
            x,y,z=l-w,l-u,l-v
            if min(x,y,z)<0:continue
            tree=(x+r)*(y+r)+z*y+z*(x+r)
            if not tree:continue
            den=prod(F(q) for q in (i,j,h,x,y,z,x+r,y+r,z+r))
            num=tree*prod(F(q)*F(q-1) for q in t)
            assert num%den==0
            L=num//den; s+=L
            if linear is not None:
                linear[d-1,f]+=d*L
                linear[d,f-1]+=L*(x+max(0,f))
                linear[d,f+1]+=L*(x+max(0,-f))
                linear[d,f]+=L*(sum(t)-d-2*x-r)
    return s
counts=Counter()
assert __debug__, "Run without -O"
@cache
def openword(rem,last):
    """Linear words; 3 denotes no previous symbol."""
    if not sum(rem):return Counter({(0,0):1})
    out=Counter()
    for j,v in enumerate(rem):
        if v:
            left=list(rem);left[j]-=1
            for (d,f),q in openword(tuple(left),j).items():
                out[d+int(last==j),f+int((last,j)==(0,1))-int((last,j)==(1,0))]+=q
    return out
for n in range(3,31):
 for a in range(1,n//3+1):
  for b in range(a,(n-a)//2+1):
    c=n-a-b;t=(a,b,c)
    h=words((a-1,b,c),0)
    scale=F(a-1)*F(b)*F(c)
    assert sum(h.values())*scale==F(n-1)
    assert all(v*n%a==0 for v in h.values())
    assert {key:v*n//a for key,v in h.items()}==dict(trace(t))
    S=sum(q*(q-1) for q in t)
    assert set(j for i,j in h)==set(range(-a,a+1))-({0} if n==3 else set())
    T=sum(q*(q-1)**2 for q in t)
    assert sum(i*(i-1)*v for (i,j),v in h.items())*(n-1)*(n-2)==(S*S-2*T)*sum(h.values())
    assert sum(i*j*v for (i,j),v in h.items())==0
    paths=Counter()
    for j in range(-a,a+1):
        for i in range(n):
            assert formula(t,i,j,paths)==scale*h[i,j]
    assert dict(+paths)=={key:v*a*scale for key,v in openword(t,3).items()}
    assert sum(i*v for (i,j),v in h.items())*(n-1)==S*sum(h.values())
    assert sum(j*j*v for (i,j),v in h.items())*(n-1)*(n-2)==2*a*b*c*sum(h.values())
    for m in {0,n, -22 if n<=22 else 0}:
        counts[m,'triples']+=1;counts[m,'cells']+=len(h)
    for f in range(-a,a+1):
        r=abs(f); k=a+b-r
        if t==(1,1,1) and f==0:continue
        d=c-k if c>=k else (k-c)%2
        assert d==min(i for i,j in h if j==f)
        assert formula(t,d,f)==h[d,f]*scale
        if c>=k: assert h[d,f]*scale==comb(a,r)*comb(b,r)*F(r)*F(k-1)*F(c)*comb(c-1,k-1)
        for m in {0,n, -22 if n<=22 else 0}:
            counts[m,'signed']+=1
            if c<k:counts[m,'low']+=1;counts[m,'nonneg']+=int(f>=0)
    if t==(3,7,12):
        print('d marginal',sorted((i,sum(v for (d,j),v in h.items() if d==i)*n//a) for i in set(d for d,j in h)))
print({k:v for k,v in counts.items() if k[0] in (0,22,-22)})
# Reproducible shuffle diagnostic, exact integer cutoff 5991465/1000000.
import random,statistics as st
rng=random.Random(3712)
for n in (1000,10000,100000):
    a,b=n*3//22,n*7//22;c=n-a-b
    S=sum(x*(x-1) for x in (a,b,c));T=sum(x*(x-1)**2 for x in (a,b,c))
    V=S*(n-1)*(n-2)+(S*S-2*T)*(n-1)-S*S*(n-2)
    W=2*a*b*c
    D=[];G=[];hits=0;w=[0]*a+[1]*b+[2]*c
    for _ in range(500):
        rng.shuffle(w);d=f=0
        for i,j in zip(w,w[1:]+w[:1]):
            d+=i==j;f+=(i==0 and j==1)-(i==1 and j==0)
        D.append(d);G.append(f)
        hits+=10**6*(n-2)*(((n-1)*d-S)**2*W+f*f*(n-1)*V)<=5991465*V*W
    print(n,hits,'of 500; sums D,F,D2,F2,DF:',sum(D),sum(G),sum(x*x for x in D),sum(x*x for x in G),sum(x*y for x,y in zip(D,G)))

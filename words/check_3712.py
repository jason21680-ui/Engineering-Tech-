"""Python 3.9+, standard library. Run without -O."""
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
for a,b,c in [(a,b,c) for a,b,c in parts if c>=a+b]:
    h=words((a-1,b,c),0)
    scale=F(a-1)*F(b)*F(c)
    assert sum(h.values())*scale==F(21)
    for f in range(-a,a+1):
        r=abs(f); k=a+b-r
        d=min(i for i,j in h if j==f)
        assert d==c-a-b+r
        count=h[d,f]*scale
        assert count==comb(a,r)*comb(b,r)*F(r)*F(k-1)*F(c)*comb(c-1,k-1)
        if (a,b,c)==(3,7,12): print(f,d,count)
print("Dominant partitions checked:",sum(c>=a+b for a,b,c in parts))

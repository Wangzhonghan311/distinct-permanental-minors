"""Enumerate orders 2,3 only, all unordered positions, matrices and independent copies."""
from itertools import permutations, product, combinations
from collections import Counter
from fractions import Fraction as F
from math import prod, comb

def check(ok, tag):
    if not ok: raise ValueError(tag)

def per(z, pos, side):
    return sum(prod(z[pos[r*side+c]] for r,c in enumerate(s)) for s in permutations(range(side)))

def test(m, x, y, fault=''):
    n=m-1
    i,j=divmod(x,m)
    k,l=divmod(y,m)
    ix=range(m*m)
    a=[r for r in ix if r//m!=i and r%m!=j]
    b=[r for r in ix if r//m!=k and r%m!=l]
    d=([k*m+s for s in range(m) if s!=j] if i!=k else
       [s*m+l for s in range(m) if s!=i])
    if fault=='shared entry': d[0]=next(iter(set(a)&set(b)))
    check(len(set(d))==n and set(d)<=set(a)-set(b),'exclusive block')
    counts=Counter()
    p=0
    mean_sq=0
    equal3=0
    zero=0
    cases=0
    copies=list(product(range(2),repeat=n))
    other=[r for r in ix if r not in d]
    for out in product(range(2),repeat=len(other)):
        base=dict(zip(other,out))
        V=per(base,b,n)
        same=0
        for orig in copies:
            z={**base,**dict(zip(d,orig))}
            U=per(z,a,n)
            same+=U==V
            for new in copies:
                if fault=='reuse copy': new=orig
                w={**base,**dict(zip(d,new))}
                Up=per(w,a,n)
                check(V==per(w,b,n),'other minor changed')
                delta=z.copy()
                for idx in d: delta[idx]=z[idx]+(1 if fault=='sum' else -1)*w[idx]
                val=per(delta,a,n)
                check(val==U-Up,'multilinearity')
                counts[tuple(delta[r] for r in a)]+=1
                zero+=val==0
                equal3+=U==V==Up
                cases+=1
        p+=same*len(copies)
        mean_sq+=same**2
    # Compare the *full joint law* against the product measure.
    mass={-1:1,0:2,1:1}
    check(len(counts)==3**n*2**(n*n-n),'joint support')
    for tup,v in counts.items():
        f=prod(F(mass[val],4) if idx in d else F(1,2) for idx,val in zip(a,tup))
        check(F(v,cases)==f,'joint mass')
    check(cases==2**(m*m+n) and mean_sq==equal3 and p*p<=cases*mean_sq and mean_sq<=zero,'conditional chain')
    rel='same row' if i==k else ('same column' if j==l else 'neither')
    return rel,tuple(F(w,cases) for w in (p,mean_sq,zero)),cases

for m in (2,3):
    buckets=Counter()
    total=0
    for x,y in combinations(range(m*m),2):
        rel,prob,cases=test(m,x,y)
        buckets[rel,prob]+=1
        total+=cases
    check(sum(buckets.values())==comb(m*m,2),'all position pairs')
    print('m=',m,'pairs=',sum(buckets.values()),'matrix-copy-pair cases=',total)
    for (rel,prob),count in sorted(buckets.items()):
        print(rel,count,'Pr[collision], E[r^2], Pr[diff=0]:',*(str(a) for a in prob))
for fault in ('shared entry','reuse copy','sum'):
    try: test(3,0,4,fault)
    except ValueError as ex: print('rejected',fault,':',ex)
    else: raise RuntimeError('undetected mutation')
print('PASS (finite checks of the reduction only, HKS is an external theorem)')

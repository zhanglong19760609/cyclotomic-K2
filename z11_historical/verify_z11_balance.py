#!/usr/bin/env python3
"""Reconstruct and verify C8 using exact integer interval arithmetic.
NumPy is used ONLY to propose shifts. --replay verifies CSV without NumPy.
"""
import itertools, csv, math, sys, time
from pathlib import Path
from verify_z11_partial import require
S=10**18
A=(5,3,4,2)
# 2cos(2pi*j/11), j=1..5, strictly decreasing, one root in each interval.
# rational brackets (denominator 10) with sign changes; five roots exhaust degree 5.
BRACKETS=((16,17),(8,9),(-3,-2),(-14,-13),(-20,-19))
def poly_num(a):
    # S^5 * P(a/S)
    return a**5+a**4*S-4*a**3*S**2-3*a*a*S**3+3*a*S**4+S**5

def isolate():
    out=[]
    for lo,hi in BRACKETS:
        l,h=lo*S//10,hi*S//10; sl=poly_num(l);sh=poly_num(h)
        require(sl*sh<0,'root bracket')
        while h-l>1:
            m=(l+h)//2;v=poly_num(m)
            if v==0:l=h=m;break
            if sl*v>0:l=m;sl=v
            else:h=m
        out.append((min(abs(l),abs(h)),max(abs(l),abs(h))))
    return out

def fourth_floor(n):return math.isqrt(math.isqrt(n))
def bounds():
    roots=isolate();b=[]
    for l,h in roots:
        # scaled fourth root of |root|; integer outward rounding.
        a=fourth_floor(l*S**3); z=fourth_floor(h*S**3)+1
        require(a>0 and a**4<=l*S**3 and z**4>=h*S**3,'fourth root')
        b.append((a,z))
    upper={}
    for k in range(1,6):
        for i,a in enumerate(A):
            j=(k*a)%11;j=min(j,11-j)
            l,h=b[j-1]
            for e in range(-8,9):
                if e==0:v=S
                elif e>0:
                    den=S**(e-1);v=(h**e+den-1)//den
                else:
                    den=l**(-e);v=(S**(1-e)+den-1)//den
                upper[k,i,e]=v
    return upper

VERT=list(itertools.product((0,1),repeat=4));BOX=list(itertools.product(range(8),repeat=4))
def exact_check(rows):
    upper=bounds();seen=set();maxnum=0; vertices=0
    for nu,m in rows:
        require(nu in BOX and nu not in seen and m in VERT,'invalid box or shift');seen.add(nu)
        for v in VERT:
            e=[nu[i]+v[i]-8*m[i] for i in range(4)]
            total=sum(math.prod(upper[k,i,e[i]] for i in range(4)) for k in range(1,6))
            require(total*1000 < 5*1841*S**4,f'failed vertex {nu} {m} {v}')
            maxnum=max(maxnum,total);vertices+=1
    require(len(seen)==4096 and vertices==65536,'incomplete cover')
    return maxnum,vertices

def propose():
    import numpy as np
    L=np.log(np.abs(2*np.cos(2*np.pi*np.arange(1,6)[:,None]*np.array(A)[None,:]/11)))
    nu=np.array(BOX);v=np.array(VERT);m=np.array(VERT)
    u=(nu[:,None,:]+v[None,:,:])/8
    best=np.full(len(nu),np.inf);choice=np.zeros(len(nu),dtype=int)
    for j,shift in enumerate(m):
        scores=np.exp(2*(u-shift)@L.T).mean(axis=2).max(axis=1)
        mask=scores<best;best[mask]=scores[mask];choice[mask]=j
    return [(n,VERT[int(j)]) for n,j in zip(BOX,choice)]

def main():
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path('balance_shifts.csv')
    t=time.monotonic()
    if '--replay' in sys.argv:
        with path.open() as f:
            r=csv.reader(f);require(next(r)==['nu1','nu2','nu3','nu4','m1','m2','m3','m4'],'header')
            rows=[(tuple(map(int,a[:4])),tuple(map(int,a[4:]))) for a in r]
    else:
        rows=propose()
        with path.open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['nu1','nu2','nu3','nu4','m1','m2','m3','m4']);w.writerows(n+m for n,m in rows)
    maxnum,vertices=exact_check(rows)
    # decimal upper bound with rational rounding, not a floating-point test
    scale=10**12;den=5*S**4;up=(maxnum*scale+den-1)//den
    print(f'PASS: 4096 boxes, {vertices} vertices; max vertex value <= {up//scale}.{up%scale:012d}; seconds {time.monotonic()-t:.3f}')
if __name__=='__main__':main()

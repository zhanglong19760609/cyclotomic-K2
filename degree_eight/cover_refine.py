#!/usr/bin/env python3
"""Rigorous cover of unit log fundamental cube by translated small cubes.
Uses integer upper bounds for all vertex values. No floating-point test.
Run beside previous scripts. The only floating values printed are for diagnostics.
"""
from check_initial_bounds import *
from refine_bounds import finite_check
from itertools import product
import json
from pathlib import Path
DATA={15: ([(1,-1),(2,-1),(3,1)], [[(415,416),(813,814),(1486,1487),(1989,1990)],[(813,814),(1486,1487),(1989,1990),(415,416)],[(1618,1619),(618,619),(1618,1619),(618,619)]],1788),20: ([(3,-1),(6,-1),(9,-1)], [[(907,908),(1975,1976),(312,313),(1782,1783)],[(1618,1619),(618,619),(618,619),(1618,1619)],[(1975,1976),(1782,1783),(907,908),(312,313)]],2622)}
SCALE=10**9

def upper_root_power(l,h,k,N):
    # For |sigma(u)| in (l/1000,h/1000), upper bound SCALE*|sigma(u)|^(2k/N).
    a=F(h,1000) if k>=0 else F(1000,l)
    r=a**(2*abs(k)); target=r.numerator*SCALE**N; den=r.denominator
    lo=0; hi=SCALE
    while hi**N*den<target: hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**N*den>=target: hi=mid
        else: lo=mid
    assert hi**N*den>=target
    return hi

def cover(boxes,N):
    assert N%2==0
    R=range(-3*N//2,3*N//2+1)
    T=[{k: [upper_root_power(l,h,k,N) for l,h in row] for k in R} for row in boxes]
    V={}
    for i,j,k in product(R,repeat=3):
        V[i,j,k]=sum(a*b*c for a,b,c in zip(T[0][i],T[1][j],T[2][k]))
    corners=list(product((0,1),repeat=3)); shifts=list(product((-N,0,N),repeat=3)); bestmax=0; cert=[]
    for i,j,k in product(range(-N//2,N//2),repeat=3):
        best,shift=min((max(V[i+a+u,j+b+v,k+c+w] for u,v,w in corners),(a,b,c)) for a,b,c in shifts)
        bestmax=max(bestmax,best); cert.append([i,j,k,*shift,best])
    G=F(bestmax,4*SCALE**3)
    return G,cert

def exact_eta(m,us,G):
    # trace(u bar u)/8; this bounds the measure of the chosen generators.
    M=[F(2)+F(2*s*sum(int(d*sp.mobius(m//d)) for d in sp.divisors(gcd(m,a))),8) for a,s in us]
    return max([G]+M),M

def cutoff(H):
    # Exact smallest q > (1+sqrt(H))^8, using binomial expansion.
    A=sum(F(comb(8,j))*H**(j//2) for j in range(0,9,2)); B=sum(F(comb(8,j))*H**(j//2) for j in range(1,8,2))
    lo=0;hi=1
    def le(k):return k<=A or (k-A)**2<=B*B*H
    while le(hi):hi*=2
    while hi-lo>1:
        k=(hi+lo)//2
        if le(k):lo=k
        else:hi=k
    return lo+1

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--grid',type=int,default=16);args=p.parse_args()
    for m,(us,boxes,old) in DATA.items():
        units_check(m,us,boxes,7)
        raw,cert=cover(boxes,args.grid)
        G=F((raw*1000).__ceil__(),1000)
        eta,M=exact_eta(m,us,G)
        ar=cutoff(max(G,eta))
        print('COVER',m,'grid',args.grid,'G',G,'raw',float(raw),'eta',eta,'unit M',M,'arithmetic cutoff',ar,flush=True)
        # The arithmetic maximum is (1+sqrt(max(G,eta)))^8 (G,eta>=1,c=1).
        b=finite_check(m,ar,old) if ar<old else ar
        print('NEW BOUND',m,b,flush=True)
        Path(__file__).with_name(f'cover_{m}_N{args.grid}.json').write_text(json.dumps({'m':m,'grid':args.grid,'scale':SCALE,'G':str(G),'eta':str(eta),'arithmetic_cutoff':ar,'old_Q':old,'certified_Q':b,'cells':cert},separators=(',',':'))+'\n')

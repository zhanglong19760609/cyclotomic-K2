#!/usr/bin/env python3
"""Independent residue-generation proof in [10254,3142974).
Requires sympy only for exact polynomial factorization at nonsplit primes.
"""
from verify_z11_partial import require, eligible, order11, sieve
import math, itertools, csv, sys, json, time
from pathlib import Path

def family():
    # sparse integral polynomials: constant coefficient 1, up to 3 other terms +/-1.
    # plus zeta. Each tuple is (measure numerator, coefficient vector).
    rows=[]
    for k in range(4):
        for inds in itertools.combinations(range(1,11),k):
            for signs in itertools.product((-1,1),repeat=k):
                a=[0]*11;a[0]=1
                for i,s in zip(inds,signs):a[i]=s
                mu=11*sum(x*x for x in a)-sum(a)**2
                rows.append((mu,tuple(a)))
    rows.append((10,(0,1)+(0,)*9))
    return sorted(set(rows))

def factors(n,small):
    out=[]
    for p in small:
        if p*p>n:break
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    if n>1:out.append(n)
    return out

def field(p,f,mod=None):
    if f==1:
        if mod is None:
            for a in range(2,p):
                z=pow(a,(p-1)//11,p)
                if z!=1:break
        else:
            require(len(mod)==2 and mod[1]==1 and all(type(x)==int and 0<=x<p for x in mod),'invalid linear modulus')
            z=(-mod[0])%p
        require(z!=1 and pow(z,11,p)==1,'root')
        powers=[pow(z,i,p) for i in range(11)]
        return ([-z%p,1],lambda a:sum(x*y for x,y in zip(a,powers))%p,lambda x,n:pow(x,n,p),1,0)
    if mod is None:
        from sympy import Poly, symbols
        from sympy.polys.polytools import factor_list
        X=symbols('X'); phi=Poly(sum(X**i for i in range(11)),X,modulus=p)
        fac=factor_list(phi)[1]
        require(len(fac)==10//f and all(g.degree()==f and e==1 for g,e in fac),'factor inventory')
        g=fac[0][0]; mod=[int(v)%p for v in g.all_coeffs()[::-1]]
    require(len(mod)==f+1 and mod[-1]==1 and all(type(x)==int and 0<=x<p for x in mod),'invalid modulus')
    one=(1,)+(0,)*(f-1);zero=(0,)*f; z=(0,1)+(0,)*(f-2)
    def mul(a,b):
        t=[0]*(2*f-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):t[i+j]+=x*y
        for k in range(2*f-2,f-1,-1):
            x=t[k]%p
            for i in range(f):t[k-f+i]-=x*mod[i]
        return tuple(x%p for x in t[:f])
    def power(a,n):
        r=one
        while n:
            if n&1:r=mul(r,a)
            a=mul(a,a);n//=2
        return r
    # f is the known cyclotomic residue degree, so a degree-f divisor is irreducible.
    require(power(z,11)==one and z!=one,'root in quotient')
    powers=[power(z,i) for i in range(11)]
    require(all(sum(v[j] for v in powers)%p==0 for j in range(f)), 'Phi11 does not vanish')
    return mod,lambda a:tuple(sum(x*y[j] for x,y in zip(a,powers))%p for j in range(f)),power,one,zero

def main():
    lo,hi=10254,3142974
    s=sieve(hi-1); small=[p for p in range(2,math.isqrt(hi)+1) if s[p]]
    candidates=family(); mus=sorted(set(mu for mu,a in candidates))
    # thresholds computed solely from exact strict inequality.
    bounds={}
    for mu in mus:
        a,b=0,hi
        if not eligible(mu,b,False):continue
        while b-a>1:
            m=(a+b)//2
            if eligible(mu,m,False):b=m
            else:a=m
        bounds[mu]=b
    rows=[];fail=[];t=time.monotonic(); prime_tests=0
    for p in range(2,hi):
        if not s[p] or p==11:continue
        f=order11(p);q=p**f
        if not lo<=q<hi:continue
        mod,evaluate,power,one,zero=field(p,f)
        rem=set(factors(q-1,small)); prime_tests+=len(rem)
        witnesses=[]
        for mu,a in candidates:
            if bounds.get(mu,hi+1)>q:break
            v=evaluate(a)
            require(v!=zero,'zero admissible multiplier')
            hit=[l for l in sorted(rem) if power(v,(q-1)//l)!=one]
            if hit:
                witnesses.append({'mu':mu,'coefficients':list(a),'prime_divisors':hit})
                rem.difference_update(hit)
            if not rem:break
        if rem: fail.append((q,p,f,sorted(rem)));continue
        rows.append({'p':p,'f':f,'q':q,'modulus':mod,'witnesses':witnesses})
    dest=Path(sys.argv[1]) if len(sys.argv)>1 else Path('residue_witnesses.json')
    dest.write_text(json.dumps({'lo':lo,'hi_exclusive':hi,'records':rows,'failures':fail,'prime_index_tests':prime_tests,'elapsed_seconds':round(time.monotonic()-t,3)},separators=(',',':'))+'\n')
    print('records',len(rows),'prime-index requirements',prime_tests,'failures',fail,'elapsed',round(time.monotonic()-t,3))
    require(not fail,'residue generation failed')
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Independent exact checks for Q(zeta_11), Python standard library only.
Does not verify the unit-balancing or finite norm-layer relations.
"""
import math, itertools, json, sys, csv
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from time import monotonic

def require(test, msg):
    if not test: raise ValueError(msg)

# Gauss form: mu=11 sum a_i^2-(sum a_i)^2, unique min(a_i)=0.
# For fixed min 0 and max m, mu >= 11*m*m/2, by completing squares.
def counts(limit):
    h=Counter()
    m=math.isqrt(2*limit//11)
    for a in itertools.combinations_with_replacement(range(m+1),10):
        a=(0,)+a
        mu=11*sum(x*x for x in a)-sum(a)**2
        if mu<=limit:
            ways=math.factorial(11)
            for k in Counter(a).values(): ways//=math.factorial(k)
            h[mu]+=ways
    return h

# Exact comparison (1+2 sqrt(mu/10))^10 < q (strict).
# Evaluate A+B sqrt(10*mu), denominator 5^10.
def eligible(mu,q,ball=True):
    # ball: 1+sqrt(2 mu/5)=1+sqrt(10 mu)/5;
    # actually 2 sqrt(mu/10) = sqrt(10 mu)/5.
    # multiplier: 1+sqrt(mu/10)=1+sqrt(10 mu)/10.
    d=5 if ball else 10
    s=10*mu
    a,b=1,0
    for _ in range(10): a,b=d*a+s*b,a+d*b
    z=q*d**10-a
    return z>0 and z*z>b*b*s

def tail():
    lo,hi=3142974,10**10
    # mu < 10*((10-1)/2)^2=202.5 for q<=10^10.
    h=counts(202)
    events={lo,hi}
    for mu in h:
        if eligible(mu,lo) or not eligible(mu,hi): continue
        a,b=lo,hi
        while b-a>1:
            mid=(a+b)//2
            if eligible(mu,mid): b=mid
            else: a=mid
        events.add(b)
    events=sorted(events)
    checks=[]
    for a,b in zip(events,events[1:]):
        N=sum(k for mu,k in h.items() if eligible(mu,a))
        require(N*N>b-1,f'tail failed at {a}..{b-1}: {N}')
        checks.append([a,b-1,N])
    # q >= 10^10: V10=pi^5/120>2, D=sqrt(11^9/10^10)<1/2.
    # r-1=(x-3)/2 >= 7x/20; 4*(7/20)^10*sqrt(q)>1.
    require(4*11**9<10**10,'covolume bound')
    require(F(314,100)**5/120>2,'volume bound using pi>3.14')
    require(4*F(7,20)**10*10**5>1,'analytic tail')
    return {'intervals':checks,'analytic_from':hi,'histogram':dict(sorted(h.items()))}

def sieve(N):
    s=bytearray(b'\x01')*(N+1); s[:2]=b'\x00\x00'
    for p in range(2,math.isqrt(N)+1):
        if s[p]: s[p*p::p]=b'\x00'*((N-p*p)//p+1)
    return s

def order11(p):
    for f in (1,2,5,10):
        if pow(p,f,11)==1: return f
    raise ValueError(p)

def inventory(m,lo,hi):
    primes=sieve(hi-1)
    out=[]
    for p in range(2,hi):
        if not primes[p]: continue
        # Cyclotomic degree phi(m), p dividing m: ramified factor e=phi(p^a).
        a,b=0,m
        while b%p==0: a+=1;b//=p
        f=1
        if b>1:
            while pow(p,f,b)!=1: f+=1
        phi=lambda x: sum(math.gcd(k,x)==1 for k in range(1,x+1))
        e=phi(p**a) if a else 1
        q=p**f
        if lo<=q<hi: out.append((q,p,f,phi(m)//(e*f)))
    return sorted(out)

def endpoint():
    s=sieve(10428);p=10253; z=2721
    require(s[p] and z!=1 and pow(z,11,p)==1,'endpoint root')
    require(eligible(22,p,False) and not eligible(24,p,False),'endpoint Gauss range')
    vals=[-z, pow(z,5,p)+pow(z,6,p),pow(z,3,p)+pow(z,8,p),pow(z,4,p)+pow(z,7,p),pow(z,2,p)+pow(z,9,p),1-z]
    require(all(pow(v,5126,p)==1 for v in vals),'Euler criterion')
    require(not inventory(11,10254,10429),'gap')
    return {'p':p,'zeta':z,'Euler_residues':[pow(v,5126,p) for v in vals],'gap':[10254,10428]}

def main():
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('audit_results.json')
    start=monotonic(); report={'C2_alternative':tail(),'C9_C10':endpoint(),'inventories':{}}
    G=F(1841,1000);eta=F(9,5);sg=F(13568346,10**7);se=F(1342,1000)
    require(sg*sg>G and se*se>eta,'square-root bounds')
    require(max(4**5,G**5,(sg+1)**10,(se+1)**10)<5288,'arithmetic constant')
    report['arithmetic_cutoff_upper_bound']=5288
    require(not inventory(5,6,11) and not inventory(7,44,71),'empty descent interval')
    report['empty_descent_intervals']={'5':[6,10],'7':[44,70]}
    for m,lo,hi,expected in [(11,12,10254,(131,1280, None)),(8,2,215,(14,43,53)),(9,2,1504,(40,223,544)),(12,2,37,(4,8,7))]:
        rows=inventory(m,lo,hi); ns=len(rows); np=sum(r[3] for r in rows); pairs=sum(r[3]*(r[3]-1)//2 for r in rows)
        require((ns,np)==expected[:2] and (expected[2] is None or pairs==expected[2]),'inventory mismatch')
        report['inventories'][str(m)]={'layers':ns,'primes':np,'unordered_pairs':pairs,'rows':rows}
        if m==11:
            geom=[r for r in rows if 4957<=r[0]<9968]
            require(len(geom)==60 and sum(r[3] for r in geom)==600,'geometric inventory mismatch')
    report['elapsed_seconds']=round(monotonic()-start,3)
    out.write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: C2 alternative, C9/C10 arithmetic, Tables 5/6 inventories. No C8, C7 or layer relations verified by this script.')
    print('Tail intervals:',len(report['C2_alternative']['intervals']),'elapsed:',report['elapsed_seconds'])
if __name__=='__main__': main()

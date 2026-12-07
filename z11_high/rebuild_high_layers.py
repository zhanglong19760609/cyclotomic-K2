#!/usr/bin/env python3
"""Q(zeta_11), replacement high-layer certificate; replay fixed data exactly.
Only --generate uses NumPy; replay uses standard library.
Run with ordinary Python, not an optimized interpreter.
"""
import argparse,csv,itertools,json,math
from fractions import Fraction as F
from pathlib import Path
from verify_z11_balance import isolate,S,A
from verify_z11_partial import inventory,eligible,require,sieve
from verify_z11_residue import field,factors,family
ROOT=Path(__file__).resolve().parent
N=12;G=F(177,100);ETA=F(9,5);Q=10254;LO=4957
VERT=list(itertools.product((0,1),repeat=4));BOX=list(itertools.product(range(N),repeat=4))
def floor_root(a,k):
 l=0;h=1<<((a.bit_length()+k-1)//k)
 while h-l>1:
  m=(l+h)//2
  if m**k<=a:l=m
  else:h=m
 return l if h**k>a else h

def cover_bounds():
 roots=isolate();base=[];k=N//2
 for l,h in roots:
  low=floor_root(l*S**(k-1),k);high=floor_root(h*S**(k-1),k)+1
  require(low>0 and low**k<=l*S**(k-1) and high**k>=h*S**(k-1),'root rounding');base.append((low,high))
 upper={}
 for j in range(1,6):
  for i,a in enumerate(A):
   r=(j*a)%11;r=min(r,11-r);l,h=base[r-1]
   for e in range(-N,N+1):
    if e==0:v=S
    elif e>0:
     den=S**(e-1);v=(h**e+den-1)//den
    else:
     den=l**(-e);v=(S**(1-e)+den-1)//den
    upper[j,i,e]=v
 return upper

def make_cover():
 import numpy as np
 L=np.log(np.abs(2*np.cos(2*np.pi*np.arange(1,6)[:,None]*np.array(A)[None,:]/11)));v=np.array(VERT);rows=[]
 for start in range(0,len(BOX),1024):
  nu=np.array(BOX[start:start+1024]);u=(nu[:,None,:]+v[None,:,:])/N
  best=np.full(len(nu),np.inf);choice=np.zeros(len(nu),dtype=int)
  for j,shift in enumerate(v):
   scores=np.exp(2*(u-shift)@L.T).mean(axis=2).max(axis=1);mask=scores<best;best[mask]=scores[mask];choice[mask]=j
  rows.extend((tuple(map(int,n)),VERT[int(k)]) for n,k in zip(nu,choice))
 with (ROOT/'cover_N12.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['nu1','nu2','nu3','nu4','m1','m2','m3','m4']);w.writerows(n+m for n,m in rows)

def verify_cover():
 U=cover_bounds();seen=set();maximum=0;vertices=0
 with (ROOT/'cover_N12.csv').open() as f:
  r=csv.reader(f);require(next(r)==['nu1','nu2','nu3','nu4','m1','m2','m3','m4'],'header')
  for line in r:
   require(len(line)==8,'row length');a=tuple(map(int,line));nu,m=a[:4],a[4:]
   require(all(0<=x<N for x in nu) and nu not in seen and m in VERT,'bad cube');seen.add(nu)
   for v in VERT:
    e=[nu[i]+v[i]-N*m[i] for i in range(4)]
    total=sum(math.prod(U[k,i,e[i]] for i in range(4)) for k in range(1,6))
    require(total*G.denominator<5*G.numerator*S**4,'G failed');maximum=max(maximum,total);vertices+=1
 require(len(seen)==N**4 and vertices==16*N**4,'incomplete cover')
 scale=10**12;den=5*S**4;up=(maximum*scale+den-1)//den
 print(f'C8 replacement: PASS {len(seen)} cells {vertices} vertices; G_max <= {up//scale}.{up%scale:012d} < {G}',flush=True)
 require(G<=ETA and max(4**5,G**5)<LO and eligible(18,LO,False),'arithmetic cutoff')
 print('Uniform arithmetic cutoff: PASS at q >=',LO,flush=True)

def rows():return inventory(11,LO,Q)
def make_residues():
 cand=family();s=sieve(Q);ps=[p for p in range(2,Q) if s[p]];records=[];unresolved=[]
 for q,p,f,s in rows():
  mod,ev,power,one,zero=field(p,f);rem=set(factors(q-1,ps));ws=[]
  for mu,a in cand:
   if not eligible(mu,q,False):break
   z=ev(a);require(z!=zero,'zero multiplier');hit=[l for l in sorted(rem) if power(z,(q-1)//l)!=one]
   if hit:ws.append({'coefficients':list(a),'mu':mu,'prime_divisors':hit});rem.difference_update(hit)
   if not rem:break
  if rem:unresolved.append({'q':q,'p':p,'f':f,'s':s,'missing':sorted(rem)})
  else:records.append({'q':q,'p':p,'f':f,'s':s,'modulus':mod,'witnesses':ws})
 (ROOT/'high_layer_witnesses.json').write_text(json.dumps({'lo':LO,'Q':Q,'records':records,'unresolved':unresolved},indent=2)+'\n')

def verify_residues():
 cert=json.loads((ROOT/'high_layer_witnesses.json').read_text());require(cert['lo']==LO and cert['Q']==Q,'bad scope')
 expected={q:(p,f,s) for q,p,f,s in rows()};seen=set();tests=0;prime_count=0;s0=sieve(Q);ps=[p for p in range(2,Q) if s0[p]]
 for rec in cert['records']:
  q,p,f,s=(rec[k] for k in ('q','p','f','s'));require(q in expected and expected[q]==(p,f,s) and q not in seen,'wrong inventory');seen.add(q)
  _,ev,power,one,zero=field(p,f,rec['modulus']);rem=set(factors(q-1,ps));tests+=len(rem)
  for w in rec['witnesses']:
   a=w['coefficients'];require(len(a)==11 and all(type(x)==int for x in a),'bad coefficients');mu=11*sum(x*x for x in a)-sum(a)**2
   require(mu>0 and mu==w['mu'] and eligible(mu,q,False),'not admissible');z=ev(a);require(z!=zero,'zero residue')
   for l in w['prime_divisors']:
    require(l in rem and power(z,(q-1)//l)!=one,'invalid exponent');rem.remove(l)
  require(not rem,'missing generation');prime_count+=s
 missing=sorted(set(expected)-seen);require(missing==sorted(r['q'] for r in cert['unresolved']),'unresolved list inconsistent')
 remaining=[r for r in inventory(11,12,Q) if r[0] not in seen]
 report={'certified_norms':sorted(seen),'certified_prime_ideals':prime_count,'prime_index_tests':tests,'unresolved_high_norms':missing,'remaining_layers':remaining,'G':str(G),'eta':str(ETA),'lo':LO,'Q':Q}
 (ROOT/'replay_summary.json').write_text(json.dumps(report,indent=2)+'\n')
 print('PASS: proved individual norm layers:',len(seen),'prime ideals:',prime_count,'prime-index tests:',tests,flush=True)
 print('UNCERTIFIED high layers:',missing,flush=True);print('Remaining layers in [12,10254):',len(remaining),'prime ideals:',sum(r[3] for r in remaining),flush=True)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
 if args.generate:make_cover();make_residues()
 verify_cover();verify_residues()
if __name__=='__main__':main()

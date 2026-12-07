#!/usr/bin/env python3
"""Exact finite multiplier cycles at q=10253, when found. No search on replay.
Uses the uniform old-prime comparison and bridge proof from v2.44, with the
homomorphism property instead obtained by exact finite cycles (FS2).
"""
import argparse,math,json
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import sympy as sp
from sympy.polys.euclidtools import dup_resultant
from sympy.polys.domains import ZZ
from verify_z11_partial import require,eligible,inventory
from verify_z11_residue import family
Q=10253;Z=2721;n=10;ONE=(1,)+(0,)*9;PHI=[1]*11;ROOT=Path(__file__).parent

def norm(a):
 r=list(reversed(a))
 while r and not r[0]:r.pop(0)
 return abs(int(dup_resultant(PHI,r,ZZ))) if r else 0

def mul(a,b):
 c=[0]*11
 for i,u in enumerate(a):
  if u:
   for j,v in enumerate(b):c[(i+j)%11]+=u*v
 return tuple(c[i]-c[10] for i in range(10))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mu(a):return 11*sum(x*x for x in a)-sum(a)**2
POW=[pow(Z,i,Q) for i in range(10)]
def val(a):return sum(u*v for u,v in zip(a,POW))%Q

def gram(pi):
 x=sp.Symbol('x');P=sum(x**i for i in range(11));I=sp.Poly(sp.invert(sum(c*x**i for i,c in enumerate(pi)),P),x);iv=tuple(F(I.nth(i)) for i in range(n));cols=[mul(iv,tuple(int(i==j) for i in range(n))) for j in range(n)]
 A=[[11*sum(a*b for a,b in zip(cols[i],cols[j]))-sum(cols[i])*sum(cols[j]) for j in range(n)] for i in range(n)]
 den=math.lcm(*(x.denominator for row in A for x in row));return [[int(x*den) for x in row] for row in A],den

def ellipsoid(A,R):
 n=len(A);L=[[F(int(i==j)) for j in range(n)] for i in range(n)];D=[]
 for i in range(n):
  D.append(F(A[i][i])-sum(L[i][k]**2*D[k] for k in range(i)));assert D[-1]>0
  for j in range(i+1,n):L[j][i]=(A[j][i]-sum(L[j][k]*L[i][k]*D[k] for k in range(i)))/D[i]
 den=[math.lcm(*(L[j][i].denominator for j in range(i,n))) for i in range(n)];co=[D[i]/den[i]**2 for i in range(n)];scale=math.lcm(*(z.denominator for z in co));coeff=[int(z*scale) for z in co];b=[[int(L[j][i]*den[i]) for j in range(n)] for i in range(n)];v=[0]*n;budget=R*scale
 def visit(i,remaining):
  if i<0:yield tuple(v),budget-remaining;return
  off=sum(b[i][j]*v[j] for j in range(i+1,n));R0=math.isqrt(remaining//coeff[i]);d=den[i];lo=-((R0+off)//d);hi=(R0-off)//d
  for z in range(lo,hi+1):
   v[i]=z;yield from visit(i-1,remaining-coeff[i]*(d*z+off)**2)
 return visit(n-1,budget),scale

def generate():
 import numpy as np
 pi=(0,1,1,1,0,1,2,0,2,0);require(norm(pi)==Q and val(pi)==0,'pi')
 A,den=gram(pi);require(A[0][0]<10*den,'normalization');it,scale=ellipsoid(A,10*den);reps={};score={}
 for r,s in it:
  g=val(r)
  if not g or (g in score and s>=score[g]):continue
  if s==10*den*scale and not 0<norm(r)<Q:continue
  reps[g]=r;score[g]=s
 require(len(reps)==Q-1,'incomplete reps');reps[1]=ONE;print('reps found',len(reps),flush=True)
 # all admissible candidates automatically satisfy cycle identities by the
 # multiplier lemma; for remaining primes, try exact cycles beyond bound.
 from verify_z11_residue import factors
 remaining=set(factors(Q-1,list(sp.primerange(2,Q))));accepted=[];seen=set()
 C=[]
 for m,a in family():
  a=tuple(x-a[10] for x in a[:10]);C.append((m,a))
 C=sorted(set(C)); R=np.array([reps[i] for i in range(1,Q)],dtype=np.int64);emb=np.exp(2j*np.pi*np.outer(np.arange(n),np.arange(1,6))/11);re=R@emb;gs=np.arange(1,Q,dtype=np.int64)
 for m,a in C:
  g=val(a);hits=[l for l in remaining if g and pow(g,(Q-1)//l,Q)!=1]
  if not hits or a in seen or norm(a)>=Q:continue
  seen.add(a)
  if eligible(m,Q,False):accepted.append({'a':a,'method':'admissible'});remaining.difference_update(hits)
  else:
   # Numerical filter only; a successful candidate is always verified exactly.
   diff=(np.asarray(a)@emb)*re-re[(gs*g%Q)-1];est=np.prod(abs(diff)**2,axis=1)
   if est.max()>Q*Q+0.1:continue
   if all(norm(sub(mul(a,reps[h]),reps[h*g%Q]))<Q*Q for h in range(1,Q)):
    accepted.append({'a':a,'method':'cycles'});remaining.difference_update(hits);print('extra multiplier',m,a,flush=True)
  if not remaining:break
 print('remaining',remaining,flush=True)
 if remaining:return False
 (ROOT/'endpoint_witness.json').write_text(json.dumps({'q':Q,'z':Z,'pi':pi,'reps':[reps[i] for i in range(1,Q)],'multipliers':accepted},separators=(',',':'))+'\n');return True

def verify():
 cert=json.loads((ROOT/'endpoint_witness.json').read_text());require(cert['q']==Q and cert['z']==Z and sp.isprime(Q) and pow(Z,11,Q)==1 and Z!=1,'field')
 pi=tuple(cert['pi']);require(len(pi)==n and norm(pi)==Q and val(pi)==0,'generator');A,den=gram(pi);require(A[0][0]<10*den,'normalization')
 reps=[None]+[tuple(r) for r in cert['reps']];require(len(reps)==Q and reps[1]==ONE,'inventory')
 for g in range(1,Q):
  r=reps[g];require(len(r)==n and all(type(x)==int for x in r) and val(r)==g,'residue')
  t=sum(r[i]*A[i][j]*r[j] for i in range(n) for j in range(n));require(t<=10*den,'short rep')
  if t==10*den:require(0<norm(r)<Q,'norm on boundary')
 missing=set(map(int,sp.factorint(Q-1)));cycles=0
 for rec in cert['multipliers']:
  a=tuple(rec['a']);g=val(a);require(len(a)==n and all(type(x)==int for x in a) and g and 0<norm(a)<Q,'multiplier');missing={l for l in missing if pow(g,(Q-1)//l,Q)==1}
  if rec['method']=='admissible':require(eligible(mu(a),Q,False),'admissibility')
  elif rec['method']=='cycles':
   for h in range(1,Q):require(norm(sub(mul(a,reps[h]),reps[h*g%Q]))<Q*Q,'cycle');cycles+=1
  else:raise ValueError('unknown method')
 require(not missing,'generation');print('PASS endpoint',Q,'reps',Q-1,'cycles',cycles,'multipliers',len(cert['multipliers']))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
 if args.generate:
  if not generate():raise SystemExit('No full certificate found')
 verify()

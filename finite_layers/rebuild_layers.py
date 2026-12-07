#!/usr/bin/env python3
"""Generate/replay finite norm-layer witnesses for cyclotomic fields.
Exact certificates implement FS1-FS4 in v2.44. Ordinary unit comparisons
are verified by a full-index exponent lattice, not assumed from search.
Floating-point/LLL are candidate search only. Replay needs SymPy, no NumPy.
"""
import argparse,json,math,itertools,sys,time
from fractions import Fraction as F
from pathlib import Path
import sympy as sp
from sympy.polys.euclidtools import dup_resultant
from sympy.polys.domains import ZZ
from sympy.matrices.normalforms import hermite_normal_form
from verify_z11_partial import inventory,require
from endpoint import ellipsoid
X=sp.Symbol('x');ROOT=Path(__file__).resolve().parent
PARAM={8:(2,215,F(1)),9:(2,198,F(1)),12:(2,37,F(2,3)),11:(12,4952,F(1))}

def sub(a,b):return tuple(x-y for x,y in zip(a,b))
class Ring:
 def __init__(self,m):
  self.m=m;self.P=sp.Poly(sp.cyclotomic_poly(m,X),X);self.n=n=self.P.degree();self.pol=list(map(int,reversed(self.P.all_coeffs())));self.one=(1,)+(0,)*(n-1);self.zero=(0,)*n
  self.A=[[sum(int(d*sp.mobius(m//d)) for d in sp.divisors(math.gcd(m,i-j))) for j in range(n)] for i in range(n)]
  self.z=self.vec(X);self.powers=[self.one]
  for _ in range(m-1):self.powers.append(self.mul(self.powers[-1],self.z))
  self.w=2*m if m%2 else m;self.xi=self.vec(-X if m%2 else X)
  defs={5:[X+X**4],7:[X+X**6,X**2+X**5],8:[1+X-X**3],9:[1+X,1+X**2],12:[1+X],11:[X**5+X**6,X**3+X**8,X**4+X**7,X**2+X**9]}
  self.basis=[self.xi]+[self.vec(t) for t in defs[m]];require(all(self.norm(u)==1 for u in self.basis),'basis nonunit');self.inv_basis=[self.inv(u) for u in self.basis]
 def vec(self,p):
  p=sp.Poly(p,X).rem(self.P);return tuple(int(p.nth(i)) for i in range(self.n))
 def mul(self,a,b):
  n=self.n;t=[0]*(2*n-1)
  for i,u in enumerate(a):
   if u:
    for j,v in enumerate(b):t[i+j]+=u*v
  for k in range(2*n-2,n-1,-1):
   if t[k]:
    for j in range(n):t[k-n+j]-=t[k]*self.pol[j]
  return tuple(t[:n])
 def norm(self,a):
  t=list(reversed(a))
  while t and t[0]==0:t.pop(0)
  return abs(int(dup_resultant(list(reversed(self.pol)),t,ZZ))) if t else 0
 def inv(self,a):
  p=sp.Poly(sp.invert(sum(c*X**i for i,c in enumerate(a)),self.P.as_expr()),X);return tuple(F(p.nth(i)) for i in range(self.n))
 def pow(self,a,k):
  r=self.one
  while k:
   if k&1:r=self.mul(r,a)
   a=self.mul(a,a);k//=2
  return r
 def unit(self,e):
  require(len(e)==len(self.basis) and all(type(k)==int for k in e),'exponent')
  z=self.one
  for a,b,k in zip(self.basis,self.inv_basis,e):
   z=self.mul(z,self.pow(a if k>=0 else b,abs(k)))
  require(all(x.denominator==1 if isinstance(x,F) else isinstance(x,int) for x in z),'unit integrality')
  return tuple(map(int,z))
 def gram_inv(self,pi):
  n=self.n;iv=self.inv(pi);cols=[self.mul(iv,tuple(int(i==j) for i in range(n))) for j in range(n)]
  A=[[sum(cols[i][a]*self.A[a][b]*cols[j][b] for a in range(n) for b in range(n)) for j in range(n)] for i in range(n)]
  return A
 def gauss(self,a):return F(sum(a[i]*self.A[i][j]*a[j] for i in range(self.n) for j in range(self.n)),self.n)
 def conj(self,a,k):
  return tuple(sum(a[i]*self.powers[(k*i)%self.m][j] for i in range(self.n)) for j in range(self.n))
 def factors(self,p):return [g.monic() for g,e in sp.factor_list(self.P,modulus=p)[1]]
class Field:
 def __init__(self,R,p,fac):
  self.R=R;self.p=p;self.f=fac.degree();self.q=p**self.f;self.mod=[int(fac.nth(i))%p for i in range(self.f)];self.one=1;self.powers=[];z=(-self.mod[0])%p if self.f==1 else p
  a=1
  for i in range(R.n):self.powers.append(a);a=self.mul(a,z)
  self.coeffs=[self.dec(a) for a in self.powers]
 def dec(self,a):return [(a//self.p**i)%self.p for i in range(self.f)]
 def enc(self,a):return sum((x%self.p)*self.p**i for i,x in enumerate(a))
 def val(self,a):
  if self.f==1:return sum(x*y for x,y in zip(a,self.powers))%self.p
  return self.enc([sum(a[j]*self.coeffs[j][i] for j in range(self.R.n)) for i in range(self.f)])
 def mul(self,a,b):
  if self.f==1:return a*b%self.p
  f=self.f;p=self.p;t=[0]*(2*f-1)
  for i,x in enumerate(self.dec(a)):
   for j,y in enumerate(self.dec(b)):t[i+j]+=x*y
  for k in range(2*f-2,f-1,-1):
   for j in range(f):t[k-f+j]-=t[k]*self.mod[j]
  return self.enc(t[:f])
 def pow(self,a,k):
  if self.f==1:return pow(a,k,self.p)
  r=1
  while k:
   if k&1:r=self.mul(r,a)
   a=self.mul(a,a);k//=2
  return r

def getfield(R,p,f,pi):
 fs=R.factors(p);found=[Field(R,p,g) for g in fs if g.degree()==f and g.is_irreducible];found=[K for K in found if K.val(pi)==0];require(len(found)==1,'prime factor');return found[0]

def orbit(R,pi,p,f,s):
 fs=R.factors(p);require(len(fs)==s and all(g.degree()==f and g.is_irreducible for g in fs),'factor inventory');Ks=[Field(R,p,g) for g in fs];out={}
 for k in range(1,R.m):
  if math.gcd(k,R.m)!=1:continue
  a=R.conj(pi,k);idx=[i for i,K in enumerate(Ks) if K.val(a)==0];require(len(idx)==1,'conjugate prime');out.setdefault(idx[0],a)
 require(len(out)==s,'orbit incomplete');return [out[i] for i in range(s)]

def make_pi(R,p,f,q):
 import numpy as np
 fac=R.factors(p)[0];K=Field(R,p,fac);require(K.f==f,'factor degree')
 if f==R.n:return (p,)+(0,)*(R.n-1)
 n=R.n;B=[]
 for i in range(n):
  if i<f:B.append([p*int(j==i) for j in range(n)])
  else:
   a=[int(j==i) for j in range(n)];r=K.dec(K.powers[i]);B.append([a[j]-(r[j] if j<f else 0) for j in range(n)])
 B=sp.Matrix(B).lll();C=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=np.int64)@np.array(B.tolist(),dtype=np.int64)
 E=abs(C@R.Emb)**2;N=E.prod(axis=1);idx=np.flatnonzero(abs(N-q)<max(1e-5,q*1e-8));idx=sorted(idx,key=lambda k:np.mean(1/E[k]))
 for i in idx:
  a=tuple(map(int,C[i]));
  if R.norm(a)==q and K.val(a)==0:return a
 raise RuntimeError(f'no principal generator q={q}')

def representatives(R,pi,K,c):
 A=R.gram_inv(pi);den=math.lcm(*(a.denominator for row in A for a in row),c.denominator);AA=[[int(x*den) for x in row] for row in A];limit=int(c*R.n*den);it,scale=ellipsoid(AA,limit);reps={};scores={}
 for a,s in it:
  g=K.val(a)
  if g==0 or (g in scores and s>=scores[g]):continue
  if s==limit*scale and not 0<R.norm(a)<K.q:continue
  reps[g]=a;scores[g]=s
 require(len(reps)==K.q-1,'short representatives incomplete');reps[1]=R.one;return reps

def find_layer(R,q,p,f,s,pi,allgens,eta_pool,c,mode='short'):
 import numpy as np
 K=getfield(R,p,f,pi);reps=representatives(R,pi,K,c);E=R.Emb
 if mode=='units':
  # Prefer actual ordinary units for residue classes, using the smallest Gauss
  # measure among unit candidates; this is search only and respects FS1.
  best={}
  for e,u in eta_pool:
   g=K.val(u);score=R.gauss(u)
   if g and (g not in best or score<best[g][0]):best[g]=(score,u)
  for g,(score,u) in best.items():reps[g]=u
  reps[1]=R.one
 RV=np.array([reps[i] for i in range(1,q)],dtype=np.int64);RE=RV@E;gs=np.arange(1,q,dtype=np.int64);factors=set(map(int,sp.factorint(q-1)));missing=set(factors);accepted=[]
 # Pool includes residues, unit lifts, and sparse signed sums of roots.
 candidates=set(reps.values())|{u for e,u in eta_pool}|R.sparse
 # smaller Gauss measure first; score exact numerator is cheap.
 def key(a):return (sum(a[i]*R.A[i][j]*a[j] for i in range(R.n) for j in range(R.n)),a)
 for a in sorted(candidates,key=key):
  if not missing:break
  g=K.val(a);hits=[l for l in missing if g and K.pow(g,(q-1)//l)!=1]
  if not hits or not 0<R.norm(a)<q:continue
  if f==1:idx=gs*g%q-1
  else:idx=np.array([K.mul(g,int(h))-1 for h in gs])
  diff=(np.asarray(a)@E)*RE-RE[idx];est=np.prod(abs(diff)**2,axis=1)
  if est.max()>q*q+0.01:continue
  if all(R.norm(sub(R.mul(a,r),reps[K.mul(g,h)]))<q*q for h,r in reps.items()):accepted.append(a);missing.difference_update(hits)
 if missing:return None,'multipliers '+str(sorted(missing))
 # Prove unit basis comparisons: index 1 of lattice of directly good units.
 rank=len(R.basis);rows=[[R.w]+[0]*(rank-1)];good=[]
 for e,u in eta_pool:
  if R.norm(sub(u,reps[K.val(u)]))>=q*q:continue
  cand=rows+[list(e)];H=hermite_normal_form(sp.Matrix(cand).T)
  # Keep only rows which enlarge the lattice, comparing canonical HNFs.
  if H==hermite_normal_form(sp.Matrix(rows).T):continue
  rows.append(list(e));good.append(list(e))
  if H.shape==(rank,rank) and abs(H.det())==1:break
 else:return None,'unit comparisons'
 # Unit adjustment searches; precompute candidates and numerical estimates.
 # Each accepted comparison is checked exactly, even if float order differs.
 U=np.array([u for e,u in eta_pool],dtype=np.int64);UE=U@E;ug=[K.val(u) for e,u in eta_pool];old=[];bridges=[]
 def compare(a,bridge=False):
  av=K.val(a);require(av!=0,'different prime must have nonzero residue');AE=np.asarray(a)@E
  idx=(np.asarray(ug,dtype=np.int64)*av%q-1) if f==1 else [K.mul(av,g)-1 for g in ug];est=np.prod(abs(UE*AE-RE[idx])**2,axis=1)
  for k in np.argsort(est):
   if est[k]>q*q+0.01:break
   e,u=eta_pool[int(k)];d=R.norm(sub(R.mul(u,a),reps[idx[int(k)]+1]));
   if d<q*q and (not bridge or d>0):return list(e)
  return None
 for r,ps in allgens.items():
  if r>=q:continue
  for a in ps:
   e=compare(a)
   if e is None:return None,'old comparison '+str(r)
   old.append([a,e])
 for a in allgens[q]:
  if not K.val(a):continue
  e=compare(a,True)
  if e is None:return None,'bridge'
  bridges.append([a,e])
 return {'q':q,'p':p,'f':f,'s':s,'pi':pi,'reps':[reps[g] for g in range(1,q)],'multipliers':accepted,'good_units':good,'old_comparisons':old,'bridges':bridges},'PASS'

def pool(R,k):
 E=[]
 # Enumerate candidate exponents by increasing max abs free exponent.
 es=sorted(itertools.product(range(-k,k+1),repeat=len(R.basis)-1),key=lambda t:(sum(abs(i) for i in t),t))
 for ee in es:
  for a in range(R.w):
   e=(a,)+ee;E.append((e,R.unit(e)))
 return E

def generate(m,limit=None,k=2,resume=False):
 import numpy as np
 R=Ring(m);lo,Q,c=PARAM[m];R.Emb=np.exp(2j*np.pi*np.outer(np.arange(R.n),[a for a in range(1,m//2+1) if math.gcd(a,m)==1])/m)
 R.sparse={R.zero};Z=set(R.powers)|{tuple(-x for x in a) for a in R.powers}
 for _ in range(3):R.sparse|={tuple(x+y for x,y in zip(a,b)) for a in R.sparse for b in Z}
 R.sparse.discard(R.zero);E=pool(R,k);rows=inventory(m,2,Q);gens={};den={};layers=[];failed=[]
 dest=ROOT/f'layers_{m}.json'
 if resume and dest.exists():
  prev=json.loads(dest.read_text());require((prev['m'],prev['lo'],prev['Q'])==(m,lo,Q),'resume scope');gens={int(q):[tuple(a) for a in ps] for q,ps in prev['generators'].items()};den={q:ps[0] for q,ps in gens.items()};layers=prev['layers'];failed=prev['failed'];require(set(gens)=={q for q,p,f,s in rows},'resume inventory')
 else:
  for q,p,f,s in rows:
   pi=make_pi(R,p,f,q);den[q]=pi;gens[q]=orbit(R,pi,p,f,s);print('INVENTORY',m,q,s,flush=True)
 done={L['q'] for L in layers}|{r[0] for r in failed};attempts=0
 for q,p,f,s in reversed(rows):
  if q<lo or q in done:continue
  if limit is not None and attempts>=limit:break
  attempts+=1
  for mode in ('short','units'):
   L,msg=find_layer(R,q,p,f,s,den[q],gens,E,c,mode)
   if L:break
  print('LAYER',m,q,msg,flush=True)
  if L:layers.append(L)
  else:failed.append([q,msg])
  # Persist after every layer; interruption never fabricates success.
  (ROOT/f'layers_{m}.json').write_text(json.dumps({'m':m,'lo':lo,'Q':Q,'generators':gens,'layers':layers,'failed':failed},separators=(',',':'))+'\n')
 return layers

def verify(m,minimum=None,maximum=None):
 R=Ring(m);lo,Q,c=PARAM[m];D=json.loads((ROOT/f'layers_{m}.json').read_text());require((D['m'],D['lo'],D['Q'])==(m,lo,Q),'scope');rows=inventory(m,2,Q);expected={q:(p,f,s) for q,p,f,s in rows};gens={int(q):[tuple(a) for a in ps] for q,ps in D['generators'].items()};require(set(gens)==set(expected),'generator inventory');
 for q,p,f,s in rows:
  fs=R.factors(p);require(len(fs)==s and len(gens[q])==s and all(g.degree()==f and g.is_irreducible for g in fs),'factor count');Ks=[Field(R,p,g) for g in fs];seen=set()
  for a in gens[q]:
   require(len(a)==R.n and all(type(x)==int for x in a) and R.norm(a)==q,'prime generator');ind=[i for i,K in enumerate(Ks) if K.val(a)==0];require(len(ind)==1 and ind[0] not in seen,'prime generator duplication');seen.add(ind[0])
  require(len(seen)==s,'ideal inventory')
 seen=set();cycles=0;rank=len(R.basis)
 for L in D['layers']:
  q,p,f,s=[L[z] for z in ('q','p','f','s')]
  if minimum is not None and q<minimum:continue
  if maximum is not None and q>maximum:continue
  require(q>=lo and q not in seen and expected[q]==(p,f,s),'layer inventory');seen.add(q);pi=tuple(L['pi']);require(len(pi)==R.n and all(type(x)==int for x in pi) and R.norm(pi)==q,'pi norm');K=getfield(R,p,f,pi);reps=[None]+[tuple(a) for a in L['reps']];require(len(reps)==q and reps[1]==R.one,'rep inventory')
  for g in range(1,q):require(len(reps[g])==R.n and all(type(x)==int for x in reps[g]) and K.val(reps[g])==g and 0<R.norm(reps[g])<q,'FS1')
  missing=set(map(int,sp.factorint(q-1)))
  for a in L['multipliers']:
   a=tuple(a);require(len(a)==R.n and all(type(x)==int for x in a),'multiplier coordinates');g=K.val(a);require(g and 0<R.norm(a)<q,'FS2 multiplier');missing={l for l in missing if K.pow(g,(q-1)//l)==1}
   for h in range(1,q):require(R.norm(sub(R.mul(a,reps[h]),reps[K.mul(g,h)]))<q*q,'FS2 cycle');cycles+=1
  require(not missing,'FS2 generation')
  def cmp(a,bridge=False):
   g=K.val(a);require(g!=0,'residue zero');d=R.norm(sub(a,reps[g]));require(d<q*q and (not bridge or d>0),'short difference')
  for e in L['good_units']:cmp(R.unit(e))
  H=hermite_normal_form(sp.Matrix([[R.w]+[0]*(rank-1)]+L['good_units']).T);require(H.shape==(rank,rank) and abs(H.det())==1,'unit lattice not full')
  W={a for r,ps in gens.items() if r<q for a in ps};actual=[tuple(a) for a,e in L['old_comparisons']];require(set(actual)==W and len(actual)==len(W),'old generator comparisons')
  for a,e in L['old_comparisons']:cmp(R.mul(tuple(a),R.unit(e)))
  O={a for a in gens[q] if K.val(a)};actual=[tuple(a) for a,e in L['bridges']];require(set(actual)==O and len(actual)==len(O)==s-1,'bridge coverage')
  for a,e in L['bridges']:cmp(R.mul(tuple(a),R.unit(e)),True)
  print('VERIFIED LAYER',m,q,flush=True)
 want={q for q in expected if q>=lo};unresolved=sorted(want-seen);B=max(lo,1+max(unresolved,default=lo-1));print('REPLAY SUMMARY',m,'certified',len(seen),'of',len(want),'cycles',cycles,'unresolved',unresolved,'conditional manageable bound',B,flush=True)
 return {'m':m,'Q':Q,'lo':lo,'certified_norms':sorted(seen),'unresolved':unresolved,'conditional_B':B,'cycles':cycles}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--m',required=True,type=int,choices=list(PARAM));ap.add_argument('--generate',action='store_true');ap.add_argument('--limit',type=int);ap.add_argument('--unit-range',type=int,default=2);ap.add_argument('--resume',action='store_true');ap.add_argument('--search-only',action='store_true');ap.add_argument('--verify-min',type=int);ap.add_argument('--verify-max',type=int);args=ap.parse_args()
 if args.generate:generate(args.m,args.limit,args.unit_range,args.resume)
 if args.search_only:raise SystemExit(0)
 result=verify(args.m,args.verify_min,args.verify_max);suffix='' if args.verify_min is None and args.verify_max is None else f'_{args.verify_min}_{args.verify_max}';(ROOT/f'summary_{args.m}{suffix}.json').write_text(json.dumps(result,indent=2)+'\n')

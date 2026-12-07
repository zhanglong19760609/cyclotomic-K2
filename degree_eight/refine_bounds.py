#!/usr/bin/env python3
"""Refinement using rational vertex bounds and exact finite-field checks.
Run alongside check_initial_bounds.py. Requires sympy.
"""
from check_initial_bounds import *
from itertools import product
import warnings
warnings.filterwarnings('ignore',category=sp.utilities.exceptions.SymPyDeprecationWarning)

def vertex_bound(boxes,G):
 B=[]
 for signs in product([-1,1],repeat=3):
  B.append(sum(prod(F(boxes[i][j][1],1000) if signs[i]==1 else F(1000,boxes[i][j][0]) for i in range(3)) for j in range(4))/4)
 assert max(B)<G
 for row in boxes: assert sum(F(h,1000)**2 for l,h in row)/4<G
 return max(B)

def candidate_polys(m):
 x=sp.Symbol('x'); P=sp.Poly(sp.cyclotomic_poly(m,x),x); z=[list(reversed(sp.Poly(x**j,x).rem(P).all_coeffs())) for j in range(m)]
 z=[tuple(int(v[i]) if i<len(v) else 0 for i in range(8)) for v in z]
 # use up to three signed roots, with all Gauss traces computed exactly
 roots=sorted(set(z+[tuple(-a for a in v) for v in z])); A=gram(m)
 C=set(roots)
 for u in roots:
  for v in roots:C.add(tuple(a+b for a,b in zip(u,v)))
 for u in list(C):
  for v in roots:C.add(tuple(a+b for a,b in zip(u,v)))
 C.discard((0,)*8)
 def tr(v):return sum(A[i][j]*v[i]*v[j] for i in range(8) for j in range(8))
 # modulo multiplication by a root of unity, choose lexicographic representative
 # no need to enumerate all orbits for correctness; no heuristics in verification
 items=[]
 for v in C:
  if next(a for a in v if a)!=abs(next(a for a in v if a)):continue
  S=tr(v)
  # threshold(s) expects S/2. Here use S/8, exact integer formula directly.
  a=F(S,8); aa=sum(F(comb(8,j))*a**(j//2) for j in range(0,9,2));bb=sum(F(comb(8,j))*a**(j//2) for j in range(1,8,2));lo=0;hi=int(aa+bb*(isqrt(S)+1))+2
  while hi-lo>1:
   k=(hi+lo)//2
   if k<=aa or (k-aa)**2<=bb*bb*a:lo=k
   else:hi=k
  items.append((lo+1,v))
 return sorted(items)

def finite_check(m,low,high):
 x=sp.Symbol('x'); P=sp.Poly(sp.cyclotomic_poly(m,x),x); candidates=candidate_polys(m); records=0; tests=0; failures=[]
 for p0 in sp.primerange(2,high):
  p=int(p0)
  if m%p==0:
   # no ramified prime norm in interval: explicitly verify via polynomial factors
   fac=sp.factor_list(P,modulus=p)[1]
   assert all(p**g.degree()<low for g,e in fac);continue
  f=1
  while pow(p,f,m)!=1:f+=1
  q=p**f
  if not low<=q<high:continue
  factors=[int(l) for l in sp.factorint(q-1)]
  if f==1:
   r=pow(int(sp.primitive_root(p)),(p-1)//m,p);assert pow(r,m,p)==1 and all(pow(r,m//int(l),p)!=1 for l in sp.factorint(m))
   powers=[pow(r,j,p) for j in range(8)]
   def val(v):return sum(a*b for a,b in zip(v,powers))%p
   def test(a,e):return pow(a,e,p)!=1
  else:
   g=sp.factor_list(P,modulus=p)[1][0][0]; assert g.degree()==f and P.set_modulus(p).rem(g).is_zero
   mod=[int(a)%p for a in reversed(g.monic().all_coeffs())]
   one=(1,)+(0,)*(f-1)
   def times(a,b):
    c=[0]*(2*f-1)
    for i in range(f):
     for j in range(f):c[i+j]=(c[i+j]+a[i]*b[j])%p
    for i in range(2*f-2,f-1,-1):
     for j in range(f):c[i-f+j]=(c[i-f+j]-c[i]*mod[j])%p
    return tuple(c[:f])
   root=(0,1)+(0,)*(f-2);powers=[one]
   for j in range(7):powers.append(times(powers[-1],root))
   def val(v):return tuple(sum(v[j]*powers[j][i] for j in range(8))%p for i in range(f))
   def test(a,e):
    b=one
    while e:
     if e&1:b=times(b,a)
     a=times(a,a);e//=2
    return b!=one
  missing=set(factors)
  for cutoff,v in candidates:
   if cutoff>q:break
   a=val(v);assert a!=0 if f==1 else any(a)
   for l in list(missing):
    if test(a,(q-1)//l):missing.remove(l);tests+=1
   if not missing:break
  records+=1
  if missing:failures.append((q,p,f,sorted(missing)))
 print('finite check',m,'range',low,high,'records',records,'witnesses',tests,'failures',failures,flush=True)
 return max([low]+[r[0]+1 for r in failures])

if __name__=='__main__':
 data=[(15,[(1,-1),(2,-1),(3,1)], [[(415,416),(813,814),(1486,1487),(1989,1990)],[(813,814),(1486,1487),(1989,1990),(415,416)],[(1618,1619),(618,619),(1618,1619),(618,619)]],F(12,5),F(31,20),46150),(20,[(3,-1),(6,-1),(9,-1)], [[(907,908),(1975,1976),(312,313),(1782,1783)],[(1618,1619),(618,619),(618,619),(1618,1619)],[(1975,1976),(1782,1783),(907,908),(312,313)]],F(14,5),F(67,40),90085)]
 for m,us,boxes,G,a,high in data:
  units_check(m,us,boxes,7) # validates all modulus intervals and independence
  assert a*a>G
  print('vertex',m,'G upper',float(vertex_bound(boxes,G)), 'G chosen',G,flush=True)
  cutoff=int((a+1)**8)+1
  print('arithmetic cutoff',m,cutoff,flush=True)
  b=finite_check(m,cutoff,high)
  print('refined Q',m,b,flush=True)

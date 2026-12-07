#!/usr/bin/env python3
"""Verify fixed C7 replacement witnesses without search or SymPy."""
import json, math, sys, time
from pathlib import Path
from verify_z11_partial import require, eligible, order11, sieve
from verify_z11_residue import factors, field

def main():
    t=time.monotonic(); path=Path(sys.argv[1]) if len(sys.argv)>1 else Path('residue_witnesses.json')
    obj=json.loads(path.read_text()); lo,hi=10254,3142974
    require(obj['lo']==lo and obj['hi_exclusive']==hi and not obj['failures'],'bad scope')
    s=sieve(hi-1); small=[p for p in range(2,math.isqrt(hi)+1) if s[p]]
    inventory={p:(order11(p),p**order11(p)) for p in range(2,hi) if s[p] and p!=11 and lo<=p**order11(p)<hi}
    seen=set();tests=0
    for rec in obj['records']:
        p,f,q=rec['p'],rec['f'],rec['q']
        require(p in inventory and inventory[p]==(f,q) and p not in seen,'incorrect or duplicate prime record')
        seen.add(p);_,evaluate,power,one,zero=field(p,f,rec['modulus'])
        remaining=set(factors(q-1,small));tests+=len(remaining)
        for w in rec['witnesses']:
            a=w['coefficients'];require(len(a)==11 and all(type(x)==int for x in a),'bad vector')
            mu=11*sum(x*x for x in a)-sum(a)**2
            require(mu>0 and mu==w['mu'] and eligible(mu,q,False),'not admissible')
            z=evaluate(a);require(z!=zero,'zero residue')
            for l in w['prime_divisors']:
                require(l in remaining and power(z,(q-1)//l)!=one,'invalid witness')
                remaining.remove(l)
        require(not remaining,'missing prime index')
    require(seen==set(inventory) and tests==obj['prime_index_tests'],'incomplete inventory')
    print(f'PASS: {len(seen)} orbit records, {tests} prime-index requirements; seconds {time.monotonic()-t:.3f}')
if __name__=='__main__':main()

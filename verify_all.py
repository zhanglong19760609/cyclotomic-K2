#!/usr/bin/env python3
"""Unified replay of the computational components of manuscript v2.53 (arithmetic components from v2.46).
A successful exit requires every subprocess and the independent norm-layer
coverage checks to succeed. Mathematical prerequisites are in README.md.
Do not run with Python -O. This script does not search for new descent witnesses. The degree-eight
theory checks recompute finite residue-generation tests by exact search.
"""
import hashlib,json,subprocess,sys,os,argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parent
RANGES=[(23,2069),(2113,2861),(2927,3323),(3389,3917),(4027,4621),(4643,4951)]

def require(b,s):
 if not b:raise RuntimeError(s)

def checksum():
 for row in (ROOT/'SHA256SUMS').read_text().splitlines():
  digest,name=row.split('  ',1);p=ROOT/name;require(p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==digest,'checksum failure: '+name)
 print('PACKAGE CHECKSUMS PASS',flush=True)

def run(folder,*args):
 print('\nRUN',folder,*args,flush=True)
 env=dict(os.environ);env.pop('PYTHONOPTIMIZE',None);subprocess.run([sys.executable,*map(str,args)],cwd=ROOT/folder,check=True,env=env)

def coverage():
 sys.path.insert(0,str(ROOT/'z11_historical'))
 from verify_z11_partial import inventory
 def load(folder,name):return json.loads((ROOT/folder/name).read_text())
 seen=set();cycles=0
 for a,b in RANGES:
  D=load('finite_layers',f'summary_11_{a}_{b}.json');require((D['m'],D['Q'],D['lo'])==(11,4952,12),'low scope');s=set(D['certified_norms']);require(s=={q for q,*_ in inventory(11,a,b+1)} and not seen&s,'partial replay coverage');seen|=s;cycles+=D['cycles']
 require(seen=={q for q,*_ in inventory(11,12,4952)},'missing low layer')
 high=load('z11_high','replay_summary.json');h=set(high['certified_norms']);require(high['unresolved_high_norms']==[10253] and not h&seen and 10253 not in h|seen,'high scope');require(h=={q for q,*_ in inventory(11,4957,10254) if q!=10253},'missing high layer')
 # endpoint.py is a mandatory successful subprocess in the full replay.
 allq=seen|h|{10253};want={q for q,*_ in inventory(11,12,10254)};require(allq==want and len(want)==131,'z11 full coverage')
 print('COVERAGE 11 PASS',len(allq),'layers,',sum(s for q,p,f,s in inventory(11,12,10254)),'prime ideals; low cycles',cycles,flush=True)
 report={'11':{'Q':10254,'B':12,'layers':len(allq),'prime_ideals':1280,'low_cycles':cycles,'endpoint_cycles':10252,'high_generation_index_tests':high['prime_index_tests']}}
 for m,Q in [(8,215),(9,198),(12,37)]:
  d=load('finite_layers',f'summary_{m}.json');expected={q for q,*_ in inventory(m,2,Q)};require(d['Q']==Q and d['lo']==2 and set(d['certified_norms'])==expected and not d['unresolved'],'coverage '+str(m));print('COVERAGE',m,'PASS',len(expected),'layers',flush=True);report[str(m)]={'Q':Q,'B':2,'layers':len(expected),'prime_ideals':sum(s for q,p,f,s in inventory(m,2,Q)),'cycles':d['cycles']}
 for m,Q,B in [(5,11,6),(7,71,44)]:require(not inventory(m,B,Q),'nonempty purported empty interval');report[str(m)]={'Q':Q,'B':B,'layers':0}
 print('COVERAGE: all 158 required reconstructed descent layers; all finite ranges covered.',flush=True)
 (ROOT/'coverage_report.json').write_text(json.dumps(report,indent=2)+'\n')

def main():
 require(sys.flags.optimize==0,'do not use python -O; old checkers use assert')
 ap=argparse.ArgumentParser();ap.add_argument('--coverage-only',action='store_true',help='check previously produced summary files only; NOT a full replay');a=ap.parse_args()
 checksum()
 if a.coverage_only:
  coverage();print('Coverage-only check, not a computational proof replay.');return
 run('z11_historical','verify_all.py')
 run('z11_high','rebuild_high_layers.py');run('z11_high','endpoint.py')
 run('finite_layers','theory_small.py')
 for m in (8,9,12):run('finite_layers','rebuild_layers.py','--m',m)
 for lo,hi in RANGES:run('finite_layers','rebuild_layers.py','--m',11,'--verify-min',lo,'--verify-max',hi)
 coverage()
 for m in (15,20):run('degree_eight','verify_degree_eight_theory.py','--m',m)
 run('degree_eight','verify_results.py');run('degree_eight','verify_family_gro.py')
 print('\nPASS: all computational components in this manifest replayed; mathematical prerequisites remain those stated in README.md and manuscript.',flush=True)
if __name__=='__main__':main()

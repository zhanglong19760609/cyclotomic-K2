#!/usr/bin/env python3
"""Replay the independently rebuilt proof components (NOT the complete paper)."""
import subprocess,sys,hashlib
from pathlib import Path
p=Path(__file__).resolve().parent
for line in (p/'SHA256SUMS').read_text().splitlines():
    digest,name=line.split('  ',1)
    if hashlib.sha256((p/name).read_bytes()).hexdigest()!=digest: raise SystemExit('HASH FAIL: '+name)
for args in [['verify_z11_partial.py','audit_replayed.json'],['replay_z11_residue.py','residue_witnesses.json'],['verify_z11_balance.py','balance_shifts.csv','--replay'],['replay_terminal.py','terminal_alternative.json']]:
    subprocess.run([sys.executable,*args],cwd=p,check=True)
print('PASS: all independent replacement components. NOT VERIFIED: complete descent and other-field theoretical inputs.')

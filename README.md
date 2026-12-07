# Tame-kernel computation certificates — manuscript v2.53

Companion archive for Long Zhang and Kejian Xu, **Computing Tame Kernels of Cyclotomic Fields Satisfying Lenstra's Norm-Euclidean Criterion by Improving Bounds**.

This release candidate reorganizes the v2.46 arithmetic archive for manuscript v2.53. The mathematical witness files and arithmetic verification routines are unchanged. It is a computational companion, not a standalone proof of the general theorems. See [Supplement S1–S4](docs/supplement_v253.pdf) and [MANIFEST.json](MANIFEST.json) for the proof obligations and file mapping.

## Quick start

On Linux (Bash), in this directory:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
set -o pipefail
python -u verify_all.py 2>&1 | tee verify_all_final.log
```

Use Python without `-O` or `PYTHONOPTIMIZE`; legacy checkers use assertions. Python 3.13.5, SymPy 1.14.0 and NumPy 2.3.5 are the recorded v2.46 targeted-replay environment; the earlier full Ubuntu replay used Python 3.14. The requirements file retains the original compatible version ranges; `requirements-replay.txt` records the known targeted-replay versions for reproducibility. No PARI/GP or network access is required during verification after installing dependencies. The full replay can take substantial time; no runtime claim is made here.

The root verifier checks fixed-file hashes, executes all component verifiers, and checks norm inventories. The final `PASS: all computational components ...` line is meaningful only after a successful full run. `python verify_all.py --coverage-only` checks stored summaries, **not** arithmetic certificates or the full degree-eight replay. It is not a substitute for a full run. The separate component commands are in the manifest. Run witness-generation scripts only in a separate copy; they can overwrite certified inputs. Some theoretical residue checks for conductors 15 and 20 use deterministic exact search instead of stored finite residue witnesses.

## Certified results and mathematical dependencies

| m | Q_F | B_F | Finite descent | Terminal tame kernel |
|---:|---:|---:|---|---|
| 3 | 4 | 2 | Direct proof | 0 (direct proof) |
| 4 | 3 | 2 | Direct proof | 0 (direct proof) |
| 5 | 11 | 6 | Empty interval | 0 (cited) |
| 7 | 71 | 44 | Empty interval | Z/2 (cited) |
| 8 | 215 | 2 | 14 layers | 0 (cited) |
| 9 | 198 | 2 | 9 layers | 0 (direct proof) |
| 11 | 10254 | 12 | 131 layers | Z/5 |
| 12 | 37 | 2 | 4 layers | 0 (direct proof) |
| 15 | 848 | 2 | 23 layers | Z/2 |
| 20 | 1154 | 2 | 28 layers | Z/5 |

The general norm-layer theory, Lenstra's criterion, the mathematical unit-group descriptions, the cited results for conductors 5, 7 and 8, and the independent terminal lower-bound arguments remain mathematical or literature dependencies. Smith forms establish **upper presentations**, not nontriviality on their own.

## Repository map

- `docs/supplement_v253.tex` and `.pdf`: S1 theoretical bounds; S2 finite descent; S3 terminal presentations; S4 unit-group prerequisites.
- `z11_historical/`: C2/C7, original unit-log cover, inventories and 22 terminal identities; historical README describes its earlier partial scope only. The newer root verifier includes the missing descent components.
- `z11_high/`: refined C8 cover, 61 high layers, special endpoint q=10253.
- `finite_layers/`: fixed finite-layer witnesses for m=8,9,11,12; theoretical input checks for m=5,7,8,9,12.
- `degree_eight/`: theoretical covers, top/full finite layers, terminal presentations for m=15,20 and Groenewegen comparison.
- `historical_v245/`: superseded conductor-nine witnesses with Q=1504 (current Q=198); not used by the active replay.
- `logs/`: historical verification records and the v2.53 component audit. A local workspace path in the public copy of the v2.45 log has been redacted; arithmetic output is retained. Original hash and redaction details are in the manifest.
- `docs/provenance/`: original v2.46 documentation and checksum manifest, retained for provenance only; do not use the old checksum list to verify the reorganized package.

### Manuscript Table 5 (conductor 11)

| Norm range | Layers | Certificate | Replay |
|---|---:|---|---|
| 4957 <= q < 10253 | 61 | `z11_high/high_layer_witnesses.json` | `z11_high/rebuild_high_layers.py` |
| q = 10253 | 1 | `z11_high/endpoint_witness.json` | `z11_high/endpoint.py` |
| 12 <= q <= 4951 | 69 | `finite_layers/layers_11.json` | `finite_layers/rebuild_layers.py` (six batches) |
| Total | 131 | | |

The endpoint uses direct verification of multiplication relations for one extra multiplier that is not admissible. The interval 4952 <= q < 4957 is empty.

### Manuscript Table 6

| m | Layers | Fixed descent witnesses |
|---:|---:|---|
| 8 | 14 | `finite_layers/layers_8.json` |
| 9 | 9 | `finite_layers/layers_9.json` |
| 12 | 4 | `finite_layers/layers_12.json` |
| 15 | 23 | `degree_eight/top_layers_15.json`, `degree_eight/full_layers_15.json` |
| 20 | 28 | `degree_eight/top_layers_20.json`, `degree_eight/full_layers_20.json` |

## Replay status and release boundary

The original v2.45 full Ubuntu replay (Q_9=1504) and v2.46 targeted replay (Q_9=198) are retained with their original scope. The v2.53 component audit records successful separate invocations of the computational stages, with six low-layer batches for conductor 11 and a final stored-summary coverage recheck. It does **not** record a single uninterrupted new full invocation. The present reorganization preserves arithmetic code and inputs; it does not claim a fresh full replay or a second independent implementation. Search and replay share exact arithmetic routines. Before the final submission release, run the command above on the target machine, record exact dependency versions, and retain the new log.

The checksum list protects the fixed inputs, source code, and release documentation. Replay-generated summaries and `verify_all_final.log` are intentionally excluded from this list because replay can rewrite them. Historical summaries are evidence of earlier runs, not independently authenticated proof objects.

## Citation and publication

The companion paper and the versioned repository release should be cited together. The repository URL, DOI (if deposited), and license have not yet been assigned in this release candidate. The authors should select the code/data license and confirm publication permissions before public release. Keep the original private archive for provenance.

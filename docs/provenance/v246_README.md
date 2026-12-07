# Tame-kernel computation certificates for manuscript v2.46

**Scope.** The v2.46 manuscript uses the same arithmetic witnesses as v2.45, with the conductor-nine theoretical bound sharpened from 1504 to 198. Of the 189 previously reconstructed descent layers, 158 are now needed: 131 for conductor 11, 14 for conductor 8, 9 for conductor 9 and 4 for conductor 12. The active conductor-nine descent file is the restriction of the original fixed data to q<198; the full original 40-layer witness file, theory file and summary are retained in `historical_v245/`. All manageable bounds and tame-kernel groups are unchanged. The original complete Ubuntu log (v2.45) is preserved unchanged. The updated conductor-nine checks and comparison are recorded separately in `logs/v246_targeted_replay.log`; this is not a fresh full v2.46 replay. Historical READMEs and logs retain their original scope.

## Replay

Use ordinary Python 3 with SymPy and NumPy installed (no optimized `-O` mode, because legacy scripts use `assert`). For example:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
set -o pipefail
python -u verify_all.py 2>&1 | tee verify_all.log
```

For a shell script that should propagate a Python failure even with `tee`, set `set -o pipefail` first. The unified verifier checks SHA256 hashes, runs the exact verifiers, then recomputes the coverage of each norm interval. The replay is not a timing benchmark. On resource-constrained systems the six disjoint zeta11 low-layer batches can be run separately using the commands in `verify_all.py`. The `--coverage-only` option does NOT redo arithmetic. The complete v2.45 unified replay succeeded on a separate Ubuntu installation using Python 3.14. Exact installed SymPy and NumPy versions on that machine were not recorded. Its original 368-line log is preserved as `logs/ubuntu_full_replay.log`. Earlier component logs and batch summaries are retained for provenance. The final success line establishes completion of the listed computational checks, not the mathematical prerequisites. Do not run `--generate` in the submission archive; it replaces witnesses. Use a copy for search.

## Mathematical dependencies and what the verifier checks

| Conductor | Q | B | Source of theoretical bound | Source of descent | Terminal proof |
|---|---:|---:|---|---|---|
| 3 | 4 | 2 | Direct proof in v2.46 | Direct proof | Direct proof / Tate |
| 4 | 3 | 2 | Direct proof in v2.46 | Direct proof | Direct proof / Tate |
| 5 | 11 | 6 | finite_layers/theory_5.json | Empty occupied interval | Cited computation |
| 7 | 71 | 44 | finite_layers/theory_7.json | Empty occupied interval | Cited computation |
| 8 | 215 | 2 | finite_layers/theory_8.json | layers_8.json (14 layers) | Cited computation |
| 9 | 198 | 2 | finite_layers/theory_9.json | layers_9.json (9 layers) | Direct Steinberg proof in v2.46 |
| 11 | 10254 | 12 | Historical C2/C7, new C8 | 61 uniform + endpoint 10253 + 69 finite layers | Historical 22 relations + v2.46 lower bound |
| 12 | 37 | 2 | finite_layers/theory_12.json | layers_12.json (4 layers) | Direct Steinberg proof in v2.46 |
| 15 | 848 | 2 | degree_eight fixed cover + exact residue computations | 23 layers, previous archive | Previous 7-column matrix + v2.46 lower bound |
| 20 | 1154 | 2 | degree_eight fixed cover + exact residue computations | 28 layers, previous archive | Previous 7-column matrix + v2.46 lower bound |

### zeta11 high-layer replacement (61 + 1)

The log unit lattice basis is the one used in v2.44, namely the four units `zeta^a+zeta^(-a)` for a=5,3,4,2. The existing full-unit-basis argument is also recorded in `z11_historical/README.md`. The N=12 cover consists of 20,736 cells and 331,776 vertices; every cell has an integer shift, and every vertex upper bound is checked using exact integer intervals for the real embeddings. The convexity argument of Section 3 gives G <= 177/100, and the known unit basis gives eta <= 9/5. Since c=1, the largest arithmetic term is (1+sqrt(9/5))^10 < 4957. The fixed residue witnesses therefore prove all occupied norm layers from 4957 through 10253 except 10253 itself (61 layers including 10099). The condition is Galois invariant; one residue field per rational prime suffices.

`endpoint_witness.json` proves the remaining endpoint: the prime generator has norm 10253; all 10,252 representatives are nonzero modulo the chosen prime and satisfy M_F(r/pi)<=1 with |N(r)|<q. The latter follows from the strict Gauss bound by AM-GM, or is checked on the boundary. The normalized representative of 1 is 1. The multiplier list contains admissible multipliers and one extra multiplier with trace measure 24; for the latter the verifier checks every one of the 10,252 norm differences <q^2. They generate the full residue group by prime-index tests. These relations make gamma a homomorphism, even though the extra multiplier fails the global admissibility inequality. The uniform proof of reduction at v in Section 3 applies unchanged to the ordinary units, uniqueness of normalized representatives and comparison with every old prime, because q is above the arithmetic cutoff. The same-norm bridge corollary supplies the bridges. This argument replaces C4, rather than reproducing its original witnesses. Galois conjugation supplies the other primes above 10253. This proves the entire norm layer.

The old C2/C7 range from 10254 to infinity and the historical terminal quotient are replayed by `z11_historical/verify_all.py`. That older script correctly calls itself partial; the new certificate completes its missing finite descent. The new uniform proof does not need the original layer-specific geometric constants d_v,d_ij<8/5; do not attribute those exact historic estimates to it. Section 4 of v2.46 uses the 61+1+69 partition.

### Exact finite norm-layer certificates

`finite_layers/rebuild_layers.py` is a general generator and fixed-witness verifier. Each file `layers_m.json` has the complete occupied prime inventory below its bound (including old primes; for m=11 the prime of norm 11 is included), a principal generator for each prime in each occupied norm, and a record for one denominator prime per layer. The verifier recomputes polynomial factors of Phi_m modulo p, checks norm and divisibility of every principal generator and checks that the generators account for each distinct irreducible factor. By Galois transport, proving the local conditions for one denominator prime and the bridge identities to all other primes in the same layer proves every ordered pair and local condition.

For each layer, exact norms are absolute integral resultants. The checks are:

* FS1: all q-1 nonzero residue classes occur exactly once as indices; each representative has 0<|N(r)|<q, reduces to the index, and r_1=1.
* FS2: each multiplier has positive norm less than q, its residues generate the cyclic group by prime-index tests, and every multiplication-cycle difference has norm strictly less than q^2.
* FS3: directly verified ordinary unit comparisons yield exponent rows. With the torsion relation (w,0,...,0), the Hermite normal form is the identity lattice (index 1), proving the compared units generate the full ordinary unit group. Every old prime generator is compared after multiplication by a certified ordinary unit. The subgroup argument following the finite-layer criterion justifies the adjustment. All old prime generators must be present; the verifier checks exact inventory equality.
* FS4: for each other prime generator a of the same norm, a unit u and representative b of its adjusted residue are recorded (b is recovered from the rep table). The checked positive norm |N(ua-b)|<q^2, divisibility by pi from the residue equality, and |N(b)|<q prove the bridge ua-c*pi=b with c=(ua-b)/pi an integral old S-unit. This covers every ordered pair by Galois transport.

The unit-group descriptions are mathematical prerequisites, not conclusions of a numerical regulator computation. In m=8 use zeta and 1+sqrt(2)=1+zeta-zeta^3; the real fundamental unit and the standard cyclotomic-unit-index theorem (prime-power conductor has Hasse unit index 1) give the full group. In m=9 use -zeta, 1+zeta, 1+zeta^2: the real cubic has discriminant 81, Minkowski bound 2, and 2 is inert, so its class number is 1; the real circular generators are c_2,c_4 with c_j=(1-zeta^j)/(1-zeta) up to roots, and c_4=c_2(1+zeta^2). The prime-power Hasse unit index is 1. In m=12 use zeta and 1+zeta; its square is zeta(2+sqrt(3)), with 2+sqrt(3) the fundamental real unit, and this unit generates the nontrivial Hasse unit-index coset (the square has odd root-of-unity exponent). For m=11 use the circular-unit proof in the historical README. See the standard unit theorem cited in the manuscript (Washington). Class number one in all these fields also follows from Lenstra's criterion. The argument uses the full basis, not merely a finite-index subgroup, in the finite-layer verifier.

All 69 low zeta11 layers and all 27 required layers for m=8,9,12 have fixed witnesses and exact replay logs (the original 58 layers remain available, including the 31 surplus conductor-nine layers). The search uses numerical candidate ordering and LLL; acceptance and replay use integer/rational tests only. The six zeta11 batch summaries are disjoint and checked against the independently enumerated full inventory by the master script. The partial earlier log was interrupted by a runtime limit; the six later logs replace it. A partial summary's `unresolved` field refers to all layers outside its own replay range, not failures of those layers.

### Small-field theoretical bounds

`finite_layers/theory_small.py` reconstructs the five missing theoretical input certificates. It uses full-log-rank units with exactly checked norms, Gauss measures and nonzero determinant via rational log intervals. The cell cover is checked on all vertices, including a complete inventory. The argument of Section 3 gives eta_F <= eta since all ordinary units can be moved by the full-rank unit subgroup into Gauss measure <=G<=eta. This step does not require a certified full unit basis. The exact arithmetic inequalities for Q are checked. The following replacement rational upper bounds are used:

| m | c | G | eta | residue cutoff | Gauss-count tail start |
|---:|---:|---:|---:|---:|---:|
|5|1/2|9/8|3/2|11|21|
|7|2/3|7/5|5/3|71|626|
|8|1|283/200|3|215|215|
|9|1|17/10|2|182|3149|
|12|2/3|49/40|2|37|37|

For m=9 the arithmetic constant is (1+sqrt(2))^6 = 99+70sqrt(2) < 198, and B_res=182, so Q=198 is sufficient. The other selected Q values are unchanged. The verifier checks the strict arithmetic inequalities at the current Q values. For c<=1 and x=q^(1/n)>=8, the radius from Section 3 satisfies r_c(x)-sqrt(c)>=(x-3)/2>=(5/16)x. For the five fields, D_F<=1 and V_n>4 (checked discriminant and rational pi bound); 4(5/16)^n * 8^(n/2)>1. The analytic count therefore works from q=8^n to infinity. Below 8^n the exact positive definite trace form is enumerated in the ball M<=16; entry thresholds of lattice points are computed by exact squaring, and the square of the count is compared with the last integer of every constant-count interval. Any preceding occupied norms are handled by the stored finite residue witnesses, whose strict inequalities, norms, factors and generation tests are checked. The fixed finite records cover the entire finite gap.

### Previously supplied degree-eight certificates

`degree_eight/` contains the existing fixed descent/terminal witnesses for m=15,20. `verify_degree_eight_theory.py` replays the fixed N=16 cell cover, recomputes the Gauss histogram and checks finite residue generation from the final Q to the initial analytic tail cutoff in a single exact check. The finite residue witnesses for these two fields are regenerated by deterministic exact search rather than stored separately. These checks are adequate for reproducing the arithmetic inequalities, but a fully separate implementation and explicit fixed finite-field witness files would be valuable improvements. `verify_results.py` verifies the full descent and the upper-presentation Smith forms; the lower bound is proved by the ABHN/Merkurjev-Suslin argument in the manuscript. It is not a consequence of Smith form alone.

### Limitations and submission work still needed

* The two quadratic cases, the three cited tame-kernel determinations (m=5,7,8), the unit-basis theorems, Lenstra's Euclidean criterion, the general norm-layer theory and the terminal lower bounds remain mathematical/literature dependencies. The scripts are not a formal proof of these results.
* Fixed-witness replay is separate from numerical search, but the generator and verifier share exact ring primitives. A fully independent PARI/GP implementation has not yet been produced. All component checks were run, not a new formal audit of the entire manuscript or a literature-priority search.
* The v2.46 mathematical description uses the refined C8 cover, the 61 + 1 + 69 partition and Q_9=198. A complete independent arithmetic implementation and literature-priority check remain outstanding; all manageable bounds and tame-kernel groups are unchanged.
* The master verifier cannot turn a missing proof into a success: each component must run successfully, and coverage is checked. The root `SHA256SUMS` fixes programs and witness data. The historical subdirectory also retains its own checksum list.

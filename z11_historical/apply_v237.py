#!/usr/bin/env python3
"""Apply the scoped v2.37 edits to the exact v2.36 TeX source.
Fails closed on any unmatched or repeated anchor; never overwrites input.
Use: python apply_v237.py CM_tame_kernel_full_v2_36.tex
"""
from pathlib import Path
import argparse, shutil

PATCHES = []
def edit(old, new):
    PATCHES.append((old,new))

edit(r'''Combined with residue-field
generation and the reduction of symbols involving distinct prime
ideals of equal norm, these estimates yield the following theoretical
bound. The arithmetic''', r'''Groenewegen's proof of the norm-layer isomorphism proceeds by
successively adjoining the primes of a given norm. In the remark
following Proposition~13, he also suggests restricting the
multiplicativity test for the inverse reduction map to generators
of the residue-field multiplicative group~\citep{Groenewegen}.
Under $(\mathrm E_c)$, our multiplier estimate and a finite-field
character argument give an explicit sufficient condition for such
generators. The Gauss-ball count below makes this condition effective
uniformly in the norm. In addition, explicit relations between
prime generators of equal norm allow us to work directly with an
entire norm layer, using only units from strictly smaller norms.

These estimates yield the following theoretical bound. The arithmetic''')
edit(r'''quotient and in the corresponding quotient of $K_2(F)$.
\end{theorem}''',r'''quotient and in the corresponding quotient of $K_2(F)$.
Such an integer $B_F^{\mathrm{res}}$ always exists; an explicit choice
in terms of $n$, $|\Delta_F|$ and $c$ is given in
Section~\ref{sec:general}.
\end{theorem}''')
edit(r'''For $q<Q_F$, we use finite norm-layer criteria to verify further
isomorphisms. The criteria combine residue representatives, relations
in the old $S$-unit group, and comparisons between prime generators
of equal norm.''',r'''For $q<Q_F$, we use finite norm-layer criteria to verify further
isomorphisms. The reduction of \citet[\S\S~3--4]{BelabasGangl}
starts from a theoretical bound and uses finite tests to remove
places; their algorithm also exploits Galois symmetry.
Our criteria use the same short-difference and relation-lattice
principles, but certify all local comparisons with respect to
$U_{<q}$ and include the relations between distinct primes of norm
$q$. Thus a successful test certifies the removal of the whole
norm layer.''')
edit(r'''Section~\ref{sec:notation} recalls the Bass--Tate method and introduces its norm-layer
formulation.''',r'''Section~\ref{sec:notation} recalls the Bass--Tate method and gives a
direct criterion for stabilization of a whole norm layer.''')
edit(r'''Combining the residue-generation criterion with the arithmetic
cutoff gives the following theoretical bound.''',r'''\paragraph{An explicit residue-generation bound.}
Suppose that $F$ satisfies $(\mathrm E_c)$. For the Euclidean norm
$M_F^{1/2}$ on $F\otimes_{\QQ}\RR$, the Minkowski lattice $\OO_F$
has covolume
\[
 D_F=\frac{\sqrt{|\Delta_F|}}{n^{n/2}},\qquad
 V_n=\frac{\pi^{n/2}}{\Gamma(n/2+1)},
\]
where $V_n$ is the volume of the Euclidean unit ball. Indeed, the
usual complex-coordinate embedding has covolume
$2^{-n/2}\sqrt{|\Delta_F|}$, and the metric is obtained by scaling
its Euclidean norm by $(n/2)^{-1/2}$.
The distance to the lattice is continuous. Since $F$ is dense in
$F\otimes_{\QQ}\RR$, condition $(\mathrm E_c)$ implies that the
covering radius is at most $\sqrt c$. For $r>\sqrt c$, every point
of the open ball of radius $r-\sqrt c$ belongs to a Voronoi cell
whose centre has norm strictly smaller than $r$. The cells have
disjoint interiors and volume $D_F$. Comparing volumes gives
\[
 \#\{a\in\OO_F:M_F(a)<r^2\}
 \ge \frac{V_n}{D_F}(r-\sqrt c)^n.
\]
In particular, whenever $r_c(q^{1/n})>\sqrt c$,
\[
 |X_{F,c}(q)|\ge \frac{V_n}{D_F}
       \bigl(r_c(q^{1/n})-\sqrt c\bigr)^n.
\]
Put $\kappa=\max\{1,\sqrt c\}$. For $x>\sqrt c$, the definition of
$r_c$ gives $r_c(x)\ge(x-\sqrt c)/(2\kappa)$. Writing
$y=q^{1/(2n)}$, we see that the sufficient inequality
\[
 y^2-2\kappa(D_F/V_n)^{1/n}y-(1+2\kappa)\sqrt c>0
\]
implies $r_c(q^{1/n})-\sqrt c>(D_F/V_n)^{1/n}y$, and therefore
$|X_{F,c}(q)|>\sqrt q$. Solving this quadratic inequality shows that
one may take
\[
 \begin{aligned}
 B_F^{\mathrm{res}}=\max\Bigl\{2,1+\Bigl\lfloor
 \bigl[\kappa(D_F/V_n)^{1/n}
 &+\sqrt{\kappa^2(D_F/V_n)^{2/n}+(1+2\kappa)\sqrt c}\,\bigr]^{2n}
 \Bigr\rfloor\Bigr\}.
 \end{aligned}
\]
This explicit estimate ensures the existence of a residue-generation
bound without any field-specific enumeration. A smaller certified
value can be substituted in applications.

Combining the residue-generation criterion with the arithmetic
cutoff gives the following theoretical bound.''')
edit(r'''for every prime ideal $v$ with $q=\NN v\ge B_F^{\mathrm{res}}$.
Then the integer''',r'''for every prime ideal $v$ with $q=\NN v\ge B_F^{\mathrm{res}}$.
Such an integer always exists by the explicit estimate above.
Then the integer''')
edit(r'''Thus the vertex values are algebraic numbers. The verifier
isolates the five roots of
$X^5+X^4-4X^3-3X^2+3X+1$ by Sturm's theorem and checks the
vertex inequalities using exact rational interval arithmetic
at scale $10^{40}$. It verifies all $4096$ boxes and their
$65\,536$ vertices; the shift table is the accompanying C8 data, stored in
\texttt{z11\_unit\_balance\_grid\_certificate\_v2.csv} and checked by
\texttt{verify\_z11\_unit\_balance\_grid\_exact.py}.''',r'''Thus the vertex values are algebraic numbers. The independent C8
verifier isolates the five roots of $X^5+X^4-4X^3-3X^2+3X+1$
in disjoint rational intervals with sign changes at their endpoints.
It uses integer bisection and outward rounding at scale $10^{18}$
to bound the fourth roots and all the vertex products. It verifies
all $4096$ boxes and their $65\,536$ vertices; the largest certified
upper bound is $1.840552270076<1.841$. The fixed shift table is
\path{balance_shifts.csv}, checked by \path{verify_z11_balance.py}
in replay mode.''')
edit(r'''\texttt{verify\_z11\_norm\_gap\_10254\_10428.py}.''',r'''\path{verify_z11_partial.py}.''')
edit(r'''Residue generation & $10\,374\le q<3\,142\,974$ & C7, finite fields''',r'''Residue generation & $10\,254\le q<3\,142\,974$ & C7, finite fields''')
edit(r'''The C7 verification covers $22\,515$ Galois-orbit records and
$97\,240$ prime-index tests, while C2 proves the Gauss-ball count
for $q\ge3\,142\,974$. In view of the empty-interval check above,
every occupied norm $q\ge10\,254$ is covered by C7 or C2.
Thus $B_F^{\mathrm{res}}=10\,254$.''',r'''The C7 verification covers $22\,515$ Galois-orbit records and
$97\,240$ prime-index tests. For each rational prime $p$ with an
occupied norm $q=p^f$ in $[10\,254,3\,142\,974)$, it reconstructs
one residue field from a degree-$f$ factor of $\Phi_{11}$ modulo $p$.
For each prime divisor $\ell$ of $q-1$, a recorded admissible
multiplier $a$ satisfies $\bar a^{(q-1)/\ell}\ne1$.
The admissible-multiplier set is invariant under the Galois group,
so the test at one prime above $p$ suffices. The verifier recomputes
the prime inventory, checks the polynomial factors and verifies the
strict admissibility inequalities and all modular exponentiations.

For C2, write $a=\sum_{i=0}^{10}a_i\zeta^i$ with $\min_i a_i=0$.
Then $\mu_F(a)=11\sum_i a_i^2-(\sum_i a_i)^2$.
If $\max_i a_i=b$, the contribution to this quadratic form
from the coordinates at $0$ and $b$, together with their
pairwise differences from the other coordinates, gives
$\mu_F(a)\ge 11b^2/2$. For $q<10^{10}$, only values
$\mu_F(a)\le202$ can enter the ball $X_{F,1}(q)$.
The verifier enumerates their sorted coefficient tuples, with
multinomial multiplicities, and checks the count at each change of
the admissible radius. This gives $|X_{F,1}(q)|^2>q$ on all $47$
intervals covering $3\,142\,974\le q<10^{10}$.
For $q\ge10^{10}$, put $x=q^{1/10}$. Since $x\ge10$,
$r_1(x)-1=(x-3)/2\ge7x/20$. The covolume and volume estimates
$D_F=\sqrt{11^9}/10^5<1/2$ and $V_{10}>2$ then give
\[
 |X_{F,1}(q)|>4(7/20)^{10}q>\sqrt q.
\]
Together C7 and C2 cover every occupied norm $q\ge10\,254$.
Thus $B_F^{\mathrm{res}}=10\,254$.''')
edit(r'''\path{terminal_S11_22relation_certificate.json} are exact integral''',r'''\path{terminal_alternative.json} are exact integral''')
edit(r'''The exact verifier checks the $22$ identities in the integral power basis and reconstructs the relation matrix by~\eqref{eq:terminal-row}. Two maximal minors have gcd $50$; a homomorphism to $\ZZ/50\ZZ$ annihilates all rows and maps $Y_{45}$ to $1$. These two index witnesses give the asserted Smith invariants and the cyclic generator. Every row is a genuine Steinberg relation, so the natural map to $K_2^{S_{11}}F$ is surjective. No completeness of the list of $S$-unit equations is assumed.''',r'''The independent replay program \path{replay_terminal.py} checks all
$22$ identities in the integral power basis and reconstructs the
relation matrix by~\eqref{eq:terminal-row}. Exact Smith reduction
gives the displayed invariants, and the Hermite normal form of the
lattice enlarged by the coordinate vector of $Y_{45}$ is the identity
matrix. Thus $Y_{45}$ generates $P$. Every row is a genuine Steinberg
relation, so the natural map to $K_2^{S_{11}}F$ is surjective.
No completeness of the list of $S$-unit equations is assumed.''')
edit(r'''The certificates, computational data and corresponding verification programs
will be provided as supplementary material.''',r'''The supplementary arithmetic archive is organized according to the
proof dependencies. For $\QQ(\zeta_{11})$, the fixed residue-generation
witnesses (C7), the Gauss-ball count (C2), the unit-balancing shift
table (C8), the endpoint checks (C9--C10) and the terminal relation
certificate can be replayed separately. The replay programs use
exact integer or rational arithmetic; they do not rely on the search
procedures that produced the witnesses. The inventory verifier also
recomputes the occupied norm layers in the finite descent ranges.
A complete descent verification must in addition check the local
comparisons, relation-lattice indices and same-norm bridges for
every occupied layer. These and the arithmetic certificates for the
other fields are recorded in the corresponding field-specific
archives.''')

def apply(source):
    for i,(old,new) in enumerate(PATCHES,1):
        k=source.count(old)
        if k!=1: raise ValueError(f'patch {i}: expected exactly one anchor, got {k}: {old[:100]!r}')
        source=source.replace(old,new,1)
    return source

def main():
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('--output',type=Path);a=p.parse_args()
    out=a.output or a.source.with_name('CM_tame_kernel_full_v2_37.tex')
    if out.exists() or out.resolve()==a.source.resolve():raise SystemExit('Refusing to overwrite an existing file')
    src=a.source.read_text(encoding='utf-8');new=apply(src)
    # Keep the existing bibliography basename; no bibliographic data are altered.
    out.write_text(new,encoding='utf-8');print(f'Applied {len(PATCHES)} scoped edits to {out}')
if __name__=='__main__':main()

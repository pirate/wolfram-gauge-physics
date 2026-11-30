# An all-size ancestry bound on genus-one cycle comparisons

Increasing transparent growth depth does **not** remove the execution
obstruction found in the [one-growth calculation](rewrite-growth-path-comparison.md).
For any two histories from the toroidal seed to the same unmarked endpoint,
using arbitrary transparent growth and reassociation, their relative cycle
matrix satisfies

\[
M=\begin{pmatrix}a&b\\c&d\end{pmatrix}\in SL(2,\mathbb Z),
\qquad \boxed{|c|\le1}
\]

in the seed basis where the original protected-edge covector is \((0,1)\).
This is a basis-adapted geometric intersection bound. It is necessary,
not a claim that every matrix satisfying it is realizable at every endpoint.

A second consequence: genus-one individually flat single-edge measurements
have at most **three distinct nonzero unoriented directions**. Once three
become protected, transparent growth and reassociation cannot add a fourth
direction in the transported cycle plane. A raw six-relationship descendant
realizes this saturation.

These restrict a specified topological readout and rule sector, not all
Wolfram-model dynamics, local physics, or general hypergraphs.

## 1. Single-edge dual intersections

Thicken a resolved ordered-triple state as its oriented ribbon surface and
cap its boundaries, as in the existing homology observer. An edge \(e\)
whose darts belong to one boundary face has an integral cohomology
measurement \(\lambda_e(z)=z_e\): it annihilates the boundary chains.

A dual representative crosses the ribbon band of \(e\) once, then joins
its ends inside that face's capping disk. It is a simple closed curve,
possibly inessential. For two distinct individually flat edges, these
band-crossing segments are disjoint. Joining arcs in different capping
disks are disjoint; in the same disk, choose chords. They intersect at
most once, precisely when the ends alternate. Consequently, in any genus,

\[
\boxed{\left|\lambda_e J^{-1}\lambda_f^T\right|\le1},
\]

where \(J\) is the integral capped-cycle intersection matrix. The signed
matrix pairing equals the oriented endpoint-alternation count in the
face word with the calculation's conventions. Changing an edge orientation
changes a sign but not the bound.

This is ordinary surface topology applied to our ribbon observer, not a
new general theorem about curves. The torus three-curve bound is stated
in the introduction of [Przytycki, *Arcs intersecting at most once*](https://arxiv.org/pdf/1402.1570).
The rewrite-specific deductions concern ancestry and executable histories.

## 2. At most three genus-one directions

A nonzero individually flat edge covector is primitive: a graph cycle
through the nonbridge edge can have coefficient one, and capping does
not change that coefficient. Parallel nonzero covectors are thus equal
up to sign, not arbitrary integer multiples.

Choose nonparallel directions \(\alpha,\beta\). Their determinant is a
nonzero integer bounded by one, so they form an integral basis. In that
basis, any further primitive direction \((x,y)\) must satisfy
\(|x|,|y|\le1\). Apart from the existing axes, the only possibilities up
to sign are \((1,1)\) and \((1,-1)\). Both cannot coexist, since their
determinant has absolute value two. Hence the directions fit in

\[
\{\alpha,\beta,\alpha+\beta\}
\quad\text{or}\quad
\{\alpha,\beta,\alpha-\beta\}.
\]

This includes neutral and protected individually flat edges. It does not
bound graph size, local states, nonflat cochains, or directions obtainable
as linear combinations.

## 3. Apply this to two actual growth histories

Let \(F_A,F_B:H_1(T)\to H_1(E)\) be the forward capped transports of
two histories from \(T=((0,1,2),(1,2,0))\) to one unmarked endpoint.
Transparent growth and reassociation induce integral symplectic
isomorphisms. Original atom 2 is protected and individually flat; it
survives and remains individually flat throughout both histories.

Track its orientation. Its two possibly different endpoint measurements
satisfy

\[
\lambda_A F_A=\ell,\quad \lambda_B F_B=\ell,\quad \ell=(0,1).
\]

For \(M=F_A^{-1}F_B\), in symplectic endpoint coordinates,

\[
\det\begin{pmatrix}\lambda_A\\\lambda_B\end{pmatrix}
=\det\begin{pmatrix}\ell\\\ell M^{-1}\end{pmatrix}
=\det\begin{pmatrix}0&1\\-c&a\end{pmatrix}=c.
\]

The dual-edge lemma proves \(|c|\le1\). Identifying the same oriented
ancestral edge gives the stronger condition \(\ell M=\ell\), hence
\(M=U^n\). Forgetting ancestry permits noncommuting comparisons but
does not remove the bound. No inverse raw growth is executed here.

The previously executable comparison and its square are

\[
K=\begin{pmatrix}1&-1\\-1&2\end{pmatrix},\qquad
K^2=\begin{pmatrix}2&-3\\-3&5\end{pmatrix}.
\]

Thus \(K^2\) cannot compare two such seed histories at **any transparent
growth depth**, not merely at four relationships. The generated comparison
group may still be \(SL(2,\mathbb Z)\): actual comparisons are not closed
under arbitrary multiplication. A comparison is not a repeatable time step.

## 4. A reachable permanently saturated state

The previous one-growth endpoint is

\[
E=((0,1,1),(0,2,3),(3,4,5),(4,5,2)),
\]

with protected directions \((1,1)\) and \((0,1)\). Grow occurrence 2
(zero-based) using the existing transparent patch

\[
(x,a,b)\longmapsto ((x,u,b),(v,a,u),(v,w,w)).
\]

This gives the raw state

\[
L=((0,1,1),(0,2,3),(4,5,2),(3,6,5),(7,4,6),(7,8,8)).
\]

Protected atoms 2, 5 and 6 have covectors \((1,-1),(1,0),(0,1)\) in
its recorded basis; other protected individually flat edges have zero
class. The growth transport is

\[
F_{E\to L}=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]

Pulling back gives \(\{(1,1),(0,1),(1,0)\}\) up to signs. Growth has
protected the formerly unprotected third direction, not added a handle.

All three protected classes persist in every subsequent transparent
growth and reassociation history. A fourth individually flat direction
would violate the three-direction theorem at that later state. Therefore
every later nonzero individually flat edge measurement, pulled back along
the actual history, is one of the same three primitive classes up to sign.
The individual-edge counting form can change only through multiplicities:

\[
Q=n_1\alpha^T\alpha+n_2\beta^T\beta
 +n_3(\alpha-\beta)^T(\alpha-\beta),\qquad n_i\in\mathbb Z_{>0},
\]

where \(\alpha=(1,0),\beta=(0,1)\) at \(L\). Reassociation preserves
these multiplicities; transparent growth can increase them. This is not
the separate collective form involving flat combinations of nonflat edges,
and neither form is a derived physical energy.

## 5. Exact calculations and research consequence

The calculation evaluates 13,226 unordered flat-edge pairs on 602 distinct
raw states, including the previous 106-state closure and constructed
higher-genus examples. The signed chord formula agrees with the independently
computed capped intersection matrix throughout: 8,542 zero, 2,044 positive-one,
and 2,640 negative-one pairings. The proof, not this finite enumeration,
establishes the all-size result.

Of all 196 transparent growth events from \(E\), 11 create a third protected
direction and 185 retain two. All 294 next growth events from \(L\) retain
three, and every individually flat edge direction pulls back to the same
three. The saturation proof also covers arbitrary interspersed reassociations
and later growth without a scheduler assumption.

This narrows where scaling is useful. The fixed-genus, individually flat
single-edge observer cannot acquire unrestricted composable cycle dynamics
by adding nodes. The existing full growth catalogue can change boundary
response and handle structure; there capped transport may be a relation,
not an invertible matrix. Its full graph-cohomology transport must retain
the boundary degrees of freedom. That is a bottom-up route outside this
theorem's hypotheses; repeatedly multiplying \(K\) is not.

No force, quantum amplitude law, physical time, or emergent molecule has
been established. See [the exact data](../data/rewrite-ancestral-intersection.json).
Regenerate with `uv run --offline --with sympy --with numpy --with networkx python tools/rewrite_ancestral_intersection.py`.

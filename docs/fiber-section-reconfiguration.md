# Which section alternatives can local changes actually connect?

The [section-multiplicity calculation](fiber-section-multiplicity.md)
counts compatible configurations. It does not establish that a local
evolution can visit all of them. This note derives a complete component
criterion for a specified local section reconfiguration and an exact
classification on the two-reflection theta family.

Three distinctions matter: disconnected labeled configurations can be
related by a symmetry of the entire bundle; different connected
components can have the same integer topological label because a tight
loop pins vertices; and counting changing histories is not the same as
counting states or running rate-one local clocks.

This is a graph of **candidate enlarged states**, not a derivation that
the original bare rewrites produce sections. No gauge evolution rule,
physical probability, particle, or force has been added.

## The local rule being analyzed

Fix a connected base graph and its cycle-fiber connection
$U_{uv}(x)=s_{uv}x+a_{uv}\pmod p$. Take an integer radius $r\ge1$ and
odd $p>2r+1$. An endpoint section $\sigma$ is allowed precisely when

$$d_{C_p}(\sigma_v,U_{uv}\sigma_u)\le r$$

on every edge. These are exactly the radius-$r$ endpoint sections
defined in the preceding note. Join two sections when one chosen fiber
vertex moves by one fiber edge, $\sigma_v\mapsto\sigma_v\pm1$, and
all compatibilities remain satisfied. This defines an induced subgraph
of the product of the supplied cycle fibers.

It is an explicit local reassignment rule on section data. It neither
changes the connection nor assumes that these reassignments are the
microscopic spacetime rewrites. The radius and the choice to include
section data remain stated inputs.

## Integer lifts give an invariant without declaring a new charge

Choose integer representatives of $a_e$ and $\sigma_v$. Write
$(D_s h)_e=h_v-s_eh_u$ for the signed incidence map. Each allowed edge
has a unique residual $d_e\in[-r,r]$, with

$$d=D_s\sigma-a+p n,\qquad n\in\mathbb Z^{E(B)}.$$

An accepted local unit move changes incident residuals by the ordinary
integer increment $\pm D_se_v$. They cannot jump around the modulus:
$p-1>2r$. A wrap of the chosen representative of $\sigma_v$ only adds
an integer vertex coboundary to $n$. Hence

$$\boxed{[n]\in\mathbb Z^{E(B)}/D_s\mathbb Z^{V(B)}
\quad\text{is invariant under every allowed move}.}$$

This is the first cohomology group of the graph with the indicated
integer sign coefficients. Its origin and coordinates depend on the
connection lifts and chosen tree; it is not a canonically normalized
physical charge. Frame changes transport the classification.

If at least one loop has negative sign, $D_s$ has full column rank.
After eliminating a spanning tree, the remaining integer root change
acts by twice a primitive vector on the negative-sign chords. For
cycle rank $\beta_1=E-V+1$, this gives

$$\mathbb Z^{E}/D_s\mathbb Z^V
\cong\mathbb Z^{\beta_1-1}\oplus\mathbb Z/2\mathbb Z.$$

This is a direct signed-incidence calculation, not an identification of
the torsion factor with spin, fermionic statistics, or quantum phase.
The cutoff condition is essential: at $p=3,r=1$ every pair of fiber
vertices is compatible, and the section graph is a connected product
of triangles instead of retaining this invariant.

## A complete connectivity criterion in a fixed cohomology class

Assume a negative-sign loop exists. Choose an integer representative
$n_0$ of a nonempty class. Writing $n=n_0+D_sk$, every section in that
class has a unique integer lift

$$h=\sigma+p k,\qquad |D_s h-a+p n_0|\le r.$$

Uniqueness follows from full column rank and $2r<p$: two feasible
lifts of the same modular section would differ by $p\ell$, forcing
$D_s\ell=0$. An allowed local move is exactly $h\mapsto h\pm e_v$.

For a simple cycle $\gamma$ with **positive** sign product, let
$\ell_\gamma D_s=0$ be its transported oriented boundary, with
coefficients $\pm1$ on its edges. Its lifted frustration is fixed
throughout the class:

$$c_\gamma=\ell_\gamma(-a+p n_0)
=\ell_\gamma d,\qquad |c_\gamma|\le r|\gamma|.$$

If equality holds, every cycle edge is saturated with the same
transported orientation. At each cycle vertex, the two cycle edges
block the two possible unit moves. Those vertex values are pinned
throughout any local evolution. Let $T$ be the union of vertices on
all such saturated positive cycles.

**Component criterion.** Within the fixed class, two feasible integer
lifts are connected if and only if they agree on $T$.

Here agreement means the **integer lifted values**, not merely equal
residues modulo $p$. The distinction can matter on long graphs. Some
additional vertices may be forced to a unique value throughout a class;
they need no extra component label.

To prove sufficiency, take two lifts $h,h'$ agreeing on $T$. Try to move
a differing coordinate one step toward its target. If the move at $v$
is blocked by a tight edge, feasibility of $h'$ forces its other
endpoint $u$ also to differ, in the compensating signed direction, with

$$|h'_u-h_u|\ge|h'_v-h_v|.$$

If every desired move were blocked, following these dependencies would
produce a directed simple cycle. Along it the differences have equal
magnitude and consistently transported directions. Its sign product is
positive and every edge is tight in the circulating direction. It is
therefore a saturated positive cycle lying in $T$, contradicting the
nonzero differences there. Thus some desired move is legal. It reduces
$\|h'-h\|_1$ by one; iteration reaches $h'$.

Necessity follows from pinning. The argument also shows that each
component, in this fixed-lift representation, is an isometric subgraph
of the integer coordinate grid: its shortest-path distance is exactly
$\|h'-h\|_1$. In particular, each such labeled component is bipartite,
even though the supplied fiber cycle is odd. These statements precede
any quotient by symmetries of the whole base.

## Closed component counts on the theta graph

Use the previous three arms with lengths $L_0,L_1,L_2$ and total
transports $1,r_0,r_\delta$. Their full image is $D_p$ for prime
$p$ and $\delta\ne0$. Tree reduction leaves two integer chord entries
$c_1,c_2$, modulo the common change $(2t,2t)$. Convenient labels are

$$w=c_2-c_1\in\mathbb Z,\qquad
\tau=c_1\pmod2.$$

Set $M=L_1+L_2$ and $c=\delta-pw$. The only positive simple cycle
is formed by the two reflection arms. Its admissibility condition is
$|c|\le rM$; saturation is exactly $|c|=rM$.

Let $k_L(u)$ count integer length-$L$ walks with increments in
$\{-r,\ldots,r\}$, before wrapping modulo $p$. The complete section
count in each class is

$$\boxed{N_{w,\tau}=
\sum_{u,v:\,u-v+p\tau\text{ even}}
k_{L_0}(u)k_{L_1}(v)k_{L_2}(v-c).}$$

This follows by taking the two endpoint lifts to have difference $u$
and sum $v-p\tau$. The parity condition is exactly their integrality.
Summing over $\tau$ gives
$(2r+1)^{L_0}k_M(\delta-pw)$; summing over $w$ recovers the earlier
cyclic count, including all wraparound sectors.

If $|c|<rM$, each of the two nonempty parity classes is connected.
If $|c|=rM$, the reflection cycle is pinned. Each integer
$u\in[-rL_0,rL_0]$ labels a component of size $k_{L_0}(u)$, in the
parity class

$$u\equiv\operatorname{sgn}(c)rL_1-p\tau\pmod2.$$

Consequently, for positive arm lengths, the total labeled component
count is the closed expression

$$\boxed{2\,\#\{w:|\delta-pw|<rM\}
+(2rL_0+1)\,\#\{w:|\delta-pw|=rM\}.}$$

For three length-three arms, radius one, and $p=17$:

| Relative shift | Sections | Labeled component sizes |
| ---: | ---: | --- |
| 1 | 3402 | $1701,1701$ |
| 2 | 2430 | $1218,1212$ |
| 3 | 1350 | $675,675$ |
| 4 | 567 | $285,282$ |
| 5 | 162 | $81,81$ |
| 6 | 27 | $1,1,3,3,6,6,7$ |

At shift six, the parity totals are 14 and 13, but neither total is
one accessible component. At $p=7$, shift one also admits the wrapped
class $c=-6$: its seven pinned components coexist with the two large
components from $c=1$, giving nine in total. Unequal arms and radius
two obey the same formula in the exact graph enumeration.

## Whole-bundle symmetry removes some apparent sectors

Disconnected labeled components are not automatically physically
distinct. The current product-state convention also removes base
relabelings accompanied by fiber-frame changes.

For the full-image theta family, the positive cycle distinguishes arm
zero from the two reflection arms. The remaining connection-preserving
base symmetries are endpoint reversal and, when $L_1=L_2$, exchange of
the reflection arms. Endpoint reversal is accompanied on each arm's
interior by that arm's transport. Arm exchange is accompanied by the
global fiber reflection

$$g(x)=-x+\delta/2\pmod p.$$

These maps preserve the section adjacency exactly. They generate the
full connection-preserving base symmetry group here: every theta-base
automorphism permutes the arms and possibly reverses the endpoints;
loop sign and arm length remove the other permutations. Full holonomy
image has trivial common fiber centralizer, so no extra independent
frame stabilizer remains.

At $p=17$ with equal length-three arms, the resulting component-orbit
counts for shifts one through six are

$$\boxed{1,2,1,2,1,4.}$$

In particular, arm exchange swaps the two size-1701 components at shift
one. Calling that pair a protected physical binary degree of freedom
would be incorrect under the whole-bundle quotient. At shift two, the
two unequal components remain inequivalent. At saturation, endpoint
reversal pairs opposite pinned endpoint differences, leaving four
inequivalent components rather than seven.

Even **state** counts depend on whether labeled assignments or uniform
isomorphism orbits are intended. Burnside counting gives respectively
$858,630,342,153,42,10$ section orbits for shifts one through six.
A hypothetical uniform joint-orbit ensemble would therefore give unit
fraction $78/185$, not the labeled-pair value $3/7$. Neither ensemble
has been declared the physical measure. The earlier $3/7$ calculation
remains correct for its explicitly labeled counting convention.

## States, changing histories, and local clocks give different weights

Let $A_{\rm sec}$ be the adjacency of a labeled section component and
$D_{\rm sec}$ its degree matrix. A clock of rate one on each permitted
unit move has generator $A_{\rm sec}-D_{\rm sec}$ and uniform stationary
measure **within that component**. It never samples another component
unless the state space or allowed moves change.

Choosing uniformly among the currently available changing moves instead
gives the jump chain, whose stationary weights are proportional to
degree on a nontrivial component. Counting all length-$n$ changing
histories gives $\mathbf1^TA_{\rm sec}^n\mathbf1$, a third quantity.
For shifts one and two in the 3402/2430 example:

$$\frac{\#\text{states at }1}{\#\text{states at }2}=\frac75,
\qquad
\frac{\#\text{one-change histories at }1}{\#\text{one-change histories at }2}
=\frac{23616}{15840}=\frac{82}{55}.$$

The degree ranges are 2–14 and 1–12 respectively. At shift six, two
valid isolated sections have no changing histories of positive length.
They are not absent states.

If every vertex/direction proposal is counted, including rejected idle
ones, the transfer matrix instead becomes
$A_{\rm sec}+\operatorname{diag}(2V-\deg)$ and has constant row sum
$2V$. Its all-start history count is exactly $(2V)^n$ times the section
count. This explains how padding a history convention can restore
state-count weights without deriving that convention from successful
rewrites. None of these nonnegative counts supplies interference or
the Born rule.

## Partial transport and the remaining construction problem

The auxiliary preimages over connection states are not automatically
isomorphic fibers. Changing the theta parameter from one to two leaves
2025 sections compatible with both connections, out of 3402 and 2430
respectively. Keeping the same section gives a partial correspondence;
the unequal cardinalities already rule out a complete bijective
transport between these labeled fibers.

The present progress is an exact local adjacency, a cohomological
invariant, a complete pinning/connectivity criterion, and the correct
symmetry and history-count distinctions for this candidate construction.
It does not establish that bare hypergraph rewriting generates this
enlarged state space, or select a physical ensemble on it. The old
gauge simulation remains unchanged.

The [calculation](../tools/fiber_section_reconfiguration.py) enumerates
actual compatible sections and their local neighbors; the
[saved results](../data/fiber-section-reconfiguration.json) include the
independent closed component formula, symmetry maps, fixed-point
counts, history counts, and partial overlaps for fifteen cases.

# Coupling growth to reassociation: an exact boundary-correlation term

Reassociation breaks the six-count branching closure derived for pure
boundary-transparent growth. Its contribution can nevertheless be
written exactly using four-port outside-return correlations. It also
restores single-site topology probes that pure growth can eliminate.

This supplies an interacting *classical rewrite* description. The
four-port permutations encode boundary connectivity, not a selected
physical gauge group, and no independent matter field has been derived.

## Two-site updates need more than two site types

In a resolved degree-two state, the two local patches are

$$L=\{(x,y,c),(y,a,b)\},\qquad
R=\{(x,a,w),(w,b,c)\},$$

with $w$ fresh. Both have external cyclic return $(x\ a\ b\ c)$.
Cut the two participating relationships out and record the outside
return permutation $\rho$ of these four boundary darts. There are 24
permutations and two update directions, giving 48 oriented channels.
Ports remain distinct as darts even when their atom values coincide.

Sewing the external returns to either patch determines the two source
and two target three-port types. It also leaves the return types of
all surviving outside relationships unchanged. Therefore each channel
has a definite six-count increment $\Delta^{d,\rho}$, computed by
composing the actual port maps.

The two old types alone are insufficient. In the forward direction,
using the [previous six-type numbering](rewrite-boundary-branching.md):

| Four-port return, as images of $(x,a,b,c)$ | Old types | New types |
| --- | --- | --- |
| $(x,a,c,b)$ | $(1,5)$ | $(0,1)$ |
| $(a,c,x,b)$ | $(1,5)$ | $(3,1)$ |

The same pair of three-port types can therefore either create an
ordinary type-0 site or a type-3 genus-removal susceptibility site.
A factorization into independent one-site populations would discard
the distinction that determines the update.

All 48 channel increments are saved. Direct evaluation on 576 actual
rotation events from 189 four-relationship states gives the same
increments as full before/after boundary tracing. This census verifies
those raw events; the general construction is the boundary-sewing
argument, not an extrapolation from the census.

## Exact first level of the coupled hierarchy

Let growth use the 49 boundary-transparent rules at rate one per
relationship, and let each eligible reassociation match have rate
$\gamma\ge0$. This relative clock is an explicit model parameter,
not a measured physical coupling constant.

Write $J_{d,\rho}(S)$ for the number of actual matches in state $S$
with that orientation and outside return. With $M$ the already-derived
growth matrix, the full-state generator obeys

$$\boxed{(GN)(S)=MN(S)+\gamma\sum_{d,\rho}
J_{d,\rho}(S)\,\Delta^{d,\rho}.}$$

More generally, for a function $f$ of the six counts, its rotation
contribution is exactly

$$\gamma\sum_{d,\rho}J_{d,\rho}(S)
\big[f(N+\Delta^{d,\rho})-f(N)\big].$$

The growth contribution remains the exact branching generator. This
is an exact conditional jump law given the raw boundary correlations,
not a closed dynamics for $N$. Nor has closure of $(N,J)$ been proved:
updates of the match correlations can require larger joint contexts.
We do not replace $J$ by products of one-site counts.

### A raw nonclosure witness at fixed genus

The states

$$S_A=\{(0,0,1),(1,2,3),(2,4,5),(4,3,5)\},$$

$$S_B=\{(0,0,1),(1,2,3),(2,4,5),(5,4,3)\}$$

both have genus zero and $N=(0,1,1,0,2,0)$. Under rate-one
reassociation, the jump $\Delta N=(0,1,0,0,-2,1)$ has rates zero and
one respectively. Their total rotation drift vectors are respectively
zero and $(0,0,-1,0,0,1)$. Thus even the first moment of $N$ fails to
close after enabling rotations; adding genus to the count vector does
not remove this counterexample.

## The local removal-probe count acquires a source term

Let $K=N_3$. In pure transparent growth it was a pure-death count with
rate $4K/49$. Among the 48 rotation channels, four increase $K$ by one,
four decrease it by one, and 40 leave it unchanged. Let $J_+,J_-$ count
the corresponding currently available matches. Then

$$\boxed{(GK)(S)=-\frac4{49}K(S)+\gamma[J_+(S)-J_-(S)].}$$

The new source term depends on actual four-port correlations. It is
not an independently prescribed birth rate or a force.

The saved genus-one, eight-relationship witness from the branching
calculation has $K=0$. Three of its legal rotations increase $K$ to
one, giving instantaneous source $3\gamma$. The handle itself has not
been created; it was already present and becomes susceptible to a
single-site genus-lowering perturbation again.

There is also an explicit two-move susceptibility witness: one of
those rotations, followed by a boundary-reversing growth rule at the
new type-3 site, changes genera $1\to1\to0$. The second move belongs
to the larger 152-rule catalogue and is **not** part of the selected
49-rule coupled control. This distinguishes preserved topology under
a restricted law from robustness against a larger perturbation class.

"Single-site" describes the support of the possible update. Evaluating
its susceptibility requires the outside ribbon return, potentially
through long paths. It is not a measurement obtainable from a fixed
small neighborhood alone.

## A rigorous detection bound

For a connected orientable trivalent ribbon graph of genus $g$,

$$\boxed{0\le K\le2g.}$$

A type-3 vertex has its three darts on one face, in the cyclic order
opposite to its vertex order. To prove the bound, delete edges dual
to a spanning tree of the face-adjacency graph. This merges the faces
into one without changing genus or disconnecting the graph. No deleted
edge touches a type-3 vertex: both sides of every edge incident to such
a vertex belong to its single face. Its three-dart order therefore
survives the face mergers.

Each surviving type-3 vertex contributes a trisection of the resulting
one-face map. [Chapuy's trisection lemma](https://www.irif.fr/~chapuy/articles/UnicellularExact.pdf)
gives exactly $2g$ trisections for that map, proving the bound. This is
an application of the known lemma, not a new trisection theorem.

Thus $K>0$ certifies positive **ribbon genus**, but $K=0$ does not
certify genus zero. At fixed genus its density is at most $2g/E$ and
vanishes as the graph grows, even when rotations restore susceptibility
sites. Averaged bulk measurements can miss a finite topological sector.
This does not imply nonplanarity of the underlying unordered graph:
the cyclic port structure is part of the ribbon invariant.

## Raw coupled evolution

The experiment executes growth and rotations in the same event stream.
At each state, with $E$ relationships and $R$ eligible matches, the
total rate is $E+\gamma R$. Growth consumes one relationship and
produces three; a rotation consumes two and produces two, with a fresh
atom. Shared storage indices do not make consumed relationships survive.

There are 32 independent runs per condition, grown to 512 relationships.
Three conditions start at the genus-one theta graph, with
$\gamma=0,1,10$. A genus-zero condition at $\gamma=1$ is retained as
a control. These are chosen experimental clock ratios, not a parameter
search claiming a physical optimum.

At 512 relationships, the genus-one results are:

| Rotation rate $\gamma$ | Mean $K$ | Fraction with $K=0$ | Mean instantaneous $GK$ |
| ---: | ---: | ---: | ---: |
| 0 | $1.531\pm0.110$ | 6.25% | $-0.1250\pm0.0090$ |
| 1 | $1.094\pm0.137$ | 25.00% | $-0.683\pm0.174$ |
| 10 | $0.469\pm0.135$ | 68.75% | $2.15\pm1.25$ |

Errors are one standard error across independent runs. The last column
evaluates the exact state-dependent drift, not a fitted slope. In
particular, the positive but noisy final drift at $\gamma=10$ does not
show equilibrium or a persistent positive trend. Although rotations
can restore probes, increasing their rate did not increase the endpoint
mean probe count in these runs. Creation and destruction both matter.

Every run retained its initial genus, as required by these two selected
rule families. The planar control had $K=0$ throughout the recorded
checkpoints. Across all conditions there were 32,640 growth events and
63,472 rotations. Saved results contain all run seeds, checkpoint
counts and propensities, plus a representative final raw graph per
condition; they do not contain all event histories.

## Consequence for the gauge program

We now have a coupled raw process and its exact one-site generator
term, with the missing boundary correlations identified explicitly.
The pure-growth branching equation and its probe-extinction law cannot
be imported unchanged into the interacting process. Topology is still
an invariant of the chosen ribbon-preserving rules, not a derived
electric charge or an independent matter sector.

The next mathematical question is the evolution and transport of the
four-port correlations: whether a tractable larger observable closes,
or whether a controlled approximation requires measurable memory terms.
Any such approximation must retain its error and assumptions rather
than presenting a product-of-populations closure as bottom-up physics.

[Boundary-channel calculation and raw witnesses](../tools/rewrite_boundary_reassociation.py) ·
[All 48 channels and nonclosure examples](../data/rewrite-boundary-reassociation.json) ·
[Coupled raw evolution](../tools/rewrite_coupled_topology.py) ·
[Recorded coupled runs](../data/rewrite-coupled-topology.json).

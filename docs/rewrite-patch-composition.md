# Composing local rewrite alternatives changes both response and interface

Two exact results follow when the previous one-patch experiment is composed
with an actual neighboring patch.

First, equality of a patch's complete first-contact law in one reference
environment is **not preserved by gluing it to a different environment**.
The previously indistinguishable pair has shared-channel first-contact
probabilities \(1/4\) and \(1/8\) beside the same evolving neighbor.

Second, a cross-patch event need not preserve the three-port interface.
A six-relationship witness, using the original neutral reassociation alone,
changes the cut from three edges to five under either assignment of the two
new relationships to the old patches. A fixed product of three-port fibers
therefore cannot describe the full interaction without changing its domain.

These are results about exact raw rewrite consequences, not a physical
force, a gauge-group identification, or persistent matter. They identify
what a composable candidate fiber description must retain and where its
interface must be allowed to change.

## Two independent growth choices, one actual shared boundary

Begin with the same theta seed

```math
\{(0,1,2),(1,2,0)\}.
```

Grow each of its two relationships once using any of the 49 transparent
outputs. Both growth events retain their old boundary atoms and consume
different relationship occurrences. Their orders commute up to names of
the fresh internal atoms; neither consumes an output of the other. The
calculation executes both orders for all \(49^2=2401\) choices.

For the left patch use its local boundary labels unchanged. The right
patch's local labels \((0,1,2)\) map to shared atoms \((1,2,0)\).
Its fresh internal atoms are distinct from the left patch's. This is the
sewing inherited from the raw seed, not a chosen interaction matrix.

Turn further growth off and enable all compatible fixed-size flips.
Before first cross-patch contact, an event either rewrites two relationships
inside one patch or consumes one relationship from each. All 9,212 internal
events across the 2,401 configurations agree with the separate open-patch
transition matrices. All 5,638 cross-patch events are retained, including
their produced raw graphs. These are exhaustive finite counts, not an
estimated distribution of natural states.

## Exact pre-contact composition law

Let \(H\) be the earlier 49-state internal raw-event count matrix and
\(Q=H-\operatorname{diag}(H\mathbf1)\) its unit-rate generator. Self-return
events cancel in \(Q\), but remain in \(H\) for event-count questions.
Internal events in one patch do not alter the other patch, so their joint
generator is the Kronecker sum

```math
Q\otimes I+I\otimes Q.
```

Write \(p_a(P)\) for the slot occupied by boundary atom \(a\) in patch
\(P\); the parent slot is 0 and child slots are 1 and 2. The seams at
shared atoms 0 and 1 are always neutral matches. Shared atom 2 permits
a child-child match exactly when

```math
g(P_L,P_R)=\mathbf1\{p_2(P_L)=p_1(P_R)\}=1.
```

This is the existing same-slot matching condition applied at the two
endpoints. No independent field, energy, or alignment preference has been
inserted. In 836 initial pairs the gate is open and in 1,565 it is closed.
The exact killed generator before first contact is consequently

```math
\boxed{K_{LR}=Q\otimes I+I\otimes Q-2I-\operatorname{diag}(g).}
```

The three contact channels have rates \((1,1,g)\). This formula is exact
on the pre-contact domain. It does not assert that the same domain or
generator remains valid after contact.

Separate internal evolution is therefore composable, but independent
survival probabilities are not: the killing term reads both endpoint
slots. In particular it cannot generally be written as a sum of one-patch
killing terms.

## A four-state response derived from actual patch components

The following are complete two-state internal components under the full
flip bank, not selected subsets of larger components:

```math
\begin{aligned}
L_0&=\{(0,3,4),(3,1,2),(5,4,5)\},&
L_1&=\{(0,1,3),(3,2,4),(5,4,5)\},\\
R_0&=\{(0,3,2),(3,4,1),(5,5,4)\},&
R_1&=\{(0,3,4),(4,1,2),(5,5,3)\}.
\end{aligned}
```

Each pair interchanges by one internal neutral rewrite. The left boundary
slot \(p_2\) is 2 then 1; the right slot \(p_1\) is also 2 then 1.
The joint contact gate is therefore

```math
g=\begin{pmatrix}1&0\\0&1\end{pmatrix}.
```

Its mixed difference is \(1-0-0+1=2\); any sum of a left-only and a
right-only function would have mixed difference zero. This establishes
non-additive contact eligibility without introducing a stochastic clock.
The binary indices label derived patch states, not supplied spins.

In the order \((L_0R_0,L_0R_1,L_1R_0,L_1R_1)\), the raw unit-rate
calculation gives

```math
K=\begin{pmatrix}
-5&1&1&0\\1&-4&0&1\\1&0&-4&1\\0&1&1&-5
\end{pmatrix},\qquad
B=\begin{pmatrix}1&1&1\\1&1&0\\1&1&0\\1&1&1\end{pmatrix}.
```

Solving \((-K)h=B_{\cdot,2}\) and \((-K)m=\mathbf1\) gives

```math
h=(1/4,1/8,1/8,1/4)^T,\qquad
m=(3/8,7/16,7/16,3/8)^T.
```

Here \(h\) is the probability that the first cross-patch event uses the
child-child seam; \(m\) is the mean first-contact time in the declared
clock. No claim about physical time or quantum probability is made.

For internal toggle rates \(a_L,a_R\), set \(c=a_L+a_R\). Let the
two neutral contacts have combined rate \(\kappa\) and the open
child-child contact rate \(\beta\). The matched/unmatched description
is an exact two-state reduction for this first-contact observation:

```math
K_{U,M}=\begin{pmatrix}-c-\kappa&c\\c&-c-\kappa-\beta\end{pmatrix}.
```

With \(D=\kappa(2c+\kappa)+\beta(c+\kappa)\),

```math
h_U=\frac{c\beta}{D},\quad h_M=\frac{(c+\kappa)\beta}{D},\qquad
m_U=\frac{2c+\kappa+\beta}{D},\quad m_M=\frac{2c+\kappa}{D}.
```

This reduction concerns the declared contact channels, not a complete
two-state model of the emitted graph or all subsequent observations.

## A concrete failure of context-independent response equivalence

In the [single-outside experiment](rewrite-boundary-response.md), \(R_0\)
and \(R_1\) have exactly the same first-contact time and channel law for
every time. They form the sole non-singleton class under all compatible
flips. Their equivalence is not a numerical approximation.

Glue either to \(L_0\) with the raw sewing above. The initial total
contact rates become 3 and 2, and the complete first child-child contact
probabilities become \(1/4\) and \(1/8\). Both neighbors continue to
evolve; neither is frozen to obtain the distinction.

Thus, writing \(\sim_{\rm ref}\) for equivalence in the earlier reference
probe and \(\bowtie\) for this sewing,

```math
R_0\sim_{\rm ref}R_1,
\qquad
L_0\bowtie R_0\not\sim_{\rm contact}L_0\bowtie R_1.
```

The earlier response equivalence is **not a congruence for composition**.
A universal interface cannot consist solely of that reference-environment
response kernel. It must retain how responses depend on the neighboring
port data, as the explicit slot-matching law does.

There is also a sharp finite lower bound. The earlier response columns
span a 48-dimensional subspace of functions on the 49 alternatives, all
equal on \(R_0,R_1\). The new context's immediate contact-rate observable
separates that pair and hence lies outside the subspace. Taken together,
these contexts span all 49 dimensions. No nontrivial exact state partition,
or smaller time-homogeneous linear response realization with a common state
encoding chosen before the context, reproduces all these contextual responses
on this finite family. This does not exclude
other observers, approximations, or other microscopic rule families.

## Contact itself can change the interface arity

Grow both seed relationships by the transparent triangle expansion

```math
(x,a,b)\longmapsto\{(x,u,v),(u,a,w),(v,w,b)\}.
```

The resulting left and right patches are

```math
\begin{aligned}
P_L&=\{(0,3,4),(3,1,5),(4,5,2)\},\\
P_R&=\{(1,6,7),(6,2,8),(7,8,0)\}.
\end{aligned}
```

Their cut consists of atoms \(\{0,1,2\}\). The original neutral rule
can act across atom 0:

```math
\{(7,8,0),(0,3,4)\}
\longrightarrow\{(7,9,4),(9,8,3)\}.
```

Keep the four untouched relationships in their original patches and put
one newly produced relationship in each patch. There are exactly two
assignments. Their cuts are respectively

```math
\{1,2,3,7,9\},\qquad \{1,2,4,8,9\}.
```

Both have five edges. Thus neither assignment preserves two three-port
patches. This is a raw counterexample using neutral reassociation alone;
it does not depend on enabling the additional child-child rule.

In the full two-growth census, 814 of the 5,638 cross events have five
cut edges under both assignments; 3,852 permit cuts of three and five;
972 give three under both. These are catalogue counts, not an evolved
stationary measure. A three-edge cut also does not by itself certify all
the original patch grammar and port conditions.

The claim is deliberately scoped to preserving ownership of the untouched
relationships and assigning one new relationship to each old patch.
Other reclusterings are not ruled out. But a connection on this particular
fixed three-port product cannot describe every contact as transport within
the same fiber family.

## What can be composed without hiding this change?

Keep the actual boundary darts, their incident slots, and the rewrite's
surviving-dart map. For any partition of a paired-incidence state into
patches, every two-relationship flip is either internal to one patch or
crosses exactly two patches. Summing those raw event operators gives an
exact decomposition of the global generator; disjoint internal events
commute. A cross operator must return the changed incidence data, not only
a contact label or an assumed map into the old product.

In the five-port witness, both new relationships have causal parents in
both old patches. An unambiguous *ancestry description* can retain the two
left survivors, the two right survivors, and the two mixed descendants as
three blocks. Their pairwise interfaces are \(\{1,2\}\), \(\{3,4\}\),
and \(\{7,8\}\); each block has four boundary darts. This records the
actual event without arbitrarily making a mixed descendant exclusively
left or right. It is not an extra variable controlling the rewrite rule,
nor a derived physical partition of space.

The mathematical requirement is therefore an interface-changing relation
between open-patch descriptions, with exact reconstruction and event
provenance. It is not, in general, a bijection between copies of one
preferred graph fiber. A choice of how to redescribe the same emitted raw
graph is distinct from choosing different raw growth outputs with different
future consequences.

### A correlation control, not evidence of a force

With initially independent uniform choices in the four-state example,
condition on no contact having happened. The matched fraction obeys

```math
\dot m=c(1-2m)-\beta m(1-m).
```

At unit raw rates \(c=2,\beta=1\), it approaches
\((5-\sqrt{17})/2\), while both binary marginals remain uniform.
The corresponding sign correlation is \(4-\sqrt{17}\). This correlation
comes from selecting histories that have avoided the open contact channel.
It is classical survival conditioning, not a derived interaction energy,
binding, or entanglement. Treating the gate as an Ising Hamiltonian would
add a law that this calculation has not derived.

## Next mathematical question

The useful next construction is a variable-interface observer whose
equivalences remain valid under allowed sewing and whose event maps compose
with the actual causal dependencies. The exact pre-contact product and
cross-interface replacement supply the starting operations; the two
counterexamples specify what a proposed reduction must not erase.

[Calculation](../tools/rewrite_patch_composition.py) ·
[All contact events and exact certificates](../data/rewrite-patch-composition.json).

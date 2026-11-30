# Actual cycle holonomy: flat forests and commuting annular twists

The square and hexagonal cycle metrics from the
[collective-cohomology calculation](rewrite-topology-changing-transport.md)
have nontrivial lattice isometry groups. Their actual reassociation
dynamics do **not** realize those groups: both complete components
have identity cycle holonomy.

This follows from a structural restriction of the raw rule, not an
insufficient search depth. Neutral components are disks or annuli.
After fixing their protected attachment ports, closed histories can
only contribute commuting twists around disjoint annular cores.
Forests have no such cores and therefore have flat transport.

These are restrictions on the resolved reassociation rule. They do
not classify growth-path comparisons, higher-incidence states, or
other rule classes, and they do not establish physical gauge fields.

## 1. The neutral decomposition is much more restrictive than a general surface

Retain the degree-two regime and the port imbalance $q=p-c$. Orient
each neutral edge from its parent-port occurrence to its child-port
occurrence. A relationship vertex has only one parent port, so its
outdegree in the neutral graph is at most one.

Every connected neutral component consequently has cycle rank at
most one. Its oriented ribbon thickening is therefore a disk or an
annulus, not a subsurface with a handle. Protected edge ends appear
as marked attachment intervals on its boundary.

A reassociation removes a neutral edge joining two distinct vertices
and introduces another neutral edge. Contracting either gives the
same four-port patch with the same cyclic boundary. This identifies
the neutral components before and after the move and their protected
attachment intervals. Components do not merge or exchange attachments
through a protected edge: that edge is never consumed by this rule.

Thus a whole reassociation history can be identified with changes
inside a fixed collection of disks and annuli, attached through the
same protected bands. The graph can change substantially inside
those pieces while this decomposition remains fixed.

## 2. A general upper bound on the realized holonomy

First retain labels for the protected attachment intervals and the
neutral components, and consider a closed history whose return
identification fixes these data. Call this the relative, or pure,
history class. If necessary, also label the two boundary circles of
each annulus. These are finite markings, not extra raw update rules.

A disk self-homeomorphism fixing its boundary is isotopic to the
identity. An annulus self-homeomorphism fixing its boundaries is
classified by an integer twist: lift the annulus to a strip, fix the
lower boundary, and read the integer displacement of the upper one.
Cutting along an arc reduces the remaining classification to the disk
case. Marked boundary intervals can be straightened to the fixed
boundary convention. An unmarked empty boundary can remove, rather
than add, a twist distinction. These are standard mapping-class
facts; see [Farb and Margalit](https://margalit.droppages.net/books.html).

Let $a_i$ be the image in capped homology of the core of neutral
annulus $i$. The cores are disjoint, so their intersection numbers
vanish. In an integral basis with intersection matrix $J$, a core
twist has the homological form, up to the direction convention,

$$T_i=I+N_i,\qquad N_i=a_i a_i^T J.$$

Because $a_i^TJa_j=0$ for all $i,j$,

$$N_iN_j=0,\qquad
\boxed{\prod_i T_i^{k_i}=I+\sum_i k_iN_i.}$$

Therefore the pure cycle holonomy is a subgroup of an abelian
multitwist group. This is an upper bound: not every integer twist
has been shown realizable in every neutral component, and a core
which is zero in capped homology contributes no homological action.

Allowing an unmarked return can permute the finite collection of
components and attachment ports. Passing to the subgroup fixing all
of them has finite index. The unmarked cycle-holonomy image is thus
**virtually abelian**, although finite permutations can make it
nonabelian. This does not equate a return automorphism with a newly
executed raw event.

The [collective form](rewrite-topology-changing-transport.md) has
kernel equal to the span of the neutral core classes. If that form
is positive-definite, all $a_i$ vanish in capped homology. In that
case the pure cycle holonomy is identity; only possible finite
return actions remain. This is stronger than merely bounding the
holonomy by the metric's lattice isometry group.

The restriction is specific to reassociation at fixed protected
attachments. General growth changes the decomposition and may fail
to induce any capped isomorphism. The theorem does not replace the
boundary-response analysis of those events.

## 3. Forests give an explicit flat trivialization

A neutral tree component has exactly one vertex whose parent port
is protected, hence a root at one end of a $q=+2$ edge. All its
terminal child ports belong to $q=-2$ edges. Its ordered triples are
precisely an ordered full binary tree with a fixed protected leaf
word. Reassociation changes its binary bracketing, preserving that
word and the root attachment.

For $n$ leaves there are $C_{n-1}$ bracketings. Their usual rotation
graph is the associahedron graph, a standard correspondence discussed
by [Lange and Pilaud](https://arxiv.org/abs/1307.4391). With the roots
and protected ends fixed, several components give a product of these
rotation graphs. Unmarked symmetries may identify components.

Collapse every neutral tree to a vertex. This induces an isomorphism
on graph homology because the contracted pieces are trees. The cyclic
order at each quotient vertex is determined by the root and ordered
leaf word, so the quotient ribbon graph is also fixed. Let $\Phi_S$
be its induced capped-homology identification. Every actual event
satisfies

$$T_{S\to S'}=\Phi_{S'}^{-1}\Phi_S.$$

Closed relative histories therefore act as identity. This is a
trivialization derived from the protected quotient, not a connection
matrix chosen to flatten the answer. It concerns cycle transport;
permutations of erased-and-recreated internal atom markings are a
different observable and can have different holonomy.

## 4. Complete square and hexagonal components

The square example has a four-leaf neutral tree with protected word
$(2,3,2,3)$ and a two-leaf tree with word $(5,5)$. The two root ends
belong to the same protected parent-parent edge.

The hexagonal example has corresponding words
$(2,8,3,2,8,3)$ and $(5,5)$. It has a six-leaf tree and a two-leaf tree.

The exact exploration found:

- Square: 5 states, 10 directed raw events, identity on every
  fundamental loop.
- Hexagonal: 42 states, 168 directed raw events, identity on every
  fundamental loop.

Every state in both components has trivial ordered-triple
automorphism group. Thus no nontrivial return-isomorphism choice was
hidden in those statements. Every event was enumerated from the raw
rule and its cycle map obtained from surviving darts. A spanning-tree
frame was assigned during exploration, and every non-tree edge had
identity residual transport. This establishes the complete loop
image, not just that a few sampled loops happened to close.

In particular the square lattice's order-four isometry group and the
hexagonal lattice's order-six group are not the realized holonomy in
these examples. Calling them derived gauge groups would be incorrect.

## 5. Two independent twists are genuinely realizable

For contrast, consider the explicitly constructed connected state

$$S=\{(0,1,2),(1,3,0),(8,2,3),
(4,5,6),(5,7,4),(8,6,7)\}.$$

It has genus two, two neutral annuli and two neutral disks. It is a
declared seed for this calculation, not a claim of spontaneous
genus-two formation in a simulation.

Fix the persistent protected atoms $2,3,6,7,8$ when identifying an
event target with the source. There are exactly four actual raw
matches, and every one has a unique protected-fixed return. Their
homology matrices are

$$U_1^{\pm1}=\begin{pmatrix}
1&\pm1&0&0\\0&1&0&0\\0&0&1&0\\0&0&0&1
\end{pmatrix},\qquad
U_2^{\pm1}=\begin{pmatrix}
1&0&0&0\\0&1&0&0\\0&0&1&\pm1\\0&0&0&1
\end{pmatrix}.$$

Their independent nilpotent parts have pairwise zero products. Since
the two integer coefficients are independently realized by repetition,
the relative homology image is exactly $\mathbb Z^2$.

In these coordinates,

$$Q_{\rm coll}=\operatorname{diag}(0,2,0,2),\qquad
L=\operatorname{span}(e_1,e_3).$$

The shears lie along the metric's null directions, as the general
argument predicts. The bare state has two automorphisms, while the
protected-fixed state has one; this is why the return convention is
reported explicitly.

## 6. Why an A-type lattice can appear without its Lie-group dynamics

The hexagonal shape has a direct combinatorial explanation. Construct
a rooted neutral binary tree whose ordered protected leaves are

$$1,2,\ldots,m,1,2,\ldots,m.$$

Pair equal leaves into protected child-child edges. Join its root to
the root of a one-vertex tree with one repeated leaf label, using a
protected parent-parent edge. This defines a family of valid raw
states with $2m$ relationship vertices. It is a diagnostic
construction; the larger family members were not produced by an
evolutionary search.

After contracting the neutral forest, the main piece is a chord
diagram with $m$ mutually interleaved chords. Number its $2m$ darts
cyclically. The face permutation advances by $m+1$, so its boundary
count is

$$\gcd(2m,m+1)=\begin{cases}1,&m\text{ even},\\2,&m\text{ odd}.
\end{cases}$$

The other loop supplies a separate boundary class and does not
contribute to capped homology. The total genus is $\lfloor m/2\rfloor$.

For even $m$, the main boundary chain is zero, and the collective
cycle metric is the cubic lattice $\mathbb Z^m$ with its counting
form. For odd $m$, the two main boundary chains are opposite
alternating-sign vectors. Reversing coordinate signs turns the flat
protected-coefficient constraint into

$$x_1+\cdots+x_m=0.$$

Its integral solutions with the counting inner product form the
standard root lattice $A_{m-1}$. The paired cycle quotient carries
the dual lattice $A_{m-1}^*$. In dual integral bases the two Gram
matrices are

$$G_{\rm root}=I+\mathbf1\mathbf1^T,\qquad
G_{\rm cycle}=I-\frac1m\mathbf1\mathbf1^T,
\qquad \det G_{\rm cycle}=\frac1m,$$

where the matrices have size $m-1$. Root and dual lattices here have
their standard meaning; see [Engel, Michel and Senechal](https://www.ihes.fr/~/vergne/LouisMichel/publications/LatticeGeometry.pdf).

The exact calculation evaluates constructed members $m=2,\ldots,7$.
Their cycle-metric determinants are respectively
$1,1/3,1,1/5,1,1/7$, as predicted. The $m=2,3$ members lie in the
previously explored square and hexagonal components. Only those two
full components were enumerated. Larger orbit sizes in the data are
Catalan predictions, not claimed completed explorations.

This family can display $A_2,A_4,A_6,\ldots$ coefficient lattices
while its rooted reassociation transport remains flat. A root-lattice
identification alone therefore does not derive $SU(3)$, Yang-Mills
interactions, or the Standard Model. It can arise from boundary
cancellation and an explicit counting metric with no corresponding
dynamical group action.

## 7. Consequence for the research direction

Increasing node count or accelerating the same resolved reassociation
rule cannot remove the disk-and-annulus restriction. To find richer
transport dynamics we must examine mechanisms which actually escape
it, such as the already declared growth events that change the neutral
decomposition, or the higher-incidence sector. That is a mathematical
requirement, not a reason to insert a desired gauge group by hand.

The result concerns this cycle-homology observable and this rule. It
does not exclude all nonabelian observables, quantum constructions,
or physical emergence from other Wolfram-model rules.

The [exact calculation](../tools/rewrite_forest_holonomy.py) and
[saved event data](../data/rewrite-forest-holonomy.json) distinguish the
complete two-component explorations, the constructed two-handle
example, and the constructed lattice family. The general disk/annulus
argument supplies the bound beyond those finite examples; it uses
standard topology and does not claim a new general theorem about
mapping-class groups.

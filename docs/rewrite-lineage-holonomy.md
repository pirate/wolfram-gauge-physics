# Rewrite-derived lineage transport: nontrivial holonomy, but not a persistent object

The [reassociation experiment](rewrite-derived-tree-fibers.md) generated
an internal cycle but found that its patch boundary breaks at rate one.
Following the replacement node instead produces a different construction:
actual events supply bijections between the existing internal features
of successive raw states. These maps have nontrivial history holonomy.

This does not repair patch persistence by itself. A lineage annotation
survives by its tracking convention, while the subtree it annotates
changes. The construction below separates that distinction exactly.

The pentagon label exchange is established mathematics, equivalent to
flipping labelled diagonals in convex-polygon triangulations. See
[Lubiw, Masárová, and Wagner](https://arxiv.org/abs/1710.02741), whose
work treats much more general planar point sets. Here we specialize the
construction to our raw relational events and derive its consequences
for candidate fibers, compatible geometry, and structural persistence.
We do not claim priority for the label-exchange theorem.

## Two different meanings of fiber

Let $\mathcal T_n$ denote the complete reassociation graph of rooted
ordered binary trees with $n$ boundary leaves. Previously, this entire
graph was a fiber over the observer that retained only the boundary.

Here the base is instead the **configuration graph** $\mathcal T_n$.
Over each raw tree $T$, let

$$E_T=\{\text{non-root internal nodes of }T\},\qquad |E_T|=m=n-2.$$

Each node can be identified invariantly by its descendant leaf interval,
or proper clade. A point $(T,c)$ is a raw tree together with an observer
mark on one of its existing internal nodes. Marks are not added to the
rewrite matching conditions or rates. These fibers are sets of features,
not multiple physically distinct raw states, and no fiber adjacency has
yet been defined.

A local rotation preserves all but one proper clade. It removes the
internal node of one consumed relationship and creates one fresh node.
Define its transport by

$$\boxed{\tau_{T,T'}(c)=
\begin{cases}
c,&c\in E_T\cap E_{T'},\\
c_{\mathrm{new}},&c=c_{\mathrm{removed}}.
\end{cases}}$$

This is a bijection determined by the actual event; the inverse event
supplies its inverse. It commutes with arbitrary internal vertex
renaming. The replacement-lineage convention is explicit: mathematical
uniqueness of the correspondence does not prove physical identity of
the removed and produced structures.

Every base edge lifts uniquely from each marked state. Thus the marked
state graph is an $m$-sheet graph covering of $\mathcal T_n$. This is
transport over a graph of configurations, not over emergent spatial
positions. That distinction is necessary before interpreting any loop
as a physical gauge measurement.

## A pentagon swaps lineages; a commuting square does not

For four leaves, start with $(((ab)c)d)$ and its two proper clades
$ab,abc$. Follow the five actual rotations

$$(((ab)c)d)\to((ab)(cd))\to(a(b(cd)))
\to(a((bc)d))\to((a(bc))d)\to(((ab)c)d).$$

The tree returns to its initial shape, but replacement tracking exchanges
the two initial lineages. This permutation is unchanged by internal
renaming, except for conjugation by a different ordering of the feature
set. In contrast, two independent rotations commute and their four-step
square has identity lineage transport.

The swap therefore survives a quotient that merely exchanges independent
events. It does not descend to a quotient that additionally declares
every pentagon to be an identity history. Such a coherence quotient
would discard the recorded lineage information.

### The full holonomy group is determined, not selected

Keep only the internal nodes and their parent–child edges in a fixed
tree. They form a connected tree with $m$ edges. A proper clade labels
one of those edges. Two such edges sharing a node lie in a local
three-internal-node patch, with four subtrees attached to its boundary.
Its pentagon of reassociations swaps exactly those two lineages and
fixes every other lineage.

The graph of such adjacent edge pairs is the line graph of a connected
tree, hence connected. Transpositions along the edges of any connected
graph generate all permutations of its vertices: adjacent exchanges
along a path produce a transposition of its endpoints. Therefore

$$\boxed{\operatorname{Hol}(\mathcal T_n,E)=S_{n-2},\qquad n\ge4.}$$

This proof uses all permitted rewrites, with no protected patch and no
postselected direction. Finite exploration independently composes the
actual event maps around spanning-tree fundamental loops and enumerates
the generated permutation group:

| Leaves | Base states | Feature fiber size | Holonomy group order | One-mark states |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 5 | 2 | 2 | 10 |
| 5 | 14 | 3 | 6 | 42 |
| 6 | 42 | 4 | 24 | 168 |
| 7 | 132 | 5 | 120 | 660 |

The complete short-cycle census has respectively $0,3,28,180$ squares
and $1,6,28,120$ pentagons. Every square fixes all features, and every
pentagon moves exactly two. These are exact finite counts, not random
samples or a numerical inference of the general group.

The one-mark covering is connected because this holonomy acts
transitively. But for $m\ge3$ it has no nonidentity deck transformation
over the fixed base: such a transformation would centralize all of
$S_m$ on $m$ points, whose centralizer is trivial. Holonomy, global
cover symmetries, and arbitrary local frame relabelings are different
notions; none should simply be called the physical gauge group.

## A restriction on geometry compatible with this transport

Suppose a simple graph adjacency on every feature fiber is required to
be preserved by every event transport. At a fixed tree it must then be
preserved by every closed-loop permutation, hence by $S_m$.
That group is transitive on unordered pairs of distinct features.
Consequently

$$\boxed{\text{A parallel simple fiber graph is complete or empty.}}$$

Likewise, a parallel metric gives the same distance to every distinct
pair. A symmetric matrix preserved by all these permutations has the
form

$$M=aI+b\mathbf1\mathbf1^T.$$

It has only the constant and zero-sum eigenspaces. In particular this
lineage transport cannot preserve a resolved cycle geometry with four
or more vertices. Attaching the earlier $C_p$ adjacency would contradict
the transport actually derived from the rewrites.

This is not a prohibition of all fiber geometry. Intrinsic parent–child
relations between the marked internal nodes can be recorded, but they
are generally **not preserved** by these maps. One can investigate
changing, nonparallel fiber geometry; one cannot silently treat it as
a fixed template transported by graph isomorphisms.

The follow-up [holonomy locality calculation](rewrite-holonomy-locality.md)
does this explicitly: elementary loop defects determine the line-graph
Laplacian of the internal tree, and a size-independent inequality bounds
its spatial variation by the original marked-rewrite Dirichlet form.
This gives a constraint on slow observables without requiring exact
parallel transport of a fixed fiber geometry.

## Why permanent lineage does not imply permanent structure

Under rate one per valid rotation, a tree has $m=n-2$ outgoing events.
The lifted one-mark graph has the same degree and inverse-paired edges.
Its uniform stationary measure is therefore explicit:

$$\pi(T,c)=\frac1{(n-2)C_{n-1}},\qquad
C_j=\frac1{j+1}\binom{2j}{j}.$$

This is a stationary counting measure for the chosen finite stochastic
experiment, not a physical probability postulate for all rewrite models.
Exactly one event in each marked state replaces the marked clade.
Thus its leaf interval changes at rate one even though its observer
label is never lost.

Let $K$ be the number of leaves in the currently marked subtree.
A specified contiguous interval of $k$ leaves occurs as a clade in
$C_{k-1}C_{n-k}$ trees: choose its inside tree and the contracted outside
tree independently. There are $n-k+1$ possible intervals. Therefore

$$\boxed{\Pr_\pi(K=k)=
\frac{(n-k+1)C_{k-1}C_{n-k}}{(n-2)C_{n-1}},
\quad 2\le k\le n-1.}$$

For fixed $k$ as $n\to\infty$,

$$\Pr_\pi(K=k)\longrightarrow\frac{C_{k-1}}{4^{k-1}}
\sim\frac1{\sqrt\pi\,(k-1)^{3/2}}\quad(k\to\infty).$$

The limiting masses sum to one, from
$\sum_{j\ge0}C_j/4^j=2$, but their mean is infinite. At finite $n$,

$$\boxed{\mathbb E_\pi K
=\frac{4^{n-1}/C_{n-1}-2n}{n-2}
=\sqrt{\pi n}-2+O(n^{-1/2}).}$$

For completeness, the mean identity follows by summing leaf depths.
If $P_n$ is the sum of external path lengths over all $n$-leaf trees,
root splitting gives
$P_n=2\sum_{j=1}^{n-1}P_jC_{n-j-1}+nC_{n-1}$ for $n\ge2$,
with $P_1=0$. Its solution is
$P_n=4^{n-1}-nC_{n-1}$. Summing proper-clade sizes removes the root's
$n$ leaves from each tree, giving the displayed mean.

At $n=8,16,64,256$ the exact mean sizes are approximately
$3.69852,5.62528,12.48656,26.52492$. A four-leaf marked patch occupies
only a fraction tending to $5/64$ of the stationary ensemble. The
annotation survives while its associated internal state space ranges
over different Catalan sizes.

### Exact replacement rates expose hidden context

At a boundary event write the local pattern as
$((A B)C)\leftrightarrow(A(B C))$. If $A,B,C$ contain $i,j,c$ leaves,
the replaced mark changes size from $k=i+j$ to $\ell=j+c$.
The exact number of marked states with that replacement is

$$R_n(k,\ell)=2\sum_{\substack{1\le j<\min(k,\ell)\\k+\ell-j\le n}}
(n-k-\ell+j+1)C_{n-k-\ell+j}
C_{k-j-1}C_{j-1}C_{\ell-j-1}.$$

The factors count the outside context and the three inside trees; two
orientations give the factor two. This expression is symmetric in
$k,\ell$, and its row sum is
$N_n(k)=(n-k+1)C_{k-1}C_{n-k}$.
Consequently $R_n(k,\ell)/N_n(k)$ gives the exact stationary conditional
replacement rates, including size-preserving replacements. Equivalently,
these are target-size probabilities at a stationary replacement event,
conditioned on its pre-event size $k$, since the replacement hazard is
always one. They are not the law of the first future replacement given
an arbitrary current size, nor a closed evolution law for the size history.

Its fixed-size large-$n$ limit is

$$q_\infty(k,\ell)=
\frac2{C_{k-1}}
\sum_{j=1}^{\min(k,\ell)-1}
\frac{C_{k-j-1}C_{j-1}C_{\ell-j-1}}{4^{\ell-j}}.$$

For $k=4$, the replacement goes to sizes $2,3,4,>4$ with limiting
conditional fractions

$$\frac15,\qquad\frac3{20},\qquad\frac14,\qquad\frac25.$$

Even retaining size rather than exact leaf membership does not produce
a fixed four-leaf internal system.

Size alone is not Markov: in $(((ab)c)d)$, a mark on $ab$ is replaced
by $bc$, retaining size two. In $((ab)(cd))$, a mark on the same $ab$
is replaced by $bcd$, growing to size three. The two states have the
same marked size and interval but different instantaneous size drift.
Exponentiating the averaged size rates would insert a closure that the
raw dynamics does not have.

## Passivity is an exact boundary on the interpretation

For every raw rewrite path and initial mark, there is exactly one marked
lift, with the same event rates. Forgetting the marker reproduces the
original reassociation process path by path. Adding all possible initial
marks multiplies every raw path count by the same factor $m$; tracking
a full ordering of all features multiplies it by $m!$.

Thus lineage holonomy creates no force, no feedback on the bare tree,
and no curvature-dependent equilibrium weight. Requiring a mark to
return at the end of a closed raw path would weight that path by the
number of fixed points of its holonomy, but this is a selected return
observable, not a newly derived law of motion. Choosing the sign of a
permutation as a quantum amplitude would likewise be an additional
postulate, not a derivation of fermionic statistics.

The useful next mathematical question is how the tree's changing
intrinsic feature geometry relates to this transport. Unlike passive
labels, that geometry is part of the raw relational state and can
affect future matches. The result here supplies explicit maps and
overlap holonomies for that question, while showing why label survival
alone does not answer the persistence problem.

The [geometric-response calculation](rewrite-geometry-response.md)
now derives an exact rank-two change of the full raw Laplacian and of
its harmonic boundary response. It retains boundary attachments that
an internal-only graph misses, while showing that closed lineage
holonomy leaves no residual change in the final boundary operator.

The [exact calculation](../tools/rewrite_lineage_holonomy.py) and
[saved permutations, cycles, and size counts](../data/rewrite-lineage-holonomy.json)
retain the finite witnesses. No original gauge rule, probability law,
viewer, or CI configuration was changed.

# Cycle transport derived from the raw rewrite rule

The smallest resolved genus-one example has nontrivial integral cycle
transport even though its unmarked isomorphism class never changes. Its
two actual updates generate precisely the shear subgroup

$$U^k=\begin{pmatrix}1&k\\0&1\end{pmatrix},\qquad k\in\mathbb Z.$$

This is a derived action, not a selected gauge group. It also gives a
sharp obstruction: there is no positive-definite quadratic norm on this
two-dimensional cycle space preserved by the action. The cycles cannot
simply be renamed quantum amplitudes.

The [protected-cohomology follow-up](rewrite-protected-cohomology.md)
shows how growth can remove that degeneracy in a descendant: a counting
form built from protected edge measurements becomes positive-definite,
and the available holonomy is correspondingly restricted. This does not
contradict the obstruction for the original seed.

A second result explains part of the restriction. On any resolved
state, contracting all zero-imbalance edges gives an **exactly conserved
abstract multigraph** under reassociation. Its homology constrains which
cycle transformations the rule can generate.

There is also a compatible growth result: every one of the 49
boundary-transparent growth rules adds one graph cycle, but that cycle
is precisely a new boundary class. Patch collapse therefore induces an
integral isomorphism on capped homology. We obtain fixed-rank handle-cycle
transport through growing graphs without padding their cycle matrices.

These are results about the specified finite relational rule. They do
not establish physical gauge fields, spacetime, or molecular dynamics.
Whitehead moves and their actions on marked fatgraphs are established
mathematics; see [Bene's mapping-class factorization paper](https://arxiv.org/abs/0904.4067).
The contribution here is the explicit transport and restrictions for
our actual, port-restricted rewrite system, not a new general theorem
about mapping-class groups.

## 1. What is the cycle space?

Restrict to the resolved sector: each atom occurs exactly twice.
Each ordered triple becomes a trivalent vertex, and each atom becomes
an edge joining its two occurrences. Loops and parallel edges are
retained. The order of the three ports supplies the ribbon rotation.

Let $R$ be the number of relationship vertices, $A$ the number of atom
edges, and $C$ the component count. Choose edge orientations only to
write coordinates. With signed incidence matrix $B$,

$$H_1(G;\mathbb Z)=\ker_{\mathbb Z}B,
\qquad \operatorname{rank}H_1=A-R+C.$$

The ribbon graph thickens to an oriented surface with boundary; this
surface retracts to the graph, so its first homology is the same.
This is the standard [ribbon-graph construction](https://doc.sagemath.org/html/en/reference/discrete_geometry/sage/geometry/ribbon_graph.html).
Boundary walks are **not generally contractible in the graph**. If there
are $F$ boundary components, their homology classes span a subspace of
rank $F-C$. Quotienting by those classes gives the homology of the
capped surface, of rank $2g$.

That quotient is an explicitly identified topological readout, not a
claim that physical disks or a two-dimensional space were generated.
For a connected one-boundary genus-one graph the boundary class is
already zero in abelian homology, so its graph homology itself has rank
two. The boundary loop can still be nontrivial in the fundamental group.

## 2. Transport without supplying a connection matrix

Use the same fresh-atom rules as the
[shared-incidence calculation](rewrite-shared-incidence.md):

$$\{(x,y,c),(y,a,b)\}\longrightarrow\{(x,a,w),(w,b,c)\},$$

$$\{(x,a,y),(y,b,c)\}\longrightarrow\{(x,w,c),(w,a,b)\}.$$

In the resolved sector, the removed edge $y$ joins the two distinct
consumed relationship vertices. Collapse it. Collapsing the new edge
$w$ on the other side gives the same four-port patch, with the surviving
ports identified by the rule. Both contractions are homotopy
equivalences of graphs. Thus they induce an integral cycle isomorphism.

It can be calculated without choosing any group or metric:

1. Carry each surviving edge coefficient through its actual dart
   correspondence, correcting for a reversal of the coordinate orientation.
2. Choose the new edge coefficient so that $B'z'=0$ at its two endpoints.

The coefficient is unique: the new edge joins two different vertices,
and the contracted cycle already has zero boundary. The inverse local
move reverses this construction. Arbitrary edge orientations and cycle
bases change the displayed coordinates, not the underlying transport.

The transport also carries the boundary-class subspace to the boundary-class
subspace because the move preserves the cyclic four-port boundary.
Consequently it descends to the capped homology quotient when that
readout is used. No surface metric is required.

## 3. Exact genus-one holonomy

Take the raw state

$$T=\{(0,1,2),(1,2,0)\}.$$

Orient its three atom edges from relationship occurrence 0 to occurrence
1. In atom order $(0,1,2)$,

$$B=\begin{pmatrix}-1&-1&-1\\1&1&1\end{pmatrix},\qquad
Z=(c_1\ c_2)=\begin{pmatrix}-1&-1\\1&0\\0&1\end{pmatrix}.$$

There is one boundary component. Its boundary chain is zero, so no
nontrivial capping quotient was used to obtain this rank-two space.
For comparison, the planar theta state $\{(0,1,2),(1,0,2)\}$ has graph
homology rank two but boundary subspace rank two and capped rank zero.

There are exactly two valid raw matches at $T$:

- Forward: consume outer occurrence 0 and inner occurrence 1, obtaining
  $\{(0,2,3),(3,0,2)\}$. Its unique ordered-triple isomorphism back to
  $T$ sends atoms $(0,2,3)\mapsto(1,2,0)$ and swaps the occurrences.
- Inverse: consume outer occurrence 1 and inner occurrence 0, obtaining
  $\{(1,3,2),(3,2,1)\}$. Its unique return isomorphism sends
  $(1,2,3)\mapsto(0,2,1)$ and keeps the occurrence order.

Apply the contraction transport and then these return identifications:

$$c_1\mapsto c_1,\qquad c_2\mapsto c_2\pm c_1.$$

The two matrices are therefore

$$U_+=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
U_-=\begin{pmatrix}1&-1\\0&1\end{pmatrix}=U_+^{-1}.$$

Every later unmarked state is again isomorphic to $T$, with the same
two options and no nontrivial ordered-triple automorphism. Every closed
history therefore acts as $U_+^k$, and every integer $k$ is realized.
Since $U_+^k=I$ only for $k=0$, the holonomy image is exactly
$\mathbb Z$, **not all of $SL(2,\mathbb Z)$**. A change of base cycle
basis conjugates the representation.

Contracting atom edge 0 gives the oriented cyclic word
$1^+2^+1^-2^-$. Choosing the corresponding surface orientation gives

$$J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad U_\pm^TJU_\pm=J.$$

This is preservation of the intersection pairing, not of a probability
norm. For a symmetric candidate norm matrix,

$$Q=\begin{pmatrix}a&b\\b&c\end{pmatrix},\qquad
U_+^TQU_+-Q=\begin{pmatrix}0&a\\a&a+2b\end{pmatrix}.$$

Invariance forces $a=b=0$, leaving a degenerate form. Thus this real
rank-two representation admits no invariant positive-definite metric.
The same obstruction rules out a positive-definite Hermitian norm on
its complexification. This is not a no-go theorem for every possible
quantization or higher-dimensional representation; those would require
additional constructions which have not been derived here.

## 4. A conserved quotient graph explains the restriction

For a resolved atom edge, the existing port imbalance is
$q=p-c\in\{-2,0,+2\}$. Call an edge *neutral* if $q=0$ and *protected*
otherwise. These names describe combinatorial port counts, not electric
charge. Every removed edge and every new edge of a reassociation is
neutral. Every protected edge survives, with both its external ports
carried through the actual update.

Let $G_0$ be the spanning subgraph containing just neutral edges, with
isolated vertices retained. Define $\mathcal Q$ by contracting each
connected component of $G_0$ to a vertex and retaining every protected
edge, including loops and multiplicities.

**Proposition.** $\mathcal Q$, with its persistent protected atom edges
and their imbalance labels, is invariant under every resolved
reassociation.

**Proof.** The removed neutral edge lies inside one component of $G_0$.
Its contraction gives the same neutral-edge patch as contraction of
the new neutral edge. Every surviving neutral port has the same image
in that common contraction. Hence the components before and after
correspond, and every protected edge end attaches to the corresponding
component. These are exactly the incidence data of $\mathcal Q$.
This contracts components as abstract graphs; it does not presume that
a cyclic neutral component can be collapsed as a ribbon disk. $\square$

There is a useful exact sequence, written over $\mathbb F_2$ to avoid
adding orientation markings to protected edges:

$$0\longrightarrow H_1(G_0;\mathbb F_2)
\longrightarrow H_1(G;\mathbb F_2)
\overset{\pi}{\longrightarrow}H_1(\mathcal Q;\mathbb F_2)
\longrightarrow0.$$

The map $\pi$ retains the protected-edge coefficients. A graph cycle
has even incidence at every contracted neutral component. Conversely,
any even set of protected ends inside a connected neutral component
can be paired by neutral paths; these paths lift each quotient cycle.
The kernel consists exactly of cycles supported on neutral edges.

If $A_0$ and $C_0$ are the neutral edge and neutral component counts,

$$\dim H_1(G_0)=A_0-R+C_0,\qquad
\dim H_1(\mathcal Q)=|P|-C_0+C.$$

Transport commutes with $\pi$. A closed history that retains the
protected-edge identification acts as the identity on this quotient
homology. After choosing a splitting, its matrix has the block form

$$\begin{pmatrix}A&B\\0&I\end{pmatrix}\quad\text{over }\mathbb F_2.$$

If the final isomorphism permutes protected edges, include the induced
quotient automorphism instead of asserting the lower block is $I$.
In particular, when $G_0$ is a forest, this marked quotient captures
all mod-two cycle data and its closed-history action is trivial.
This last statement is over $\mathbb F_2$; it does not exclude even
integer shears on integral homology.

For $T$, neutral edges 0 and 1 form one cycle. The protected edge 2 has
$q=-2$ and becomes a loop in $\mathcal Q$. Both sides of the exact
sequence have dimension one. Direct integral transport fixes the
coefficient on edge 2, namely the $c_2$ coordinate, while allowing a
neutral cycle to be added. Together with the intersection pairing this
explains the observed shear form. Flipping the third theta edge to
manufacture more generators would violate the actual matching rule:
that edge has two child ports, not a parent and a child.

This invariant is specific to reassociation in the resolved sector.
The separately introduced growth rules can add protected edges and
new cycles; the proposition does not assert invariance under growth.

## 5. Growth adds a boundary cycle, not an arbitrary fiber coordinate

Now include the [49 boundary-transparent growth rules](rewrite-growth-classification.md).
Each replaces one trivalent vertex by a connected three-vertex patch
with three internal edges and three external ports. Its internal graph
has cycle rank one. Its ribbon thickening has two boundary components:
one carries all three external ports in their original cyclic order,
and the other carries none. It is an annulus with a marked outer boundary.

Let $G'$ be the grown graph. Collapse the connected internal patch to
the old vertex to obtain a graph map $p:G'\to G$. There is an exact
sequence over the integers,

$$0\longrightarrow\mathbb Z[\ell]
\longrightarrow H_1(G';\mathbb Z)
\overset{p_*}{\longrightarrow}H_1(G;\mathbb Z)
\longrightarrow0.$$

Here $\ell$ is the internal patch cycle. Surjectivity follows by routing
the old cycle's external ends through the connected patch. The kernel
is the rank-one homology of that patch. A lift is not unique: two lifts
of the same old class differ by an integer multiple of $\ell$.

Crucially, the new boundary component with no external ports represents
$\pm[\ell]$, a primitive generator, because it is a boundary of the
annular patch. Let $D$ and $D'$ denote the subgroups generated by all
ribbon boundary classes. Boundary transparency gives

$$p_*(D')=D,\qquad\ker p_*\subseteq D'.$$

The first equality follows by following each old boundary through the
patch: its external return is unchanged. The new empty boundary maps
to zero. The primitive-generator statement ensures this is an integral
result, not merely equality of dimensions over the rationals. Therefore

$$\boxed{\bar p_*:
H_1(G';\mathbb Z)/D'\ \xrightarrow{\ \cong\ }
H_1(G;\mathbb Z)/D.}$$

Equivalently, fill the new empty boundary of the annulus. The patch
becomes a disk with the original cyclically ordered external ports.
This recovers the old local capped surface and preserves its integral
intersection pairing. The inverse of $\bar p_*$ supplies forward
handle-cycle transport. It is an inverse on this readout, **not an
inverse raw growth event**.

Thus a coupled history of resolved reassociations and these 49 growth
rules carries an integral rank-$2g$ homology space with invertible,
intersection-preserving maps. The raw graph cycle rank still increases
at every growth event. The fixed rank comes from the specified capping
readout and the selected topology-preserving rule subset; it is not a
claim that arbitrary growth dynamically selects fixed genus.

Disjoint growth contractions commute under their natural surviving-port
identifications. This supplies consistency for independent growth
events, not equality for arbitrary histories that end at isomorphic
graphs: the shear example already shows that such histories can retain
nontrivial transport.

The exact calculation evaluates all 49 patches at both occurrences of
the planar and toroidal theta seeds, giving 196 chain projections. In
each, the graph-cycle rank rises by one, the boundary rank rises by
one, and the projected boundary space equals the old one. The annulus
argument above establishes the arbitrary-context and integral claims.

This result does not extend automatically to the full 152-rule growth
catalogue. Other external return permutations can change genus, so the
capped homology ranks can differ. Even when ranks happen to agree, a
map must still be shown to respect the boundary subgroups.

## 6. What is observable, and what remains missing?

The quotient graph $\mathcal Q$ is a statistic of the current raw state.
By contrast, a particular transported cycle marking records a history.
The unmarked toroidal state is unchanged, so its current isomorphism
class cannot reveal how many shears have accumulated. The marking is
not an extra physical degree of freedom of the original rule and does
not feed back into its transitions.

If the two matches are assigned rate one, the net shear is a classical
walk $K(t)=N_+(t)-N_-(t)$ with independent rate-one Poisson counts:

$$\mathbb E K(t)=0,\qquad\operatorname{Var}K(t)=2t,
\qquad U(t)=I+K(t)(U_+-I).$$

The rate assignment is an explicit clock choice. This history process
is neither quantum interference nor a propagating force.

The next mathematical bottleneck is the holonomy generated by mixed
growth-and-reassociation histories, and what survives when the
topology-preserving growth restriction is removed. The two-state-move
shear subgroup is not a characterization of the larger growing system.
A physical interpretation also needs a raw-state observable whose
dynamics depend on the proposed internal structure, rather than solely
on a passive cycle marking. Neither an energy nor quantum amplitudes
have been derived by constructing these topological transports.

## Reproducible derivation

The [exact calculation](../tools/rewrite_homology_transport.py) constructs
incidence and boundary matrices from actual triples, uses the existing
raw-match enumerator, transports cycles by surviving darts, enumerates
the return isomorphisms, and solves the invariant-metric equations.
It also constructs the transparent-growth collapse maps.
Its [output](../data/rewrite-homology-transport.json) retains both raw
targets and the chain-level maps. The propositions above give the
arguments beyond these two seed calculations.

```sh
uv run --offline --with sympy --with numpy --with networkx python tools/rewrite_homology_transport.py
```

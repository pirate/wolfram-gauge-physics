# Collective port obstructions: a reachable three-way cancellation

A six-relationship descendant of the toroidal seed exhibits an exact
three-way cancellation: reflecting any one or any two vertices of one
bipartition gives a nonflat port connection, while reflecting all three
restores flatness. The same pattern is realized by actual growth patches,
without adding reflection as a raw rule.

The calculation connects the port connection to classical Heawood/Tait
graph-coloring algebra. That correspondence is established mathematics,
not a newly discovered physical gauge group. Our concrete additions are
the reachable raw example, its growth realization, and an exact obstruction
representation usable across these rewrite states.

Crucially, cancellation of a global constraint is not a demonstrated
physical interaction. The three chosen growth events act on distinct
original relationships and commute up to fresh names. No binding energy,
causal influence between those events, or three-body force follows.

## 1. The complete obstruction, not a binary flatness label

Fix a raw resolved state and orient its atom edges for coordinates. For
edge \(e\) joining port \(p\) of vertex \(v\) to port \(q\) of vertex \(w\),
define a sparse endpoint matrix \(D\) by adding \(-p\) at \((e,v)\) and
\(+q\) at \((e,w)\). Both contributions are included for a self-loop.
Let \(Z\) be an integral fundamental graph-cycle basis. Set

\[
Q=Z^T D\pmod3.
\]

Use signs \(s_v\in\{+1,-1\}\) to describe whether the reference cyclic
order at each vertex is retained or reflected, keeping its parent port
fixed. Swapping child ports sends their indices to their negatives modulo
three. Consequently the entire cycle-holonomy vector is

\[
\boxed{h(s)=Qs\pmod3.}
\]

Flatness is exactly \(Qs=0\). The vector \(h\) is an obstruction vector
in the chosen cycle basis, not an amplitude or a set of physical charges.
Changing the cycle basis changes its coordinates but not whether it
vanishes. The signs describe raw orientation alternatives, not new
independent spin variables appended to a fixed physical state.

A virtual reflection at \(v\) sends \(s_v\) to \(-s_v\), so
\(h\mapsto h+s_vQ_v\) over \(\mathbb F_3\). Starting with a flat reference
\(s=\mathbf1\), reflecting a subset \(B\) gives simply

\[
h_B=\sum_{v\in B}Q_v\pmod3.
\]

This exposes both pairwise and higher-order cancellations that the
flat/nonflat bit discards. The domain remains the nonzero-coordinate
subset \(\{\pm1\}^{|V|}\), not all of \(\mathbb F_3^{|V|}\); unrestricted
linear algebra alone would admit invalid zero signs.

## 2. Relation to Heawood vectors and proper edge colorings

Every proper three-edge-coloring determines, at each cyclically ordered
vertex, a permutation of its three colors. Every permutation has the
unique form \(c(p)=s_vp-\phi_v\) with \(s_v=\pm1\), \(\phi_v\in\mathbb F_3\).
Matching colors across atom edges is precisely the potential condition
for the signed port connection. For a connected graph, each admissible
sign profile has exactly three global cyclic color shifts. Thus

\[
\#\{\text{proper labeled three-edge-colorings}\}
=3\,\#\{s\in\{\pm1\}^{|V|}:Qs=0\}.
\]

For planar cubic graphs, facial versions of these mod-three sign
constraints are the classical Heawood formulation of Tait colorings.
[Lerner's treatment](https://arxiv.org/abs/2411.15992) reviews that
correspondence and explicitly notes earlier extensions to Riemann
surfaces. We do not claim the coloring correspondence or its higher-genus
extension as new. Working with all graph cycles here avoids silently
discarding handle constraints in a nonplanar ribbon state.

## 3. A reachable six-relationship example

Consider

\[
S=((1,2,0),(3,4,5),(6,7,8),(0,3,6),(1,4,7),(2,5,8)).
\]

Its relationship-incidence graph is \(K_{3,3}\), with bipartition
\(A=\{0,1,2\}\), \(B=\{3,4,5\}\). Its reference ribbon surface has
genus one and three boundaries of length six. The port connection is flat.
The recorded obstruction matrix is

\[
Q=\begin{pmatrix}
1&2&0&2&1&0\\
2&1&0&2&0&1\\
1&0&2&1&2&0\\
2&0&1&1&0&2
\end{pmatrix}\pmod3.
\]

Every single column is nonzero and no pair of columns sums to zero.
The columns of \(A\) sum to zero, as do those of \(B\). Enumerating all
64 sign profiles gives exactly four flat reflection supports:

\[
\varnothing,\quad A,\quad B,\quad A\cup B.
\]

An independent enumeration of all edge-color assignments gives 12
proper labeled three-edge-colorings, agreeing with the factor of three.

This is not merely a constructed seed. An exact path from
\(T=((0,1,2),(1,2,0))\) consists of two allowed growth events followed
by one actual inverse-direction reassociation. The first patch is

\[
((x,u,v),(u,a,w),(v,w,b));
\]

the second, in its recorded boundary coordinates, is

\[
((u,v,a),(u,w,b),(x,w,v)).
\]

The data retains all occurrences, raw targets, and port-preserving
identifications. The first patch is transparent; the second belongs
to the full connected catalogue. The initial fully unrotated parent-port
assignment tried in this search was not reached by the bounded search;
the displayed assignment has the explicit verified history. No cyclic
rotation of a raw tuple is being treated as a free dynamical event.

## 4. Realize the cancellation with actual growth

Use the reflecting-sector patch derived in the growth classification,

\[
P:(x,a,b)\longmapsto((x,b,u),(u,v,w),(v,w,a)).
\]

Apply \(P\) once at each original relationship of \(A\). Each untouched
original row remains available for the next event. The exact progression
has relationship counts \(6,8,10,12\), with flatness

\[
\text{flat}\ \longrightarrow\ \text{nonflat}\
\longrightarrow\ \text{nonflat}\ \longrightarrow\ \text{flat}.
\]

All 64 subsets of the six original vertices were also realized using
actual growth, not just virtual sign flips. Their flat outcomes are
exactly the same four subsets above. Every patch has zero internal
holonomy, so the intermediate obstruction concerns how its boundary
transport connects to the outside graph. The three events commute;
this is collective algebraic cancellation without a demonstrated
interaction between their causal updates.

## 5. Facial constraints alone give false flatness on the torus

Evaluate signed port connections on the **reference** facial cycles.
In this example their constraint matrix is

\[
Q_{\partial}=\begin{pmatrix}
2&2&2&2&2&2\\2&2&2&2&2&2\\2&2&2&2&2&2
\end{pmatrix}\pmod3.
\]

It accepts 22 of the 64 profiles, but only four satisfy all cycle
constraints. For example, reflecting \(\{2,4,5\}\) leaves every reference
facial circulation zero while the full cycle vector is \((1,1,1,0)\).
Those 18 extra profiles retain nontrivial global holonomy. This is why
planar face-only equations cannot be imported unchanged into the torus.

The reference qualification matters: virtual reflections change the
raw cyclic orders and hence can change the current ribbon faces. We
are comparing connections on the fixed reference graph cycles here,
not claiming those 22 profiles have flatness on their newly recomputed
face sets. Nor does any vanishing-circulation statement establish
physical spacetime or quantum topological order.

## 6. Research consequence

The sparse endpoint constraints provide an exact alternative to a
binary defect label, while complete cycle constraints retain global
information. We now have a reachable higher-order cancellation and its
actual growth realization, with its relation to known coloring theory
identified. The outstanding physical question is not whether a triple
sum vanishes, but whether overlapping raw rewrites produce reproducible
causal interactions and collective dynamics beyond this coloring
constraint. No field energy or interaction law has been derived yet.

See [exact matrices, subsets, and raw histories](../data/rewrite-port-collective.json).
Regenerate with `uv run --offline --with sympy --with numpy --with networkx python tools/rewrite_port_collective.py`.

# The parent section controls actual rewrite activity

The intrinsic cyclic-port connection is not a complete dynamical state.
Keeping that connection fixed while changing which port is designated
parent can change the number of allowed reassociations from positive to
zero. This missing information is already in the raw ordered triples;
it is not an added matter field.

The parent assignments have an exact matching description. They also
give a local activity identity, an irreversible activation property, and
closed first-moment growth equations. These concern actual event
availability, unlike flatness of an observer alone. They do not yet
constitute a physical matter field, energy, force, or physical phase transition.

Throughout, **inactive means no reassociation is available**. Growth
remains available, so this is not inactivity of the full rewrite system.

## 1. The same connection can have different futures

The two states

\[
S=((0,1,2),(1,2,0)),\qquad
S'=((0,1,2),(0,1,2))
\]

have the same cyclic ribbon incidence structure and flat port connections.
They differ in the parent-port designation at the second relationship.
The first has two eligible reassociations; the second has none.

Cyclically choosing a different parent in each row preserves the cyclic
order of the actual darts. In numerical port coordinates this changes
the connection by a vertex coboundary, so every loop holonomy is unchanged.
But the parent mark moves relative to those darts. A coordinate change
that also transforms the mark is redundant; physically changing the
mark while retaining the cyclic incidence structure is a different raw
state and need not have the same successors.

Thus connection data without its distinguished parent section cannot
predict this rule's evolution, even in the smallest toroidal example.

## 2. Count eligible events directly from parent incidence

Each vertex designates one of its three darts as parent. Write:

- \(R\): number of relationship vertices;
- \(D\): edges designated parent at both endpoints, hence mutual parent pairs;
- \(L\): self-loops joining a parent port to a child port;
- \(A\): nonloop edges designated parent at exactly one endpoint.

Each edge counted by \(A\) supplies exactly one actual reassociation:
the parent endpoint is the inner row, and the other endpoint's child
port specifies the direction. Distinct-row matching excludes the loops
counted by \(L\). Counting all parent darts yields

\[
\boxed{A=R-2D-L.}
\]

For a loopless graph, \(A=0\) precisely when the selected parent edges
form a perfect matching. More generally, an inactive configuration
partitions vertices into mutual nonloop pairs and vertices choosing
one of the two darts of a self-loop as parent. These loop-covered
vertices each have two parent choices. They must not be omitted when
counting inactive states on graphs with loops.

## 3. The parent-choice fiber and its matching polynomial

Fix a loopless cubic graph with its cyclic port orders and distinguish
the relationship occurrences and atom edges. There are \(3^R\) choices
of parent darts, all over the same intrinsic connection. These are
counts before quotienting graph automorphisms, not counts of distinct
physical gauge orbits.

Let \(m_k\) count its size-\(k\) matchings. Then

\[
\boxed{\sum_{\text{parent assignments}}t^D
=\sum_{k\ge0}m_k\,3^{R-2k}(t-1)^k.}
\]

To prove it, expand \(t^D=\prod_e[1+(t-1)I_e]\), where \(I_e\) indicates
a mutual parent choice. Several such choices can coexist exactly when
the corresponding edges form a matching. A fixed size-\(k\) matching
fixes the parents of \(2k\) vertices and leaves \(3^{R-2k}\) choices.
This is an application of ordinary matching enumeration, not a new
physical dimer Hamiltonian or an assumed thermal ensemble.

For the two-vertex triple-edge graph, six parent assignments have
\(A=2\) and three have \(A=0\). For the reachable cyclic \(K_{3,3}\)
example, \((m_0,m_1,m_2,m_3)=(1,9,18,6)\), giving

\[
\sum t^D=156+423t+144t^2+6t^3.
\]

Thus its 729 parent assignments have activity counts
\(A=6,4,2,0\) with multiplicities \(156,423,144,6\), respectively.
All have the same flat port connection. This does not claim that all
assignments are reachable from our original seed.

For the two-vertex graph with one self-loop at each vertex and a joining
edge, five of nine assignments are inactive: one mutual pair and four
choices covering both vertices by parent–child loops. The other four
assignments have one eligible reassociation. The self-loop qualification
therefore changes the count materially.

## 4. Positive reassociation activity is forward invariant

Every growth rule retains each old nonloop parent–child edge as a nonloop
parent–child edge. Fresh edges can add eligible moves, and splitting an
old parent–child self-loop can release another one. Therefore growth
never decreases \(A\).

Reassociation need not preserve \(A\): it can change \(L\), while \(R\)
and \(D\) stay fixed. But its fresh internal edge is always a nonloop
parent–child edge, providing the inverse reassociation. Every target of
a reassociation consequently has \(A\ge1\). Together,

\[
\boxed{A>0\text{ can never return to }A=0
\text{ under these growth and reassociation rules}.}
\]

In particular, our original seed \(S\) is already active and cannot
reach the inactive comparison state \(S'\). This is a restriction on
reachability, not evidence for a transition into an inactive physical phase.

## 5. Exact growth drifts

Use the explicit classical convention of rate-one growth per relationship
and uniform patch selection. From any state in which every vertex belongs
to a mutual parent pair, the 152 patches add \(A=0,1,2\) eligible events
with counts \(36,40,76\). The transparent subset has counts \(10,20,19\).
These are the fresh internal contributions for any source. If a parent–child
self-loop is present at the replaced vertex, it additionally splits into
a nonloop edge for 104 of 152 patches, or 31 of 49 transparent patches.
The count is the same for either child port of that loop.

Hence the full-catalogue growth generator obeys

\[
\boxed{\mathcal L_g A=\frac{24R+13L}{19},\qquad
\mathcal L_g D=\frac9{38}R,\qquad
\mathcal L_g L=\frac{5R-13L}{19}.}
\]

For transparent growth,

\[
\boxed{\mathcal L_{\rm tr} A=\frac{58R+31L}{49},\qquad
\mathcal L_{\rm tr} D=\frac{10}{49}R,\qquad
\mathcal L_{\rm tr} L=\frac{20R-31L}{49}.}
\]

These are exact local counting laws, not a pair-independence approximation.
Together with \(\mathcal L_gR=2R\), they close the first moments for pure
growth. At fixed growth count, \(R_n=R_0+2n\), they imply

\[
\lim\frac{\mathbb E(A_n)}{R_n}=\frac{1289}{1938}
\quad\text{(full catalogue)},\qquad
\lim\frac{\mathbb E(A_n)}{R_n}=\frac{4051}{6321}
\quad\text{(transparent)}.
\]

The corresponding \((D,L)\) ratios are \((9/76,5/51)\) and
\((5/49,20/129)\). These are expected-ratio limits for the stated pure
growth process, not claims about all schedulers or almost-sure limits.
Reassociation contributes additional local loop-creation and loop-release
terms; the pure-growth limits cannot be imported into a coupled run.

## 6. Activation from an inactive matching control

An inactive state covered entirely by mutual parent pairs remains in
that same subclass when growth adds no eligible move. The safe patch
fractions are \(36/152=9/38\) and \(10/49\). Growth that leaves the class
activates reassociation irreversibly. Before activation no reassociation
can occur, so its specified rate does not affect the first activation time.

Starting with \(R_0\) relationships in this subclass, the survival laws are

\[
\Pr(\tau>t)=\left[\frac{38}{9+29e^{2t}}\right]^{R_0/2},\qquad
\Pr_{\rm tr}(\tau>t)=\left[\frac{49}{10+39e^{2t}}\right]^{R_0/2}.
\]

They follow from the branching survival equation \(u'=-u+pu^3\), with
\(p\) the appropriate safe fraction. The clock is mathematical, not
physical time. These controls have different initial parent marks from
the original active seed; this is not a newly observed activation
transition along that seed's trajectory. Inactive states with selected
parent–child self-loops require separate initial-type accounting.

The calculation checks all 326 reassociations in the previous 106-state
closure and 64,448 outgoing full-catalogue growth events. Reassociation
changes \(A\) by \(-1,0,+1\) in 16, 296, and 14 cases; growth changes
it by \(0,1,2,3\) in 14,544, 16,960, 31,264, and 1,680 cases. The drift
identities agree with the raw event sums at every source.

This identifies a real missing dynamical section and quantitative event
kinetics. A physical interpretation still requires deriving interactions,
geometry, and a suitable large-scale regime, not renaming parent choices
as matter or matching counts as energy.

See [exact calculations](../data/rewrite-parent-section.json).
Regenerate with `uv run --offline --with sympy --with numpy --with networkx python tools/rewrite_parent_section.py`.

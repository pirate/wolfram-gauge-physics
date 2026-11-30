# Neutral-component autonomy and the minimal missing local coupling

There is an all-size obstruction in the current growth-plus-reassociation
model: distinct neutral components cannot recombine or influence each
other's local transition law. Growth can split a component but never
join two. The obstruction is structural, so increasing the reassociation
rate or simulation size cannot remove it.

A complete two-vertex patch classification identifies a small extension
that removes this particular obstruction without adding a gauge group,
amplitude, energy, spatial embedding, or force law. It completes the
allowed ribbon-preserving flips across some of the edges previously
treated as protected. One such flip merges two neutral annuli and changes
the intrinsic port connection from nonflat to flat in an explicit
four-relationship example.

The extension is a candidate rule class, not a derivation of nature. It
has not been added to the existing simulation bank. The purpose of this
calculation is to identify which missing primitive actually prevents the
proposed interaction, rather than impose the interaction as an effective
force on top of an autonomous model.

## 1. A lineage proof of no recombination

Work in the paired-incidence regime. An atom has two occurrences. A
neutral edge has one parent and one child occurrence; a protected edge
has either two parents or two children. The present moves preserve the
parent-versus-child type of every surviving boundary occurrence.

At any chosen time, color every relationship by its neutral component.
Give all outputs of a subsequent event the color of its input component.

- A reassociation consumes a neutral nonloop edge, hence two relationships
  of the same color. Its new internal edge is neutral. Its boundary
  occurrence types remain unchanged.
- Growth consumes one relationship. Its three outputs all inherit that
  relationship's color. Every fresh edge is internal to those outputs.
- Any old edge joining different colors was protected. Its occurrence
  types remain protected, so it never becomes an eligible reassociation
  channel between colors.

By induction, every future neutral component has exactly one ancestral
color. No event of the existing bank can mix the two colored lineages.
Reassociation preserves the component and its attachments; growth may
replace it with several descendants. Repeating this argument after any
split proves that separated descendants never recombine.

This proof allows repeated boundary atoms and neutral self-loops. It
does not rely on small graph size, planarity, an equilibrium assumption,
or the numerical growth/reassociation rate ratio.

## 2. Protected incidence is not a dynamical coupling channel

For rate-one growth per relationship, uniformly chosen patches, and
rate-\(\gamma\) reassociation per eligible match, the lineage statement
has a stronger stochastic consequence. Retain the initial protected
attachment names and regard each initial neutral component and all its
descendants as one open subsystem \(X_i\). The inter-subsystem protected
edge pairing is fixed. Transition choices and rates in \(X_i\) do not
depend on the changing internal shape of \(X_j\), for \(i\ne j\).

The conditional generator therefore separates:

\[
\mathcal L=\sum_i\mathcal L_i,\qquad
P_t=\bigotimes_i P_t^{(i)}.
\]

The product statement is conditional on a specified initial state and
fixed interface pairing, at a specified continuous time. Independent
local clocks construct it directly. Fresh names can be chosen separately
in each lineage: their numeric values are not observable state content.

An intervention that changes one subsystem's internal state while
retaining its boundary occurrence types and pairing leaves every other
subsystem's marginal transition law unchanged. An event at one endpoint
of a protected edge does not transmit a state update to the other end.

This does **not** mean all measured quantities are independent. Initial
correlations remain possible, global ribbon faces depend on how subsystems
are sewn together, and conditioning on a fixed total number of growth
events can correlate their sampled sizes. Nor does the statement survive
an imposed globally shape-dependent scheduler. Such dependencies must not
be mistaken for the local dynamical interaction absent from these rules.

The physical restriction is correspondingly narrow: distinct neutral
components cannot serve as mutually interacting particle candidates under
this update law. This does not exclude structures interacting inside one
component, or make a no-go claim about other Wolfram-model rules.

## 3. Exact fragmentation accounting, including growth

Let \(R\) be the number of relationship vertices, \(D\) the number of
parent–parent edges, \(T\) the number of neutral tree components, \(K\)
the number of neutral annuli, and \(C=T+K\) the total neutral-component
count. Each vertex has one parent port. Therefore the neutral-edge count
is \(E_N=R-2D\). Every neutral component has cycle rank zero or one, so

\[
C=R-E_N+K=2D+K,\qquad \boxed{T=2D.}
\]

Equivalently, each neutral tree has one root whose parent port ends on
a parent–parent edge, and each such edge pairs two roots. A parent–parent
edge cannot pair roots within a single neutral tree, which has only one.

Reassociation preserves \(D\). A growth patch introduces either zero
or one fresh parent–parent edge and cannot remove an old one. Under
independent uniform patch choice, after \(n\) growths,

\[
\boxed{D_n=D_0+\operatorname{Binomial}(n,p)},\qquad
p=\begin{cases}9/38&\text{full catalogue},\\10/49&\text{transparent bank}.
\end{cases}
\]

This exact marginal law holds with reassociation present at any fixed
rate: the fresh-dimer indicator is determined by the independently
selected growth patch, not the source state. It is stronger than the
previous growth-only first-moment statement for \(D\).

Since \(R_n=R_0+2n\), the strong law gives \(2D_n/R_n\to p\) almost
surely along an indefinitely continued growth sequence. Thus

\[
\boxed{\limsup_{n\to\infty}\frac{R_n}{C_n}\le\frac1p
=\begin{cases}38/9&\text{full},\\49/10&\text{transparent}.
\end{cases}}
\]

This bounds the **component-count-weighted mean size**, not the largest
component or the size seen from a uniformly chosen vertex. A macroscopic
component can coexist with linearly many tiny components; the bound does
not rule it out.

The finite certificate tracks ancestral colors through all 326
reassociations and 64,448 growths of the existing 106-state four-vertex
collection. None mixes colors. The observed triples
\((\Delta C,\Delta D,\Delta K)\) are
\((0,0,0),(1,0,1),(1,1,-1),(2,1,0)\), with counts
28,704, 20,480, 4,896, and 10,368. These finite counts accompany the
all-size lineage proof; they are not its substitute.

## 4. Complete the two-vertex disk patches, not an imposed force

Contract an edge between two distinct trivalent relationship vertices.
The two-vertex neighborhood is a disk with four marked boundary darts
in cyclic order. Enumerate every expansion into two ordered triples,
retaining each boundary dart's parent/child type, the cyclic boundary
order, and one fresh internal atom used twice. Quotient relationship
order, but do not identify different boundary attachments.

There are two cyclic noncrossing ways to partition four boundary darts
into adjacent pairs. An expansion is admissible only when each resulting
triple has exactly one parent port. This produces the following complete
classification for a fixed labeled cyclic boundary:

| Parent boundary darts | Number of placements | Expansions per placement | Internal edge |
|---|---:|---:|---|
| None | 1 | 2 | Parent–parent |
| One | 4 | 2 | Neutral |
| Two, opposite | 2 | 2 | Child–child, same child slot at both ends |
| Two, adjacent | 4 | 1 | Child–child, different child slots |

There are 18 admissible patches across 11 boundary-type sectors, with
seven pairs of distinct expansions and four sectors having no alternative.
The calculation independently enumerates the placements of the four
boundary atoms and the twice-used internal atom and traces their actual
ribbon boundary permutation.

The neutral pairs are the existing reassociation rule. The two missing
move types can be written with fresh \(w\) as

\[
\begin{aligned}
\{(z,a,b),(z,c,d)\}
&\longleftrightarrow\{(w,b,c),(w,d,a)\},\\
\{(x,a,z),(y,b,z)\}
&\longleftrightarrow\{(x,w,b),(y,w,a)\}.
\end{aligned}
\]

The first crosses a parent–parent edge; the second crosses a child–child
edge in matching child slots, with its reverse using the other child
slot. A mixed-child-slot edge has no second expansion under these
constraints. Adding an arbitrary flip there would require relaxing a
stated constraint, not completing this same class.

These are restricted ribbon-graph Whitehead moves, not a new invention
of edge flips; see [Bene's primary treatment of marked fatgraph moves](https://arxiv.org/abs/0904.4067).
The new calculation here is their port-type-resolved classification and
the consequence for this particular dynamics. Completing the local class
is a declared model extension, not evidence that physical evolution
selects all its moves or any particular relative rates.

## 5. An explicit merger changes the accessible connection sector

Start with two two-vertex neutral annuli:

\[
S=((2,3,0),(3,2,1),(4,5,0),(5,4,1)).
\]

Apply the candidate child–child flip to the first and third relationships,
consuming atom 0 and introducing atom 6:

\[
S'=((2,6,5),(3,2,1),(4,6,3),(5,4,1)).
\]

The neutral component sizes change from \((2,2)\) to \((4)\). The
resulting directed core visits all four vertices. Both graphs have ribbon
genus zero and four boundary cycles: the effect is not achieved by changing
the surrounding surface or adding vertices.

The two source annuli each have constant turn word \(11\), hence nonzero
intrinsic port holonomy \(2\pmod3\). Under the old fixed-size rule each
annulus can only have core length one or two, so its holonomy cannot
vanish. None of its three shapes is flat, and none of the nine product
states is globally flat.

The merged core has cyclic turn word \(1212\), whose port holonomy is
zero. Here the **whole target connection** is flat, not merely that core:
vertex potentials

\[
(\phi_0,\phi_1,\phi_2,\phi_3)=(0,1,0,1)\pmod3
\]

satisfy \(q-p=\phi_w-\phi_v\) for every atom edge joining port \(p\)
at vertex \(v\) to port \(q\) at vertex \(w\). Thus one actual local
candidate move reaches a connection sector inaccessible at this size
under the original reassociation bank.

This is not charge annihilation: no conserved physical charge or additive
charge law has been derived, and the move changes the port connection
itself. It is, however, a concrete update involving two previously
autonomous components, with a demonstrable change in their joint
connection constraints.

## Research consequence

The previous annular equilibration calculations remain valid for their
restricted rule bank. They cannot establish interactions across protected
edges that that bank forbids. Before a further large equilibrium sweep,
the useful next question is how the completed local move class changes
reachable transport, conserved quantities, and component merger/splitting
kinetics. A nontrivial coupling channel is necessary for the proposed
cross-component mechanism; it is not sufficient for binding, persistent
particles, quantum mechanics, or an emergent physical geometry.

[Exact certificate](../data/rewrite-component-coupling.json) ·
[Calculation](../tools/rewrite_component_coupling.py).

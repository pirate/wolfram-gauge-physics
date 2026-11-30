# An intrinsic cyclic-port connection with local rewrite dynamics

The ordered ports already present in our resolved rewrite model determine
a finite connection. It has nonzero holonomy on the fresh internal cycle
of 114 of the 152 connected growth patches, including 45 of the 49
boundary-transparent patches. Its reassociation update is local and exact.
A flat seed grows a nonflat connection and can return to flatness through
four actual reassociations.

This is a structural turning observable, not an independently supplied
field. Its three-valued arithmetic follows from cyclic three-port fibers;
it is not a selected continuum gauge group, quantum amplitude, or force
law. The raw rule distinguishes the parent port, so coordinate-frame
redundancy must not be confused with a symmetry of raw rewrite choices.

## 1. Fibers and transport from the existing incidence structure

At a relationship \(v=(x,a,b)\), take its three occurrence ports as a
fiber, with the directed cyclic successor inherited from the ordered
triple. This uses the same cyclic structure as the existing ribbon
observer. The automorphisms of this directed three-cycle are precisely
its three rotations. An undirected triangle would instead have six
automorphisms; that is not the structure being used here.

Suppose atom edge \(e\) joins port \(p\) of \(v\) to port \(q\) of \(w\).
There is exactly one cyclic-order-preserving bijection between the fibers
that sends the attached port to the attached port. In cyclic coordinates,

\[
U_e(r)=r+q-p\pmod3.
\]

This determines the entire horizontal lift from the attached pair; no
edge permutation is fitted or independently assigned. Reversing the edge
inverts the map. With these horizontal lifts and the cyclic fiber edges,
we obtain a finite fibered-graph connection of the kind studied by
[InfraGaugeTheory](https://github.com/WolframInstitute/InfraGaugeTheory).
The construction here supplies the fibers and lifts from the raw ports,
rather than passing them in as separate simulation inputs.

The observer choice is explicit: retain the cyclic port fiber and record
the distinguished parent port as a marked section. The fully ordered,
parent-marked port structure has only the identity automorphism. Changing
cyclic coordinates must transform that mark too; cyclically rotating a
raw tuple is **not** generally a symmetry of the raw rule.

## 2. Holonomy, frame covariance, and what flatness means

For a chosen orientation of each atom edge, write

\[
A_e=q_e-p_e\pmod3.
\]

Here \(p_e,q_e\) are endpoint port indices, not the previously used port
imbalance. For an oriented integral graph cycle \(z\), compose the actual
three-point fiber maps:

\[
\chi_S(z)=\sum_e A_e z_e\pmod3.
\]

A local cyclic coordinate change \(r_v\mapsto r_v+g_v\) gives
\(A_e\mapsto A_e+g_w-g_v\); cycle holonomy is unchanged. This is
coordinate covariance of the derived connection, not new dynamical
branches or proof that physically distinct raw states are gauge copies.
Reversing an oriented loop changes \(\chi\) to \(-\chi\). Thus for an
unoriented loop, the invariant distinction is zero versus nonzero.

On a connected graph, flatness on every cycle is equivalent to the
existence of potentials \(\phi_v\) with \(A_e=\phi_w-\phi_v\). Equivalently,
the port colors \(p-\phi_v\) agree across each attached atom edge. This is
a cyclic-order-compatible three-edge-coloring: each vertex has three
different colors in its specified cyclic order. There are exactly three
parallel color sections if the connection is flat and none otherwise.
This combinatorial coloring is not a claim about physical color charge.

The observable can also be viewed as net port turning around a loop.
For a ribbon boundary of dart length \(L_f\), the face walk crosses an
edge and advances one cyclic port. Telescoping the port indices gives

\[
\boxed{\chi_S(\partial f)=-L_f\pmod3.}
\]

Thus its boundary values contain a simple length residue, not independent
field data. A long boundary remains a nonlocal loop observable. The
bounded internal growth cycles below do not require tracing such a face.

## 3. Intrinsic holonomy is created on fresh local cycles

The unique internal graph cycle of a minimal connected growth patch has
length one, two, or three. Enumerating all 152 patches gives:

| Patch sector | Internal cycle length | Zero holonomy | Nonzero holonomy |
| --- | ---: | ---: | ---: |
| Transparent | 1 | 0 | 30 |
| Transparent | 2 | 0 | 15 |
| Transparent | 3 | 4 | 0 |
| Other connected | 1 | 0 | 30 |
| Other connected | 2 | 30 | 15 |
| Other connected | 3 | 4 | 24 |

These are exact catalogue counts, not probabilities without an explicit
rule-selection convention. Reversing the chosen cycle orientation can
exchange residues one and two but cannot change either count column.

This differs from the [inherited-probe calculation](rewrite-boundary-nonlocality.md).
Pullback of an old graph-cohomology probe always vanishes on the new
internal cycle. The intrinsic port connection is recomputed from the
actual new incidence structure and need not equal that pullback. Its
new value is determined by the patch, not supplied as an amplitude.
This gives a concrete example of a raw-state observable carrying
information in the new cohomology direction.

## 4. Exact local reassociation law

For the existing forward move,

\[
((x,y,c),(y,a,b))\longmapsto((x,a,w),(w,b,c)),
\]

let \(j_x,j_a,j_b,j_c\) be the outward coefficients of a graph cycle
at the four boundary darts. They sum to zero. These are coefficients
of a mathematical cycle, not physical particle currents. Let \(Tz\)
be its previously derived surviving-dart cycle transport. Then

\[
\boxed{\chi_{S'}(Tz)-\chi_S(z)=j_a+j_c\pmod3.}
\]

To derive it, orient the old internal edge from outer port 1 to inner
port 0. Its coefficient is \(j_y=j_a+j_b\), and its integer port
offset is \(-1\). The new internal edge runs from outer port 2 to
inner port 0, with coefficient \(j_w=j_b+j_c\) and offset \(-2\).
Including the changed external port contributions, the difference is
\(j_b+j_y-2j_w=j_a-2j_c\equiv j_a+j_c\pmod3\).

The inverse-direction rule gives the negative of this formula, using
the corresponding \((x,a,b,c)\) boundary order. Dart-wise counting
also handles coincident boundary atoms correctly. A cycle disjoint
from the changed patch has zero response. No face identity, global
layout, field coefficient, or effective coupling enters the law.

All 326 raw reassociations in the previous 106-state four-relationship
closure satisfy it. Of these events, 220 change the connection's
cohomology measurement on transported graph cycles and 106 leave it
unchanged. Changes of cycle basis are not counted as physical changes:
the comparison explicitly transports the old cycles.

## 5. An actual creation and flat-return history

The toroidal seed \(T=((0,1,2),(1,2,0))\) is flat for this connection.
Grow occurrence zero with

\[
(x,a,b)\longmapsto((x,a,u),(u,b,v),(v,w,w)).
\]

The raw result is

\[
((1,2,0),(0,1,3),(3,2,4),(4,5,5)).
\]

The new self-loop has holonomy one in its recorded orientation. The
full cycle-basis holonomies are \((0,2,1)\); the boundary lengths
are 11 and 1, with residues \((1,2)\).

Starting from its canonical representative
\(((0,1,1),(2,3,0),(4,3,5),(5,4,2))\), the shortest reassociation
path to a flat state has four events. Its canonical states are

```
((0,1,2),(1,3,0),(2,4,5),(4,3,5))
((0,1,2),(1,3,4),(2,3,5),(4,0,5))
((0,1,2),(1,3,4),(2,5,4),(3,5,0))
((0,1,2),(1,3,0),(2,4,5),(5,3,4))
```

The event choices (outer occurrence, inner occurrence, direction) are
\((1,0,2),(0,2,2),(0,1,1),(0,1,1)\), with zero-based occurrences,
direction 1 forward and direction 2 inverse. Exact raw targets and
canonical identifications are retained in the data. The endpoint has
cycle holonomies \((0,0,0)\) and two boundaries of length six.
Genus remains one. This is disappearance of a combinatorial turning
obstruction, not particle annihilation or energy dissipation.

## 6. What is established and what is still missing

We have a connection determined by raw ports, nonzero fresh-cycle
holonomy, and its exact local rewrite law. Unlike an inherited probe,
it can acquire a nonzero value on a new internal cycle. Unlike the
remote face-flatness indicator, its short-loop measurements can be
computed entirely inside a bounded raw neighborhood.

The connection has no independent field degrees of freedom at fixed
raw state: it is a deterministic observable of that state. No action,
energy, amplitudes, continuum gauge group, spatial dimension, or
physical time law has been derived. The next substantive question is
whether these local turning obstructions have nontrivial collective
dynamics under the raw rules beyond their short-loop combinatorial
description, with any stochastic scheduler identified as an assumption.

See [exact calculations and histories](../data/rewrite-port-connection.json).
Regenerate with `uv run --offline --with sympy --with numpy --with networkx python tools/rewrite_port_connection.py`.

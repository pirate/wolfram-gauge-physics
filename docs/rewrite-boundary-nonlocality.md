# Boundary circulation is not automatically a local field

The full growth catalogue produces nonzero boundary circulation, but that
alone is not evidence of a propagating gauge field. An explicit reachable
family shows a protected probe's circulation switching from zero to a
unit dipole after a rewrite arbitrarily far from the probe in graph distance.
Its bounded neighborhood is unchanged. The effect is global face surgery,
not propagation through the intervening relationships.

Separately, canonical graph-cohomology pullback evaluates to zero on every
fresh internal growth cycle. Growth creates an additional possible probe
degree of freedom; transporting an old probe does not excite it.

These are statements about the observer we constructed. They neither rule
out physical gauge fields in other observables nor establish a physical
violation of locality. No graph-distance-to-physical-distance identification
has been derived.

## 1. Exact boundary response of a persistent edge

Choose an orientation for a protected atom edge \(e\). Its graph-cohomology
class is represented by the single-edge cochain \(\delta_e\). It need not
be flat on the current capped surface. Because full-catalogue growth retains
every old edge, collapse pullback retains this representative up to the
tracked orientation. Reassociation also retains a protected edge and its
coefficient measurement under the derived cycle map.

Let \(f_+(e),f_-(e)\) be the ribbon faces containing its positive and negative
darts. Evaluating on the current oriented boundary chains gives exactly

\[
\kappa_e(f)=\mathbf1_{f=f_+(e)}-\mathbf1_{f=f_-(e)}.
\]

It is zero when both darts lie in one face. Otherwise it is a \(+1,-1\)
pair. In either case \(\sum_f\kappa_e(f)=0\). This is the column of a
dual incidence matrix, not a field equation or derived charge-creation law.

For an inherited combination of \(k\) protected-edge probes with fixed
coefficients \(a_e\),

\[
\kappa=\sum_e a_e\kappa_e,\qquad
|\operatorname{supp}\kappa|\le2k,\qquad
\|\kappa\|_1\le2\sum_e|a_e|.
\]

Changes in this readout can result from changes to face connectivity while
all the cochain coefficients and their supporting edges remain unchanged.
The same argument is not a support bound for arbitrary transported neutral
edge probes, since reassociation can remove those edges.

## 2. A remote rewrite changes the response

Begin at the reachable one-growth state

\[
S_0=((0,1,1),(2,3,0),(4,3,5),(5,4,2)),
\]

with protected probe atom 3. Its two incident relationship rows are
\((2,3,0)\) and \((4,3,5)\). Both darts lie on one face, so its boundary
circulation is zero. The exact preceding growth from the toroidal seed
and its endpoint identification are recorded in the data.

Apply the existing connected patch

\[
\mathcal S:(x,a,b)\longmapsto((x,b,u),(u,a,v),(v,w,w))
\]

to the different row \((5,4,2)\). The target is

\[
S'_0=((0,1,1),(2,3,0),(4,3,5),(5,2,6),(6,4,7),(7,8,8)).
\]

Neither probe endpoint row changes. Nevertheless the probe's two darts now
lie in different faces and its response is \((-1,+1)\), with zero entries
on the other faces. The rewrite increases the face count from 2 to 5 and
changes the capped genus from 1 to 0.

This first example is adjacent to the probe. To separate it arbitrarily,
use another existing patch,

\[
\mathcal E:(x,a,b)\longmapsto((x,u,b),(u,a,v),(v,w,w)).
\]

Unlike \(\mathcal S\), \(\mathcal E\) is boundary-transparent. Apply it
once to each of the two current rows containing probe atom 3 at child
port \(a\). One round adds four relationships and moves both probe
endpoints one graph edge farther from the untouched row \((5,4,2)\).
Repeat \(n\) rounds, then perform \(\mathcal S\) at that same untouched row.

The exact family has

\[
R_n=4+4n,\quad d_n=n+1,\quad
F_n=2+2n,\quad F'_n=5+2n,\quad(g_n,g'_n)=(1,0).
\]

Before the remote event, \(\kappa_3=0\); afterward it has precisely a
unit dipole. Each extension separates the probe from the old external
connections by one neutral edge, with an attached loop on a dead-end
branch, so no shortcut is introduced. Its transparent boundary return
preserves the face incidence of every old dart. The extensions and the
remote surgery consume distinct relationship rows and retain their
boundary atoms; doing the surgery first yields the same family up to
fresh names. These facts prove the formulas for every \(n\), not just
the enumerated sizes.

For any fixed radius, choosing sufficiently large \(n\) leaves the entire
ordered-triple neighborhood of the probe unchanged by the remote event.
The boundary-flatness indicator therefore cannot be a function of any
uniformly bounded-radius neighborhood in this incidence metric.

The largest explicit calculation uses \(n=1024\): 4,100 relationships,
event distance 1,025, and identical radius-1,023 ordered-triple balls
before and after. Twelve sizes were evaluated. This is an observer
locality counterexample, not a simulation of a signal traveling 1,025 steps.
Global loop observables can be useful; treating this one as local field
strength at the protected edge would be the unjustified step.

## 3. The fresh local cycle is unexcited by pullback

Every connected growth patch adds exactly one internal graph cycle. For
its collapse \(p_*:H_1(G')\to H_1(G)\),

\[
0\longrightarrow\mathbb Z\longrightarrow H_1(G')
\overset{p_*}{\longrightarrow}H_1(G)\longrightarrow0.
\]

For any old probe \(\alpha\), its canonical inherited value is
\(p^*\alpha=\alpha\circ p_*\). Hence

\[
\boxed{(p^*\alpha)(z_{\rm fresh})=0\quad
\text{for every }z_{\rm fresh}\in\ker p_*.}
\]

This applies to all 152 connected patches and all old probes, not merely
protected single-edge ones. In the explicit remote patch, the internal
cycle is the new self-loop; the inherited probe is zero there. Nonzero
circulations on new face boundaries instead come from their nontrivial
images in the old graph-cycle space.

Dualizing gives a rank-one quotient of the new graph-cohomology space by
the inherited subspace. That is an available new measurement direction,
not a nonzero field value supplied by the rewrite. Restricting attention
to inherited probes necessarily leaves it unexcited. Declaring those
probes to be a complete physical field would be an additional modeling
assumption, not a conclusion of the combinatorics.

An independent cycle-coordinate calculation covers all 304 first growth
events from the toroidal seed (two occurrences times 152 patches). For
its protected-edge probe, 138 targets remain flat and 166 give a unit
boundary dipole. Every pullback equals the signed original-edge cochain,
and every evaluation on the fresh internal cycle vanishes.

## 4. Consequence for the physics search

The previous boundary-loss-and-restoration examples retain valid
mathematical information. But their nonzero boundary response is not yet
an independent local dynamical field. To make that claim, a candidate
must derive values on local cycles from the raw evolving state and show
how later local rewrites change them. It must distinguish that change
from remote face reconnection and from merely transporting an initial
observer through changing topology.

The next useful search is therefore for intrinsic local state observables
with nontrivial rewrite dynamics, including what the new internal cycles
actually carry in the raw port/attachment structure. No field amplitudes,
action, or gauge group should be inserted to supply the missing behavior.

See [the exact histories and calculations](../data/rewrite-boundary-nonlocality.json).
Regenerate with `uv run --offline --with sympy --with numpy --with networkx python tools/rewrite_boundary_nonlocality.py`.

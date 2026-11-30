# Exact growth sectors and the loss of flat port connections

The [intrinsic port connection](rewrite-port-connection.md) admits an exact
growth classification. Among the 152 connected patches, 19 preserve its
cohomology class under collapse pullback, 19 act like a cyclic-order
reflection at the replaced vertex followed by pullback, and 114 have
nonzero internal holonomy. The reflection is a mathematical classification
device, **not an additional allowed raw event**.

This leads to an exact generator for the flatness indicator, a universal
bound of two repair vertices for a nonflat connected state, and an
asymptotic upper bound on flat-state occupancy under explicitly uniform
pure growth. These are classical combinatorial dynamics, not a physical
vacuum, energy, probability-amplitude law, or thermodynamic phase claim.

## 1. Factor the patch connection through its three boundary ports

For a patch with zero internal holonomy, choose internal vertex potentials
\(\phi_v\) that trivialize its connection. An external atom \(i\in\{0,1,2\}\)
at port \(p_i\) of vertex \(v_i\) has transported boundary color

\[
\beta_i=p_i-\phi_{v_i}\pmod3.
\]

Normalize by subtracting \(\beta_0\). Complete enumeration gives only
\((0,1,2)\), for 19 patches, or \((0,2,1)\), for 19 patches. The former
matches the original vertex. The latter matches that vertex with its
two child ports interchanged. For nonzero internal holonomy, no such
potential exists and the new full graph connection cannot be flat.

Let \(r_vS\) interchange the child ports at vertex \(v\), and let
\(f(S)\in\{0,1\}\) indicate flatness on all graph cycles. Then for every
connected resolved state and occurrence, not just the seed,

\[
f(S\mathbin{\xrightarrow{v,P}}S')=
\begin{cases}
f(S),&P\text{ preserving},\\
f(r_vS),&P\text{ reflecting},\\
0,&P\text{ internally nonflat}.
\end{cases}
\]

Within the 49 boundary-transparent patches there are no preserving
patches: four are reflecting and 45 internally nonflat. The other
103 patches contain 19 preserving, 15 reflecting and 69 internally
nonflat patches. Topological boundary transparency is therefore not
the same condition as preserving this connection.

## 2. A single reflection cannot preserve a flat connected state

A flat port connection supplies a proper three-edge-coloring compatible
with the cyclic order at every trivalent vertex. In particular there
are no self-loops. It also implies that the graph has no bridges: each
color is a perfect matching; a bridge cuts off an odd number of vertices,
so every one of the three matchings would need to use that same bridge.

A connected bridgeless cubic graph remains connected after deleting one
vertex. Otherwise at least one exterior component is attached to that
vertex through just one of its three incident edges, making that edge
a bridge. This argument also covers parallel edges.

Now compare a flat coloring with a hypothetical flat coloring after
reflecting only vertex \(v\). On the connected exterior, unchanged cyclic
orders allow only a common cyclic shift of colors. At \(v\), reflection
reverses their cyclic order. No one shift matches all three distinct
boundary colors. Therefore

\[
f(S)=1\quad\Longrightarrow\quad f(r_vS)=0\quad\text{for every }v.
\]

Consequently **every transparent growth event leaves the flat sector**
when applied to a connected flat state. For the full catalogue, exactly
19 of 152 choices at every occurrence preserve flatness.

## 3. At most two repair vertices

Define

\[
N(S)=\#\{v:f(r_vS)=1\}.
\]

For a nonflat connected state, \(N(S)\le2\). Here is a graph-theoretic
proof rather than an inference from the finite search.

If \(v\) repairs \(S\), put \(F=r_vS\), which is flat. Another repair
vertex \(w\) requires \(r_wr_vF\) to be flat. Compare the two flat
colorings. On each component outside \(\{v,w\}\), their color change
must be one cyclic shift. At \(v\) and \(w\) it is a reflection. Since
the three incident colors at \(v\) differ, no exterior component can
attach to \(v\) twice; the same holds at \(w\). An exterior component
attached only once in total would give a bridge. Therefore every such
component connects once to \(v\) and once to \(w\); direct \(v\)-\(w\)
edges count as additional two-terminal channels.

In \(F-v\), vertex \(w\) thus separates the three terminals left by
the three ports of \(v\), allowing terminals coincident at \(w\) for
direct edges. There cannot be another vertex \(u\ne w\) with this
property: \(u\) lies in one of the exterior channels, while the other
two terminals remain connected through \(w\) after deleting \(u\).
Hence a repair vertex \(v\) has at most one other repair partner.
If no repair vertex exists, the bound is immediate.

This is a bound on repair of **global flatness**, not a count of all
local defects or places where a rewrite can occur.

## 4. Exact generator and a first-exit law

Adopt the explicit classical convention of rate one per relationship,
uniformly choosing a patch from the indicated catalogue. Let \(R\) be
the current relationship count. For the full catalogue,

\[
\boxed{\mathcal L_g f(S)=\frac18 N(S)-\frac78 Rf(S).}
\]

For transparent-only growth,

\[
\boxed{\mathcal L_{\rm tr} f(S)=\frac4{49}N(S)-Rf(S).}
\]

In the full model a flat state leaves at rate \(7R/8\), whereas a
nonflat state returns at rate at most \(1/4\), independently of size.
The corresponding transparent rates are \(R\) and at most \(8/49\).
These statements are growth contributions; adding reassociation adds
another generator and does not preserve the pure-growth formulas below.

Start flat with \(R_0\) relationships and run pure full-catalogue growth.
The probability of remaining flat through \(n\) growth events is
\(8^{-n}\). Before the first exit, a successful event replaces one
relationship by three with probability \(1/8\). The one-root survival
function obeys \(u'=-u+u^3/8\), \(u(0)=1\). Thus

\[
\boxed{\Pr(\tau>t)=\left[\frac8{1+7e^{2t}}\right]^{R_0/2}.}
\]

For the two-relationship toroidal seed,
\(\mathbb E\tau=4\log(8/7)\approx0.53412557\) in this specified clock.
Transparent-only growth gives \(\Pr(\tau>t)=e^{-R_0t}\), since its first
growth event always exits. These are **first-exit** probabilities, not
flatness occupancy probabilities after possible repairs, and the time
unit has not been identified with physical time.

## 5. Flat occupancy vanishes at large pure-growth size

Let \(p_n\) be the probability of a flat state after \(n\) growth events,
with \(R_n=R_0+2n\). From the exact conditional law and \(N\le2\),

\[
p_{n+1}=\frac18p_n+\frac{\mathbb E N(S_n)}{8R_n}
\le\frac18p_n+\frac1{4R_n}.
\]

Multiplying by \(R_{n+1}\) gives an asymptotically contracting recurrence
with coefficient \(1/8\) and additive term \(1/4\). Consequently

\[
\boxed{\limsup_{n\to\infty}R_np_n\le\frac27.}
\]

For transparent-only growth, \(p_{n+1}=4\mathbb E N(S_n)/(49R_n)\),
giving \(\limsup R_np_n\le8/49\). In both cases global flatness becomes
rare. These are upper bounds, not asserted asymptotic equalities or a
claim of a universal defect-density distribution.

## 6. Explicit repair and failure of a binary closure

Two actual uses of the same reflecting growth patch,

\[
(x,a,b)\longmapsto((x,b,u),(u,v,w),(v,w,a)),
\]

at occurrence zero of the toroidal seed and then occurrence zero of
the resulting state give

```
((0,1,2),(1,2,0))
((1,2,0),(0,2,3),(3,4,5),(4,5,1))
((0,2,3),(3,4,5),(4,5,1),(1,0,6),(6,7,8),(7,8,2))
```

Their port connections are respectively flat, nonflat, and flat. No
virtual reflection is executed as an extra rule. The intermediate
obstruction is in the gluing to the exterior; both fresh internal
cycles are flat.

The binary indicator is not an exact closed Markov state. For example,
the genus-one, four-relationship states

```
((0,1,1),(2,3,0),(4,3,5),(5,4,2))
((0,1,2),(1,3,0),(2,4,5),(4,3,5))
```

are both nonflat, but have respectively zero and two repair vertices.
Their full-catalogue growth return rates are zero and \(1/4\).

The factorization was evaluated on 73,264 raw growth events from 114
source states, including higher-genus examples. Larger flat descendants
were constructed using actual preserving patches up to 128 relationships;
every single-vertex reflection and every subsequent candidate repair
were evaluated at sizes 2, 8, 32, and 128. The all-size conclusions rest
on the arguments above, not extrapolation from these samples.

The next collective observable must retain more than the flat/nonflat
bit: local obstruction structure and its interactions matter. Nothing
here yet identifies a physical gauge field or a force law.

See [exact data and raw histories](../data/rewrite-port-growth-sectors.json).
Regenerate with `uv run --offline --with sympy --with numpy --with networkx python tools/rewrite_port_growth_sectors.py`.

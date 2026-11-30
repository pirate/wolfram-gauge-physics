# Boundary metric memory survives microscopic replacement

The earlier [collective-memory result](rewrite-collective-memory.md)
controlled one scalar: the sum of root-to-leaf depths. Here the observable
is the entire matrix of distances between the ordered boundary leaves.
An exact bound shows that its average squared distortion, on the natural
distance scale, vanishes through times when every original non-root
internal node has probably been replaced.

This is a statement about stationary, classical reassociation of rooted
ordered binary trees. It neither derives a three-dimensional geometry nor
identifies a particle. The root and boundary leaves are persistent anchors.
The control is averaged over boundary pairs, not uniform over all pairs.

## The observable and its scale

Keep the actual rule $((A B)C)\leftrightarrow(A(B C))$, at rate one
for every valid match. An $n$-leaf tree has $n-2$ matches. The positive
generator is $L=(n-2)I-A_{\mathrm{rewrite}}$, with uniform stationary
measure $\pi$ on the $C_{n-1}$ ordered shapes.

Let $D_T(i,j)$ be the graph distance between boundary leaves $i,j$ in
the parent-child tree. A ternary relationship contributes its two
parent-child edges, not a clique. Leaf addresses are their invariant
left-to-right order, without a fitted spatial embedding.

Write $b_n=4^{n-1}/C_{n-1}$. Averaging over the stationary tree and a
uniform distinct ordered leaf pair gives the exact identities

$$\boxed{\mathbb E d=\frac{b_n}{n},\qquad
\mathbb E d^2=4n-2-\frac{b_n}{n}.}$$

Consequently $\mathbb E(d/\sqrt n)\to\sqrt\pi$ and
$\mathbb E(d^2/n)\to4$. The normalization $d/\sqrt n$ comes from
the model's distance moments, not a desired physical dimension.

Define the distortion of two particular trees with the same boundary:

$$m(T,T')=\frac{\|D_{T'}-D_T\|_F^2}{n^2(n-1)}.$$

This is the pair average of $(d_{T'}-d_T)^2/n$. The extra factor of
$n$ in the denominator rescales distance by $\sqrt n$; the factor
$n(n-1)$ averages over distinct ordered pairs.

## Local increments give an exact global bound

For a forward event, let $a,b,c$ be the leaf counts of $A,B,C$, and
let $d$ count the leaves outside the rewritten subtree. Put
$f=1_A-1_C$ and $g=1_B-1_{\mathrm{outside}}$. The
[raw distance update](rewrite-geometry-response.md) is

$$\Delta D=fg^\top+gf^\top,\qquad
\|\Delta D\|_F^2=2(a+c)(b+d).$$

Exactly $(a+c)(b+d)$ unordered pairs change, each by one edge.
Although this update has rank two, it can affect order $n^2$ pairs.

Sum the componentwise Dirichlet forms:

$$\mathcal E_D=\frac12\mathbb E_\pi
\sum_{\text{directed events }e}\|\Delta_eD\|_F^2
=\boxed{\frac{(n-1)(b_n-2n)}2}.
$$

This is a quadratic measure of generator increments, not a supplied
physical energy. For a reversible stationary chain, the spectral
inequality $1-e^{-t\lambda}\le t\lambda$ applied to every matrix
entry yields

$$\mathbb E_\pi\|D_t-D_0\|_F^2
=2\sum_{i,j}\langle D_{ij},(I-e^{-tL})D_{ij}\rangle_\pi
\le2t\mathcal E_D.$$

Thus

$$\boxed{\mathbb E_\pi m(T_0,T_t)
\le t\frac{b_n-2n}{n^2}
\sim\sqrt\pi\frac{t}{\sqrt n}.}$$

The asymptotic expression describes the bound, not an asserted
asymptotic equality for the actual distortion. No closed equation for
the metric or continuum evolution is assumed. In particular, the
average squared scaled distortion tends to zero for $t=o(\sqrt n)$.

### Counting derivation

Let $T(z)=(1-s)/2$, $s=\sqrt{1-4z}$, and $\mathscr D=z\,d/dz$.
A tree context with one distinguished insertion slot has generating
function $T'(z)=1/s$; its coefficient for $d$ outside leaves is
$(d+1)C_d$. Both event orientations, with weight $(a+c)(b+d)$,
therefore give the unnormalized matrix Dirichlet series

$$W=4T(\mathscr DT)^2T'
+4T^2(\mathscr DT)\mathscr D T'
=\frac{4Tz^2}{s^4}.$$

Its coefficient divided by $C_{n-1}$ is $\mathcal E_D$ above.
For the pair moments, let $P$ sum leaf depths, $B$ sum squared leaf
depths, and $U,V$ sum distances and squared distances over unordered
leaf pairs, each over all trees. Root decomposition gives

$$P=\frac{z(1-s)}{s^2},\qquad
B=\frac{4TP+\mathscr D(T^2)}s,$$

$$U=\frac{2P\mathscr DT+2(\mathscr DT)^2}s
=\frac{2z^2}{s^4},$$

$$V=\frac{2(\mathscr DT)B+2P^2+8(\mathscr DT)P
+4(\mathscr DT)^2}s.$$

Coefficient extraction gives
$\mathbb E U=(n-1)b_n/2$ and
$\mathbb E V=(n-1)[n(2n-1)-b_n/2]$.
Division by $\binom n2$ gives the stated distance moments. Complete
enumeration for three through seven leaves independently reproduces
both moments and the matrix Dirichlet form as exact rational numbers.

## Joint persistence and complete turnover

As derived in the collective-memory note, the number of surviving
original non-root internal nodes has the exact law

$$N_{\mathrm{old}}(t)\sim\operatorname{Binomial}(n-2,e^{-t}).$$

Markov's inequality for metric distortion and a union bound give,
without assuming independence of turnover and geometry,

$$\boxed{\Pr\left(N_{\mathrm{old}}(t)=0,
\ m(T_0,T_t)\le\delta^2\right)
\ge1-(n-2)e^{-t}
-\frac{t(b_n-2n)}{\delta^2n^2}.}$$

For fixed $\epsilon,\delta>0$ and $t=(1+\epsilon)\log n$, the
right side tends to one. Thus the scaled boundary metric persists in
averaged squared distance while every original proper internal node
has been replaced. Every original ternary relationship has also been
consumed, although the root and leaf vertices persist.

This permits a vanishing fraction of pairs with large distortions.
It does not prove uniform metric convergence, control the worst pair,
or prove that a localized internal structure survives or moves.

## Direct evolution and an independent-tree control

Each size uses 256 independent stationary trajectories at $t=2\log n$,
with 256 uniformly sampled distinct ordered boundary pairs per run.
Trees start from the exact uniform Rémy construction described in the
previous note. Distances are read from the actual parent pointers.
The probes do not change event rates or consume the random stream
driving reassociation.

For comparison, generate a fresh independent stationary tree and read
the same ordered boundary pairs. Matching the leaf order in both cases
controls for static information in the boundary addresses. A raw pair
correlation without this control could mistake shared leaf order for
dynamical memory. No optimized alignment or birth-label matching is used.

| Leaves | Evolved metric distortion | Independent aligned distortion | Evolved / independent |
| ---: | ---: | ---: | ---: |
| 128 | $0.384\pm0.009$ | $0.899\pm0.026$ | $0.427\pm0.014$ |
| 512 | $0.269\pm0.008$ | $1.110\pm0.033$ | $0.243\pm0.008$ |
| 2048 | $0.159\pm0.005$ | $1.160\pm0.033$ | $0.137\pm0.006$ |
| 8192 | $0.102\pm0.004$ | $1.190\pm0.038$ | $0.0854\pm0.0037$ |
| 32768 | $0.0510\pm0.0019$ | $1.208\pm0.032$ | $0.0422\pm0.0019$ |

Errors are one standard error across independent runs, not across
correlated pairs within a run. Ratio errors use the paired delta
method. The ratio compares squared distortion; it is not a retained
correlation percentage or the fraction of unchanged pairs.

At the largest size, the RMS distance change is 11.3% of the exact
stationary RMS distance. All original proper internal nodes were
replaced in all 256 runs. The exact upper bound on mean distortion is
$0.20234$, above the observed $0.05096$. At 128 and 512 leaves the
all-replaced frequencies were respectively 98.83% and 99.61%; all
larger sizes had 100% observed turnover. These are finite-sample
frequencies, not certainty at finite time.

The experiment replays 222,160,570 events from a subset of the previous
collective-memory trajectories. Every raw endpoint matches its earlier
record. These are additional observables and fresh controls, not an
independent replication of those trajectories. Saved data contain
per-run probe sums, seeds, and endpoint records, not full histories.

## What this contributes, and what remains open

The improvement over the scalar result is concrete: the guarantee now
controls all boundary distances in an averaged norm, with an exact
coefficient and a matched independent-geometry baseline. It identifies
a collective geometric quantity that survives rapid microscopic
replacement without a restoring force or protected internal patch.

It does not improve a known flip-chain mixing bound or establish a new
physical theory. The ordered-tree grammar, stationary ensemble, fixed
boundary, and rate-one rule remain assumptions. Small distortion in
this norm is not a derivation of gauge dynamics, local matter, three
spatial dimensions, quantum interference, or molecular binding.
The next substantive gap is whether persistent geometry supports
nontrivial *local* internal observables and transport, rather than just
the slow global rearrangement of this known tree ensemble.

[Calculation and raw evolution](../tools/rewrite_metric_memory.py) ·
[Recorded measurements](../data/rewrite-metric-memory.json).

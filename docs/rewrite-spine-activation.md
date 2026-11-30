# Initial activation versus sustained protection

The lifetime increase in the prepared chain family must be separated from
its initial relaxation. A core that takes longer to become vulnerable is
not thereby a state with a smaller long-time decay rate. Here we derive
size-independent occupation bounds, and decompose the existing lifetime
histories without changing their dynamics.

The setup is the [repeatable outside-growth family](rewrite-escape-spines.md):
one isolated mixed-turn two-relationship neutral core, all compatible flips
at unit rate, and growth disabled during observation. Internal core turnover
is an independent rate-two clock. Everything below concerns this class,
not arbitrary neutral cores or a physical choice of time units.

More generally, the occupation bounds below require a finite exterior
class with accessible killing. This qualification matters: a core in a
class with no accessible killing transition can persist forever instead.

## The destruction clock measures accumulated exposure

Before termination, the only killing events are eligible child-child flips
at the core's two boundary edges. Therefore the instantaneous killing rate
is the integer

```math
h(X_t)\in\{0,1,2\}.
```

Let \(\tau\) be the termination time and define occupation times

```math
T_j=\int_0^\tau\mathbf1_{\{h(X_t)=j\}}\,dt,
\qquad A_\tau=\int_0^\tau h(X_t)\,dt=T_1+2T_2.
```

One can generate the same killed process by evolving the non-killing
exterior transitions and drawing an independent \(E\sim\mathrm{Exp}(1)\).
Terminate when the accumulated hazard first reaches \(E\). This is an
equivalent construction of the specified raw rates, not a new decay law.
For the prepared family, the finite reversible exterior class has an
accessible killing state, as proved in the preceding note, so termination
occurs almost surely. Hence

```math
A_\tau\sim\mathrm{Exp}(1),\qquad
\mathbb E(T_1+2T_2)=1.
```

Since \(\tau=T_0+T_1+T_2\), this gives

```math
\boxed{\mathbb E\tau=\mathbb E T_0+1-\mathbb E T_2},
\qquad
\boxed{\frac12\leq\mathbb E(T_1+T_2)\leq1}.
```

These bounds hold independently of chain length and the details of the
compatible outside environment, provided the same isolated core type,
unit rates, and accessible-killing condition apply. Additional mean lifetime
must predominantly be time
with **zero** immediate killing hazard. It cannot be attributed to an
arbitrarily long mean exposure period with a weakened local killing rate.

For a finite observation horizon \(H\), the exact censored identity is

```math
\mathbb E A_{\tau\wedge H}=P(\tau\leq H),
```

obtained by compensating the single killing-event count. Thus the
corresponding occupation formula contains \(1-S(H)\), not 1. Empirical
sample averages fluctuate around these identities; they are not exact
equalities in a finite Monte Carlo sample.

## Few exposure episodes, not unlimited rapid repair

An exposure episode is a maximal interval with \(h>0\), ending either
in termination or a return to \(h=0\). Let \(M\) count these episodes.
For a state with positive hazard, write \(r_0(x)\) for the total rate of
non-killing transitions that restore zero hazard.

Each eligible boundary edge has one outside endpoint. To remove its
eligibility without killing the core, a rewrite must move the boundary
atom to the other child slot at that endpoint. The killing edge itself
cannot do this nonterminally; at most its other two incident edges can
support such a rewrite. Internal core updates preserve the boundary slots,
and disjoint events cannot change this eligibility. Counting candidate
matches, even if some are counted twice, gives

```math
r_0(x)\leq2h(x).
```

During any exposure episode, the probability of returning to safety is
therefore at most twice the probability of dying: integrate the two exit
intensities up to the end of that episode. These two outcomes exhaust the
episode, since killing hazard remains at least one until it ends. Thus
the conditional probability of termination in each episode is at least
\(1/3\), whatever its entry state. The strong Markov property gives

```math
P(M\geq k)\leq(2/3)^{k-1},\qquad \boxed{\mathbb E M\leq3}.
```

Equivalently, the expected count of returns to safety is
\(\mathbb E\int_0^\tau r_0(X_t)dt\leq2\mathbb E A_\tau=2\).
Long mean lifetimes in this class must be carried by a small expected
number of potentially long safe intervals, not by an ever-increasing
expected number of exposure-and-repair cycles. This does not bound the
duration of those safe intervals.

### The excluded case: an exactly locked component

For a finite exterior class, reversibility gives a simple dichotomy:
either no reachable state has positive killing hazard, in which case
\(\tau=\infty\); or one does, in which case termination occurs almost
surely with finite mean. This follows from finite irreducible Markov
evolution, not an assumption that every core eventually dies.

For example, the paired state

```text
[(0,1,2), (2,0,3), (4,4,1), (5,3,5)]
```

has an active mixed-turn core in its first two rows. The other rows are
parent self-loops, and both core boundary edges join opposite child slots.
The only admissible flips are the two internal neutral core updates.
They preserve those opposite boundary slots, so the active core never
terminates under the fixed-size full flip bank. This is a dynamically
isolated, kinetically locked component, not self-repair or binding.

It has ribbon genus zero, unlike the genus-one prepared family; it is not
reachable from that family using the topology-preserving growth and flips.
It is included to delimit the theorem, not as a spontaneously produced
stable particle or a substitute for the chosen initial conditions.

## Separating the first safe interval

Define the first exposure time

```math
\sigma=\inf\{t:h(X_t)>0\}.
```

Every prepared member starts at zero hazard. Its lifetime decomposes
pathwise as

```math
\tau=\sigma+T_{0,\mathrm{after}}+T_1+T_2,
```

where \(T_{0,\mathrm{after}}\) is time spent safe after first exposure.
The calculation replays the **same** 512 histories used in the previous
time-100 study. For every seed, termination time, censoring flag, and raw
exterior-event count must reproduce exactly. This is an instrumented
reanalysis, not 512 new independent replications. Every change in hazard
and its duration is saved.

All 512 replays reproduced their previous histories exactly, and none was
censored at time 100. Each row below contains 128 histories; uncertainties
are one standard error across those histories.

| Relationships | Mean lifetime \(\tau\) | First exposure \(\sigma\) | Remaining lifetime \(\tau-\sigma\) | Safe time after first exposure |
|---:|---:|---:|---:|---:|
| 20 | 4.255 ± 0.227 | 2.393 ± 0.127 | 1.862 ± 0.209 | 0.829 ± 0.147 |
| 68 | 6.065 ± 0.233 | 4.273 ± 0.155 | 1.791 ± 0.182 | 0.996 ± 0.154 |
| 260 | 8.223 ± 0.339 | 5.695 ± 0.218 | 2.528 ± 0.291 | 1.483 ± 0.212 |
| 516 | 8.686 ± 0.341 | 6.256 ± 0.257 | 2.430 ± 0.296 | 1.561 ± 0.246 |

Between the smallest and largest members, the measured differences are

```math
\begin{aligned}
\Delta\mathbb E\tau&=4.431\pm0.410,\\
\Delta\mathbb E\sigma&=3.863\pm0.287,\\
\Delta\mathbb E(\tau-\sigma)&=0.568\pm0.362.
\end{aligned}
```

First-exposure delay accounts for \(0.872\pm0.074\) of the measured mean
lifetime difference. This is an additive decomposition, not an independently
identified causal mediation fraction. Its delta-method standard error
retains the within-history covariance of \(\tau\) and \(\sigma\).

The main size effect is therefore delayed first activation. There is also
a smaller recurrent-protection effect: postactivation safe time increases
by \(0.733\pm0.286\). The data do **not** establish a size-independent
postactivation law or prove that all protection is initial delay. Estimated
exposure-episode counts are 1.813, 1.719, 2.156, and 2.250, consistent with
the universal expectation bound of three.

No asymptotic decay rate is extracted from these first-passage means.
In particular, a longer initial safe interval is not evidence for an
increasingly stable quasistationary state.

## An exact control shows why hazard alone is insufficient

The previously enumerated frozen-boundary three-row patch has 35 states.
Let \(T\) be its killed generator, \(Q=T+\operatorname{diag}(h)\) its
non-killing generator, and \(Z,A\) its safe and exposed state sets. With
initial state in \(Z\),

```math
\mathbb E\sigma=[(-Q_{ZZ})^{-1}\mathbf1]_0,
\qquad
\nu=[(-Q_{ZZ})^{-1}Q_{ZA}]_{0,:}.
```

Writing \(m=(-T)^{-1}\mathbf1\), the mean remaining lifetime at first
exposure is \(\nu m_A\). Exact arithmetic gives

```math
\begin{aligned}
\mathbb E\sigma&=117/8=14.625,\\
\mathbb E(\tau-\sigma)&=325175/34856\approx9.32910,\\
\mathbb E T_1&=1,\qquad T_2=0,\\
\mathbb E M&=12891/4357\approx2.95869.
\end{aligned}
```

First exposure enters catalogue state 12 with probability \(13/24\)
and state 2 with probability \(11/24\). All seven exposed states have
the same hazard, one, but their exact remaining means range from about
2.303 to 9.361. Thus current hazard does not determine future survival,
and a universal exponential residual lifetime cannot be inferred from it.

The control freezes two patch boundaries and enables only its internal
flips and marked killing edge. Its long return-to-safety delays must not
be substituted for the unrestricted exterior's delays or used as a bound
on them.

## The prepared family occupies an atypical growth sector

Let \(D\) count atoms occurring at the parent port of both incident
relationships. Every completed fixed-size flip preserves \(D\): a
parent-parent internal edge is replaced by another parent-parent edge,
a child-child edge by another child-child edge, and a neutral edge by
another neutral edge. Surviving boundary occurrences keep their parent
versus child type. This extends the earlier growth-count argument to the
full compatible flip bank, not just neutral reassociation.

In the existing transparent-growth catalogue, 39 of 49 rules add no such
edge and 10 add exactly one. Their old boundary retains its parent/child
types, so these increments are independent of the selected occurrence
and surrounding state. With independent uniform rule selection, after
\(k\) growth events,

```math
D_k=D_0+\operatorname{Binomial}(k,10/49),
```

even with arbitrary compatible flips interleaved. This statement is at a
fixed growth count; conditioning on an additional selection event or a
survival outcome would generally change the distribution.

The two-relationship seed has \(D_0=0\), whereas every member of the
prepared chain family has \(D=1\). Thus membership in that whole family
is bounded above by

```math
P(D_k=1)=k\frac{10}{49}\left(\frac{39}{49}\right)^{k-1},
\qquad k=(R-2)/2.
```

| Relationships \(R\) | Probability of \(D=1\) under unselected uniform growth |
|---:|---:|
| 20 | 0.2958 |
| 68 | 0.004530 |
| 260 | \(5.390\times10^{-12}\) |
| 516 | \(2.198\times10^{-24}\) |

These are probabilities of the entire \(D=1\) sector, not of the specific
chain geometry, which is more restrictive. Starting instead from the
protected four-row state and retaining \(D=1\) to 516 rows has probability
\((39/49)^{256}\approx4.191\times10^{-26}\) under unselected growth.

This does **not** rule out a protective local patch embedded in a larger
graph with many parent-parent edges. Nor does it apply to a different,
nonuniform growth law. It does show why repeating the deliberately chosen
zero-increment growth rules is not evidence that this whole growing
family naturally assembles under the current uniform catalogue.

## Physical interpretation and next question

The unit-rate model yields a precise distinction between delayed first
activation, recurrent protection, and time actually exposed to destruction.
None introduces an energy, a force, or a quantum amplitude. In this core
class there is also no feedback from its internal turnover phase to the
outside environment; environmental gating is not autonomous self-repair.

The next question is whether large, **unprepared** environments in typical
growth sectors produce long safe intervals, rather than requiring these
special low-\(D\) initial chains. A long-time decay rate must be measured separately from a large
first-exposure delay before using persistence as evidence for a stable
physical excitation.

Calculation: [rewrite_spine_activation.py](../tools/rewrite_spine_activation.py).
Per-history hazard intervals, decomposition, and exact patch calculations:
[rewrite-spine-activation.json](../data/rewrite-spine-activation.json).

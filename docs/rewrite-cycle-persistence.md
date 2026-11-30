# Equal-rate persistence at larger sizes: active turnover and intermittent protection

Larger raw graphs contain some neutral cycles that survive many actual
relationship replacements at equal microscopic move rates. A replayed
128-relationship example survives 58 core-touching rewrites and remains
identifiable for over nine clock units after all its original core
relationships have been consumed. Its surrounding geometry repeatedly
removes the immediately terminating update channels while internal
updates continue.

The population result is more limited. Across sizes 32, 128, and 512,
mean lifetimes capped at ten clock units are approximately 1.76, 2.10,
and 2.25. This does not establish a growing lifetime scale or a stable
particle. Some long-lived episodes are passive, and the active example
was selected from the observed tail and eventually split.

## 1. A fixed-rate, prospective experiment

Prepare each graph from \(((0,1,2),(1,2,0))\), using the existing 49
transparent growth patches and all three compatible disk-flip types:
neutral, same-slot child–child, and parent–parent. Every growth site and
every eligible flip edge has rate one. Patches are chosen uniformly.
These are declared stochastic clocks, not derived physical constants.

There are twelve independent runs at each target size
\(R=32,128,512\). All 36 prepared graphs have ribbon genus one. Growth
is then disabled, and the full equal-rate flip dynamics run for twenty
clock units. This is a fixed-size persistence experiment in a prepared
ensemble, not stability under continuing growth or a claim of stationary
sampling after a particular relaxation time.

The prospective cohort contains every newly created episode born during
\([5,10)\). Each is followed until its end or time 20. Thus all cohort
members have a potential follow-up of at least ten clock units, avoiding
unknown censoring before the common comparison horizon. Initial cycles
are excluded from the lifetime cohort: their prior ages are unknown.

The cohort contains 2,619 episodes. Preparation used 3,996 growth events
and 4,214 flips; fixed-size observation used another 169,333 flips.
The observation clocks include raw events that return to the same
unlabeled graph, not only changes of canonical state.

The earlier six-state example omitted parent–parent flips. Its lifetime
is therefore not used as a matched size baseline for this full-bank run.

## 2. Identity and replacement are separate measurements

A cycle episode continues through a one-to-one rerouting of its core
across a local event. A merger, split, or disappearance ends the episode;
any resulting cycles begin new episodes. The bookkeeping follows the
overlap of old and new core vertices through the explicit local output
assignment. For neutral and parent–parent events, the cycle correspondence
is one-to-one as required by the exact reaction classification.

This is an explicit candidate identity convention, not an assertion that
a physical particle must lose its identity on every merger or split.

Separately, every relationship occurrence receives an ancestry identifier.
Consuming a relationship removes its occurrence identifier even when a
new relationship occupies the same storage slot. For every episode we
record when **all relationships that formed its birth core have actually
been consumed**, with the episode still present after that event. This
prevents recycled storage positions or unchanged atom names from being
counted as evidence of turnover.

We also record the cumulative fractional replacement count

\[
X_{10}=\sum_{\substack{\text{survived core-touching events}\\
                      \text{episode age}\le10}}
\frac{\#\text{consumed current-core relationships}}
     {\#\text{current-core relationships before the event}}.
\]

This compensates for larger cores having more possible updates. It is
not a count of distinct vertices replaced: the separate birth-occurrence
measurement answers that question.

## 3. Population results

The following are means over the twelve independent runs, with standard
errors across runs. Episodes within one run share an environment and
are not treated as independent statistical replicates.

| Relationships | Cohort episodes | \(\mathbb E[\min(\tau,10)]\) | Survival to age 10 | All birth relationships consumed while episode survives, by age 10 |
|---:|---:|---:|---:|---:|
| 32 | 141 | 1.762 ± 0.262 | 2.49% ± 1.41% | 23.00% ± 2.53% |
| 128 | 449 | 2.105 ± 0.085 | 4.19% ± 1.10% | 24.14% ± 1.88% |
| 512 | 2,029 | 2.248 ± 0.047 | 4.99% ± 0.34% | 25.25% ± 0.71% |

These are finite-horizon results, not estimates of an uncensored mean
over arbitrarily long lifetimes. The largest two sizes do not show an
order-of-magnitude separation from the microscopic time scale. They do
not settle the asymptotic behavior or exclude rare substantially longer
episodes.

The mean birth-core lengths are approximately 2.13, 1.81, and 1.86.
The mean fractional replacement counts \(X_{10}\) are 1.58, 1.92, and
1.85. Neither measurement supplies evidence for an increasing typical
core size or turnover-normalized persistence across these sizes.

Among the pooled episodes that reach age ten:

| Relationships | Episodes reaching age 10 | All birth relationships already consumed by age 5 | No survived core-touching rewrite during the observed episode |
|---:|---:|---:|---:|
| 32 | 3 | 1 | 2 |
| 128 | 20 | 17 | 3 |
| 512 | 102 | 73 | 29 |

These tail counts are descriptive, not independent-episode confidence
estimates. All episodes in the last column began as one-vertex cores.
Their long duration must not be presented as active persistence through
replacement. Conversely, the middle column demonstrates that the tail
is not entirely due to such passive episodes.

## 4. An exact instantaneous termination hazard

For a current core \(c\), let \(h_c(s)\) count eligible child–child
edges with an endpoint on \(c\) and either:

- the other endpoint on that same core; or
- the other endpoint in a different neutral component.

Count an edge only once for a given core. At unit edge rates, this is
the exact instantaneous hazard of ending that core's episode. The first
case splits it; the second merges it with another core or absorbs it
into another basin. A merger can end two distinct episodes through one
raw event. The other event classes do not directly end the episode.

This follows from the [raw cycle-reaction law](rewrite-cycle-reactions.md).
The fast event implementation agrees with the occurrence-aware disk-flip
enumeration on all 466 raw events in the prior four-vertex component;
the hazard count also agrees with direct old/new core correspondence
on those events.

We integrate both \(h_c(s_t)\) and the time for which it is zero, up
to termination or age ten. Across the pooled cohorts, the fraction of
observed episode time with zero immediate termination hazard is about
54%, 61%, and 60% at the three sizes.

Zero hazard does not mean permanent protection. A nonterminating event,
possibly in an attached tree, can create a terminating contact later.
Nor does it mean the cycle itself is inactive: neutral or nonterminating
child–child moves may continue replacing its relationships.

## 5. A replayed active episode

The saved witness comes from the 128-relationship run with seed 109152809,
episode 96. It was selected after observing its long lifetime and turnover;
it is an illustration of the mechanism, not an independent replication
or a representative draw from the full population.

- It is created at time 6.47346 with a four-relationship core.
- All four birth-core occurrences have been consumed after age 1.03804,
  while the episode remains present.
- It survives 58 core-touching rewrites and ends by splitting at age
  10.60803.
- During its first ten clock units, its fractional replacement count is
  25.8333 and its integrated termination hazard is 2.87493.
- Immediate termination hazard is zero for 7.40059 of those ten units.
- Across its full lifetime, 41 survived core-touching rewrites occur
  while the pre-event termination hazard is zero.

The certificate replays all 1,348 raw events from birth through termination,
including events outside the core that can change its environment. It
stores the birth state, subsequent raw updates and fresh atom names,
hazard intervals, and representative intermediate states. The replayed
birth and end graphs both have genus one.

This establishes persistence through extensive replacement under
unchanged microscopic rates, with intermittent geometric removal of
direct destruction channels. It does not establish energetic binding,
a conserved particle identity, or a lifetime that grows with system size.
Conditioning on a long-lived episode favors low-hazard histories; the
witness alone cannot establish a population-wide stabilization effect.

## What this changes in the search

The equal-rate model has a concrete active-persistence mechanism worth
probing, rather than only frozen structures or ancestry-only transport.
But typical lifetimes remain short, and the current size comparison does
not establish a stable particle regime.

A discriminating next calculation is whether branch/contact geometry
predicts protection prospectively, and whether perturbing that geometry
changes the lifetime distribution while leaving the core unchanged.
That would distinguish a causal stabilizing environment from merely
describing selected survivors. Longer observation and continued-growth
experiments remain separate obligations. No physical spacetime metric,
force, quantum amplitude, or unit calibration is asserted here.

[Prospective cohort data](../data/rewrite-cycle-persistence.json) ·
[Replayable witness](../data/rewrite-cycle-persistence-witness.json) ·
[Simulation](../tools/rewrite_cycle_persistence.py) ·
[Witness replay](../tools/rewrite_cycle_persistence_witness.py).

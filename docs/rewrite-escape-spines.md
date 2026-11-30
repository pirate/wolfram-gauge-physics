# Repeated protective growth: a local bypass and a lifetime trend

A fixed growth pattern initially raises the shortest core-destruction
history from two to six rewrites. It cannot make that barrier arbitrarily
large: a six-event bypass uses only three nearby exterior relationships,
regardless of the length of the surrounding chains. Nevertheless, measured
lifetimes continue increasing over the sizes explored. Shortest-path
protection and typical lifetime are distinct questions.

## A repeatable, reachable family

Start from the protected four-relationship state in
[the matched-core calculation](rewrite-core-environment.md). Preserve its
active core `(4,2,5), (5,4,3)` throughout preparation.

At the outside occurrence of boundary atom 2, repeatedly apply catalogue
rule 5. At the outside occurrence of boundary atom 3, repeatedly apply
rule 73. Both are existing boundary-transparent growth rules:

```math
\begin{aligned}
5:\quad (x,a,b)&\longmapsto
   (x,a,u),(u,v,b),(w,w,v),\\
73:\quad (x,a,b)&\longmapsto
   (x,u,b),(u,a,v),(w,v,w).
\end{aligned}
```

Each application adds two relationships. Equal depth \(n\) on both sides
gives \(R=4+4n\). This is deterministic preparation using allowed growth,
not selection of a different rule at each size and not spontaneous assembly.
During observation, growth is off and **all** compatible flips have unit
rate per raw match.

The independent internal core clock can be factored out exactly as derived
in [the preceding construction](rewrite-escape-growth.md). The escape search
therefore enumerates exterior states while preserving raw exterior-event
multiplicities. It does not delete any event that can affect survival.

| Equal depth \(n\) | Relationships | Exact shortest exit length | Shortest raw histories |
|---:|---:|---:|---:|
| 0 | 4 | 2 | 2 |
| 1 | 8 | 3 | 4 |
| 2 | 12 | 4 | 12 |
| 3 | 16 | 5 | 48 |
| 4 | 20 | 6 | 242 |
| 5 | 24 | 6 | 2 |

These searches all completed without a depth or state-budget cutoff. At
depth four, the extra two paths beyond the tempting factorial count of
240 reveal the local bypass. At depth five, those two bypasses are the
only shortest terminating histories. No all-size formula for the exact
minimum is inferred from this table; the all-size upper bound below has
its own explicit proof.

## Context-independent six-event bypass

Every left chain of positive depth contains this three-relationship patch
next to the active core:

```math
A=(x,a,y),\quad B=(y,b,z),\quad C=(q,q,b),
\qquad D=(p,z,r),\quad E=(r,p,t).
```

Here \(D,E\) are the core, \(z\) is its first-child boundary, and
\(x,a,t\) connect the five displayed relationships to the arbitrary
remaining environment. All other displayed atoms are internal. Fresh atoms
\(u_1,\ldots,u_6\) are distinct from the existing atoms.

The following history uses existing compatible flips only. The first five
events leave both core triples literally unchanged:

| Step | Allowed event | \(A\) | \(B\) | \(C\) |
|---:|---|---|---|---|
| 0 | Initial | \((x,a,y)\) | \((y,b,z)\) | \((q,q,b)\) |
| 1 | Neutral, \(A,B\), slot 2 | \((x,u_1,z)\) | \((u_1,a,b)\) | \((q,q,b)\) |
| 2 | Child-child, \(B,C\), slot 2 | \((x,u_1,z)\) | \((u_1,u_2,q)\) | \((q,u_2,a)\) |
| 3 | Neutral, \(A,B\), slot 1 | \((x,u_2,u_3)\) | \((u_3,q,z)\) | \((q,u_2,a)\) |
| 4 | Child-child, \(A,C\), slot 1 | \((x,a,u_4)\) | \((u_3,q,z)\) | \((q,u_3,u_4)\) |
| 5 | Neutral, \(C,B\), slot 1 | \((x,a,u_4)\) | \((u_5,z,u_4)\) | \((q,q,u_5)\) |

Boundary \(z\) is now at child slot 1 on both \(B\) and \(D\).
The sixth event is the eligible child-child flip

```math
D=(p,z,r),\ B=(u_5,z,u_4)
\longmapsto
D'=(p,u_4,u_6),\ B'=(u_5,r,u_6).
```

Following parent incidences afterward gives
\(D'\to E\to B'\to C\to C\). The old two-vertex neutral core has
disappeared. No row outside \(A,B,C,D,E\) was consumed; their boundary
atoms \(x,a,t\) survive. This proves validity in every compatible context,
not merely in one simulated graph. Explicit raw replays at depths
1, 2, 5, and 32 are also recorded.

Consequently, for every positive equal depth,

```math
d_n\leq 6.
```

The reflected right-hand patch supplies the second local route. Increasing
the distance to the original parent-parent edge cannot remove either route.
Suppressing the intermediate child-child flips would change the model and
hide this obstruction.

### A uniform finite-time consequence

The witness also has nonzero probability independent of total graph size.
Its five-row support has six internal edges and three boundary edges.
At every prescribed stage, at most nine raw matches can touch it, each at
rate one. Disjoint exterior events may run freely: they cannot invalidate
the next internal match while the patch rows remain unchanged.

Uniformize the patch-touching events at rate nine, filling unused rate
with null events. Conditional on the first \(j\) prescribed events, the
next designated event has probability \(1/9\) at the next clock tick.
Thus, for every finite member and every \(T>0\),

```math
P(\tau_n\leq T)\ \geq 9^{-6}P\{\operatorname{Poisson}(9T)\geq6\}\ >0.
```

For example, the bound at \(T=1\) is about \(1.664\times10^{-6}\).
It is deliberately conservative, not an estimate of the actual failure
probability. It rules out \(\tau_n\to\infty\) **in probability** for
this family. It does not bound the mean uniformly, nor exclude growth of
the median or a long-lived subpopulation.

For each fixed positive finite \(n\), there is a stronger eventual-termination
statement. With growth off, only finitely many paired-incidence states
exist modulo fresh atom names. Every surviving exterior flip has its
allowed reverse. Hence every state reachable before termination can
return to the initial marked state through surviving flips, and can then
take the displayed exit path. The finite communicating class has a
reachable killing transition, so

```math
P(\tau_n<\infty)=1,\qquad \mathbb E\tau_n<\infty.
```

This proves eventual termination for the entire finite family, not just
for sampled histories. Its bound is not uniform in \(n\). Equivalently,
the finite irreducible killed generator has a strictly negative leading
eigenvalue \(-\lambda_n\), giving an asymptotic exponential survival
tail. Neither the size dependence of \(\lambda_n\) nor the weight of
that tail has been determined here.

## Exact small-patch control

To isolate the bypass, freeze the other two patch boundaries \(x,a\),
allow every internal patch flip, and kill at rate one whenever \(z\)
occupies child slot 1. This is an explicitly modified boundary condition,
not the full exterior evolution or a comparison bound on its lifetime.

The internal orbit has 35 boundary-labelled canonical states and 74 raw
directed flip events; seven states have unit killing hazard. With killed
generator \(T_{\rm patch}\), preserving every raw-event multiplicity,

```math
\mathbb E\tau_{\rm patch}
=\left[(-T_{\rm patch})^{-1}\mathbf1\right]_0
=\frac{104368}{4357}\approx23.9541,
```

and

```math
S_{\rm patch}(t)=1-\frac{t^6}{720}+\frac{t^7}{360}+O(t^8).
```

This resolves an actual multistage activation process within the allowed
patch rules. It is not an imposed effective force or a single fitted
decay rate. The complete integer killed matrix is retained in the data.

## Unrestricted lifetime measurements

For seven prepared family members, 256 independent **full raw**
continuations each give the following time-10 restricted lifetimes.
Uncertainty is one Monte Carlo standard error, conditional on each fixed
prepared graph.

| Depth | Relationships | \(\mathbb E[\min(\tau,10)]\) | Observed survival fraction at 10 |
|---:|---:|---:|---:|
| 1 | 8 | 2.671 ± 0.112 | 0.0078 |
| 2 | 12 | 3.219 ± 0.130 | 0.0078 |
| 4 | 20 | 3.809 ± 0.130 | 0.0195 |
| 8 | 36 | 4.983 ± 0.143 | 0.0547 |
| 16 | 68 | 5.890 ± 0.148 | 0.1133 |
| 32 | 132 | 6.721 ± 0.145 | 0.1523 |
| 64 | 260 | 7.678 ± 0.139 | 0.2930 |

Core turnover remains active. For example, the depth-64 histories average
15.434 surviving whole-core replacements before termination or time 10,
consistent with the exact identity
\(\mathbb E N_H=2\mathbb E\min(\tau,H)\).
No reduction of the core's update rate explains the lifetime trend.

The sizable censoring fraction at the largest size motivates a separate
time-100 calculation. That calculation integrates out only the independent
core clock; it retains the exact full exterior dynamics. Each member has
128 new independent continuations:

| Depth | Relationships | \(\mathbb E[\min(\tau,100)]\) | Observed survivors at 100 |
|---:|---:|---:|---:|
| 4 | 20 | 4.255 ± 0.227 | 0/128 |
| 16 | 68 | 6.065 ± 0.233 | 0/128 |
| 64 | 260 | 8.223 ± 0.339 | 0/128 |
| 128 | 516 | 8.686 ± 0.341 | 0/128 |

Every sampled lifetime in this second calculation ended before time 100;
the largest observed lifetime across the four members was 29.648. The
table therefore contains complete observed lifetimes, although finite
sampling does not rule out a rare longer tail. The final size increment
is only \(0.463\pm0.480\), combining independent standard errors: it
does not resolve continued growth versus saturation. No asymptotic scaling
law is fitted to these four sizes.

These are prepared geometric effects in a classical stochastic rewrite
system, not evidence of spontaneous assembly, energetic binding, quantum
matter, or physical time units. The finite-time lower bound and the measured
lifetime increase are compatible: one concerns an available fast route,
the other the distribution of all competing histories.

## Next mathematical question

A proposed stabilizing structure must be assessed through the full killed
process, including the prevalence and evolution of local bypass patches,
not just its minimum destruction length. Establish whether the growing
typical lifetimes saturate or develop a persistent long-lived component.
In particular, separate time to first positive termination hazard from
the subsequent lifetime: delayed relaxation of the prepared chains must
not be confused with a small long-time decay rate.
Then measure how often these protective environments actually arise under
unselected growth; prepared chain length is not an emergent observable law.

Calculation: [rewrite_escape_spines.py](../tools/rewrite_escape_spines.py).
Exact searches, local witnesses, and patch generator:
[rewrite-escape-spines.json](../data/rewrite-escape-spines.json).
Full raw continuations:
[rewrite-escape-spine-lifetimes.json](../data/rewrite-escape-spine-lifetimes.json).
Longer exact-marginal continuations:
[rewrite-escape-spine-longtime.json](../data/rewrite-escape-spine-longtime.json).

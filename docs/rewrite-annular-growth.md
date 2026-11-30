# Growth kicks, relaxation, and a sign reversal in the effective loop drift

The fixed-annulus stationary law does not survive a growth event unchanged.
An exact finite example shows why this matters: under the full growth
catalogue, growth increases the expected parent-loop count, but growth
followed by complete reassociation relaxation decreases it. The fast
process contributes a finite correction even when its relaxation time
tends to zero.

This is a mathematical result for the declared classical rewrite process,
not an emergent physical force, particle, or quantum evolution.

## Exact single-growth calculation

Take two neutral annuli, each with two vertices and two protected
attachment ends. Join the corresponding protected ends by the two
child–child edges, labeled 0 and 1. A representative is

\[
((2,3,0),(3,2,1),(4,5,0),(5,4,1)).
\]

Reassociation cannot cross these protected edges. Each annulus has three
states with its attachment ends individually marked. The uniform product
over the nine states is stationary for the full reassociation process:
the factors evolve independently, and each has a symmetric generator.
The marks distinguish the counting states; they impose no extra rewrite.
The initial expected parent-loop count is \(4/3\).

Choose one of the four relationships uniformly and one growth patch
uniformly from the chosen bank. For each actual target state \(s\), compute
both its immediate loop count \(L(s)\) and its eventual conditional mean

\[
\bar L(s)=\sum_{\text{one-sided neutral annuli }a}
             \frac{m_a}{2m_a-1}.
\]

Here \(m_a\) is the component's vertex count. Reassociation retains its
protected attachments and the side on which each lies. Two-sided annuli
cannot acquire a one-vertex core. Thus this is the fixed-component mean
from the [annular counting law](rewrite-annular-kinetics.md), evaluated
on the new components created by growth, not on the source components.

The complete calculation has \(9\cdot4\cdot152=5472\) equally weighted
growth cases for the full catalogue and \(9\cdot4\cdot49=1764\) for the
transparent bank. All averages below are exact rational numbers.

| Quantity | Full catalogue | Transparent bank |
|---|---:|---:|
| Initial mean \(L\) | \(4/3\) | \(4/3\) |
| Immediately after growth | \(26/19\) | \(75/49\) |
| After subsequent full relaxation | \(1555/1197\) | \(23582/15435\) |
| Growth-only increment | \(2/57\) | \(29/147\) |
| Relaxation correction | \(-83/1197\) | \(-43/15435\) |
| Net increment after relaxation | \(-41/1197\) | \(3002/15435\) |

For the full catalogue the two increments have opposite signs:

\[
\boxed{\mathbb E[L_{\mathrm{post}}-L_{\mathrm{initial}}]
=\frac{2}{57}>0,\qquad
\mathbb E[\bar L_{\mathrm{post}}-L_{\mathrm{initial}}]
=-\frac{41}{1197}<0.}
\]

This is a single growth event from the specified stationary ensemble,
followed by relaxation with growth disabled. It is not a claim that loops
decrease throughout an indefinitely growing process. The calculation
also proves that a growth event can create a nonzero conditional
equilibrium discrepancy even from an exactly equilibrated source.

## The correct fast-reassociation comparison

At fixed relationship count \(R\), let \(Q_R\) be the rate-one-per-match
reassociation generator. Quotient fresh internal atom names and retain
the protected attachment marks, so each fixed sector is a finite state
space. Let \(G_R\) be the stochastic kernel for one uniformly selected
growth event, mapping level \(R\) to \(R+2\). Use row distributions.

The growth hazard is exactly \(R\), independent of the current shape.
Starting from a post-growth distribution \(\mu_R^+\), the distribution
immediately before the next growth is therefore

\[
\mu_R^-=\mu_R^+ H_{R,\gamma},\qquad
H_{R,\gamma}=\int_0^\infty R e^{-Rt}e^{\gamma Q_Rt}\,dt
=R(RI-\gamma Q_R)^{-1}.
\]

Consequently the exact level-to-level transition is

\[
\boxed{\mu_{R+2}^+=\mu_R^+ H_{R,\gamma}G_R.}
\]

Let \(\Pi_R\) project onto stationary measures within the communicating
sectors. For fixed finite \(R\), \(H_{R,\gamma}\to\Pi_R\) as
\(\gamma\to\infty\). Post-growth samples therefore approach
\(\mu_R^+\Pi_RG_R\), which need not be stationary at the new level.
Samples after subsequent relaxation instead approach
\(\mu_R^+\Pi_RG_R\Pi_{R+2}\). The nine-state example above separates
these distributions exactly.

On a reversible sector, a decaying eigenmode of \(Q_R\) with eigenvalue
\(-\lambda\) is attenuated before the next growth by

\[
\frac{R}{R+\gamma\lambda}.
\]

Thus a large numerical value of \(\gamma\) alone does not establish
timescale separation. The relevant relaxation rates and growth hazard
must be compared. This whole-state criterion is sufficient, not necessary
for a local observable: distant growth may leave its component untouched.
No uniform-in-size spectral bound has been established here.

For an observable such as \(L\), a fully relaxed growth increment is
\(\bar L(s')-\bar L(s)\), averaged over equilibrium source shapes and
their actual growth targets. The immediate kick
\(L(s')-L(s)\) must be supplemented by the relaxation correction
\(\bar L(s')-L(s')\). An increasingly short relaxation interval can
retain a nonzero integrated contribution from \(\gamma Q_RL\).
Setting that contribution to zero would miss the sign reversal above.

## What the growing simulations did and did not establish

The raw coupled experiment used 48 independent runs per condition, the
two rule banks, and reassociation rates \(\gamma=0,1,10,100\). Growth
had rate one per relationship. All runs started at
\(((0,1,2),(1,2,0))\), with observations immediately after reaching
32, 128, and 256 relationships. There were 48,768 growth events and
889,339 reassociations in total. No equilibrium resampling was used.

At 256 relationships the mean deviations from conditional equilibrium
were as follows. Errors are standard errors across independent runs;
they are not a simultaneous multiple-comparison confidence statement.

| Bank | \(\gamma\) | \(L-\bar L\), mean ± SE | Total one-sided core length minus conditional mean, mean ± SE |
|---|---:|---:|---:|
| Full | 0 | 0.553 ± 0.247 | −1.462 ± 0.317 |
| Full | 1 | 0.230 ± 0.258 | −0.691 ± 0.319 |
| Full | 10 | −0.544 ± 0.245 | 0.444 ± 0.366 |
| Full | 100 | 0.510 ± 0.200 | −0.826 ± 0.316 |
| Transparent | 0 | 0.855 ± 0.369 | −1.370 ± 0.471 |
| Transparent | 1 | 0.500 ± 0.353 | −0.837 ± 0.505 |
| Transparent | 10 | 0.818 ± 0.383 | −1.274 ± 0.481 |
| Transparent | 100 | −0.212 ± 0.350 | 0.744 ± 0.461 |

These observations do not establish convergence to conditional equilibrium,
nor do they refute fast equilibration between growth events. They mix
finite-rate relaxation with the immediate growth kick. In particular,
zero post-growth deviation was not a justified fast-rate prediction.
The exact small example supplies that correction to the interpretation;
it does not quantitatively explain the discrepancies at size 256.

The next discriminating measurement is a paired pre-growth/post-growth
comparison, with a separate frozen-growth relaxation control. A larger
post-growth-only sweep would not resolve this ambiguity. A useful next
mathematical step is to derive growth transitions between neutral-component
sectors under the equilibrium projection, including their relaxation
corrections; closure on component sizes alone must not be assumed.

Data: [coupled growth histories](../data/rewrite-annular-growth.json) and
[exact boundary-layer calculation](../data/rewrite-annular-growth-boundary.json).
The corresponding calculation programs are
[growth experiment](../tools/rewrite_annular_growth.py) and
[exact growth kick](../tools/rewrite_annular_growth_boundary.py).

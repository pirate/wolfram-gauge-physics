# Stationary fiber memory beyond defect positions

The full finite gauge dynamics retains defect-count correlations longer
than a comparison process that keeps the entire charge field but averages
over the hidden holonomies. This effect is observed from exactly sampled
stationary initial connections, so no equilibration assumption is needed.

The result isolates a classical fiber-memory effect. It does not establish
binding, quantum coherence, or emergent spatial geometry. The supplied
triangular torus and original stochastic rule bank remain unchanged.

## Direct stationary initialization from the surface constraint

For odd prime $p$, use the graph-derived group $D_p$, and the invariant
sector $Q=F$, full loop image, with reflection faces present. The
[exact population weights](fiber-finite-organization.md) are

$$w_0=p^F-1,\qquad
w_k=\frac{F!}{k!^2(F-2k)!}p^{F-2k}(p-1)^k,
\quad 1\le k<F/2.$$

Draw $k$ by integer-weighted intervals, then uniformly place $k$ identity
faces, $k$ nonidentity rotation faces, and $F-2k$ reflection faces.
There is a particularly simple way to sample the remaining connection:

1. Choose both handle elements $A,B$ independently uniformly in $D_p$.
2. Select a reflection face deterministically from the category field.
   Draw every other face holonomy uniformly in its specified category.
3. In the axial surface-product order write the constraint as
   $LhR=B^{-1}A^{-1}BA$. Set
   $h=L^{-1}B^{-1}A^{-1}BAR^{-1}$.
4. Reconstruct actual links by the existing axial recurrence and apply
   independent uniform non-root vertex frames.

The solved element is always a reflection: the other reflection faces
have odd total parity, whereas a commutator has even parity. Thus there
is exactly one permitted completion for every choice in steps one and
two. The number of completions for an ordered category field is

$$ (2p)^2 p^{F-2k-1}(p-1)^k
=4p\,p^{F-2k}(p-1)^k.$$

At $k>0$, a nonidentity rotation together with a reflection ensures full
$D_p$ image. At $k=0$, reject exactly the configurations whose handles
and face elements lie in one common $C_2$ reflection subgroup. This
subtracts $4p$ completions and matches $w_0$. Rejection is within the
selected population; its category-placement weight is unchanged.
Rooted frame restoration supplies the same factor $(2p)^{V-1}$ for
every canonical connection. This proves uniform sampling of actual raw
connections in the sector, rather than an assumed distribution on
gauge orbits. The construction requires neither burn-in nor a dynamical
irreducibility assumption.

The implementation uses integer discrete draws and reconstructs the
actual native face charges. This is an initial ensemble for the original
evolution, not a new physical update or an imposed equilibrium force.

## Two distinct reductions

Write $q$ for the complete face-charge field and $K=N_E=N_Z$ for its
defect count. Under the stationary raw measure $\pi$, define orthogonal
conditional-expectation projections $P_q$ and $P_K$. The two compressed
generators are

$$G_q=P_qGP_q,\qquad G_K=P_KGP_K.$$

They define reversible comparison chains with the correct stationary
marginals. Neither is assumed to reproduce the raw time evolution.
The count-chain birth and death rates are the already derived
$\bar\lambda_\pm(k)$. The charge-field chain can also be derived exactly:

- On each undirected dual edge, exchange different categories at rate
  four, plus two if an identity face is involved.
- At each rooted $RRR$ fan, each of the six $E/R/Z$ layouts has rate
  $4(p-1)/p^2$.
- Each rooted fan with one of each category returns to $RRR$ at rate four.
- At $K=0$, multiply the forward rates by $p^F/(p^F-1)$ for full-image
  conditioning. Angular updates leave $q$ unchanged and contribute no
  direct transition to $G_q$.

For a given $RRR$ fan, its three commonly based reflection labels are
uniform before full-image filtering. Collapsing that contractible fan
leaves an exterior with a reflection, so the surface convolution has
equal completion counts for every local triple. The guard
$(a=b)\operatorname{xor}(b=c)$ has probability $2(p-1)/p^2$.
Summing the twelve original reaction channels yields the six forward
rates above. If fewer than three reflection faces exist, there is no
$RRR$ fan. At $K=0$, removed proper-image states have no changing
reaction, hence only the normalization is corrected.

The comparison chain keeps actual defect positions and their encounter
geometry. It is used only to isolate what is lost by averaging fibers;
the full raw-link evolution remains the model being investigated.

## An exact measure of the discarded fiber dependence

Let $N_{RRR}(q)$ and $N_{ERZ}(q)$ count rooted fans with the stated
category patterns. The actual count drift is

$$g=GK=\lambda_+-\lambda_-,$$

while its charge-field conditional mean is

$$g_q=\mathbb E[g\mid q]
=\frac{24(p-1)}{p^2}N_{RRR}(q)-4N_{ERZ}(q),$$

with the same $K=0$ forward correction. Its count-only conditional mean
is $g_K=\bar\lambda_+(K)-\bar\lambda_-(K)$. Orthogonality gives

$$\boxed{\mathbb E(g-g_K)^2
=\mathbb E(g-g_q)^2+\mathbb E(g_q-g_K)^2.}$$

The first term is fiber dependence remaining after every charge position
is specified; the second is position dependence discarded by keeping
only the count. It is a decomposition of drift variance, not a division
of a physical energy or of the total relaxation time.

For $f=K-\mathbb E_\pi K$, let $C(t)=\langle f,e^{tG}f\rangle_\pi$.
The original schedule is reversible, so

$$\boxed{C_{\rm raw}''(0)-C_q''(0)
=\|Gf\|_\pi^2-\|P_qGf\|_\pi^2
=\mathbb E(g-g_q)^2.}$$

Thus a positive fiber residual has an exact dynamical interpretation:
it is the initial curvature missing from the full-position Markov
projection. The correlations have the same initial value and slope.

Independent stationary sampling gives the following estimates, each
from 8,192 connections. Errors are one standard error across draws.

| $F,p$ | Fiber residual $\mathbb E(g-g_q)^2$ | Position residual $\mathbb E(g_q-g_K)^2$ |
| --- | ---: | ---: |
| $32,257$ | $295.37\pm9.22$ | $48.65\pm1.03$ |
| $128,4099$ | $95.33\pm5.19$ | $22.02\pm0.76$ |
| $512,65537$ | $23.71\pm2.69$ | $6.55\pm0.48$ |

The sampled fiber/position cross terms are consistent with the exact
zero expectation. Both contributions matter; in these cases the larger
instantaneous contribution is the hidden fiber state.

## Memory equation and a bound beyond the initial expansion

Let $P=P_q$, $Q=I-P$, and $U(t)=Pe^{tG}P$ on charge-field observables.
Eliminating the orthogonal subspace gives the exact finite-dimensional
memory equation

$$\dot U(t)=PGP\,U(t)+\int_0^tM(t-s)U(s)\,ds,
\qquad M(t)=PGQe^{tQGQ}QGP.$$

Here $M(t)$ is positive semidefinite because $G$ is self-adjoint and
$e^{tQGQ}$ is a positive operator. The displayed drift variance equals
$\langle f,M(0)f\rangle_\pi$. This is a specialization of the standard
[conditional-expectation projection formalism](https://arxiv.org/abs/1610.01696),
not a newly invented general memory equation.

There is also an exact integrated comparison. Put $A=-G$ and take
$s>0$. The compressed resolvent is the Schur complement

$$P(s+A)^{-1}P
=\left[s+A_{PP}-A_{PQ}(s+A_{QQ})^{-1}A_{QP}\right]^{-1}
\succeq(s+A_{PP})^{-1}.$$

Applying the same argument to the nested count projection yields

$$\boxed{\int_0^\infty e^{-st}C_{\rm raw}(t)\,dt
\ge\int_0^\infty e^{-st}C_q(t)\,dt
\ge\int_0^\infty e^{-st}C_K(t)\,dt.}$$

This holds without irreducibility. It is an ordering of Laplace-weighted
correlations, not a general pointwise ordering at every time. No white
noise or instantaneous-memory approximation is made for the raw system.

## Full finite dynamics and the position-retaining comparator

The raw experiments use $\alpha=1$, run to time $F$, and start from the
stationary sampler. There are 128 independent trajectories at $F=32,128$
and 64 at $F=512$, using respectively $p=257,4099,65537$ so that
$F^2/p\approx4$. All original raw-link transitions are retained.
The complete calculation uses 969,222,991 raw proposals.

The charge-field comparison uses the same initial-ensemble seeds but
independent evolution clocks. Count-only covariance is computed directly
from its tridiagonal generator, without trajectory fitting. All three
comparisons therefore use the same stationary count law.

For each trajectory, covariance is averaged over all available origins
on a 129-point uniform time grid, centered using the exact stationary
mean, not the trajectory mean. At lag $F/32$:

| $F$ | Raw gauge $C(t)$ | Full-position projection $C_q(t)$ | Raw minus position projection |
| ---: | ---: | ---: | ---: |
| 32 | $0.15658$ | $0.00880$ | $0.14778\pm0.01311$ |
| 128 | $0.27744$ | $0.05423$ | $0.22321\pm0.02009$ |
| 512 | $0.33837$ | $0.14549$ | $0.19289\pm0.03124$ |

The count-only values at these lags are approximately $0.000407$,
$0.000443$, and $0.000457$. Thus positions restore part of the memory,
and the actual fiber dynamics restores a further, resolved part. The
difference errors use paired trajectory estimates because the initial
draws are shared. The complete lag grid is retained in the data; this
table is a finite-sample comparison, not an asymptotic decay law.

At the longest lags some empirical covariances are negative within their
uncertainty. True stationary autocovariance here is a nonnegative spectral
mixture; those noisy estimates do not demonstrate oscillations.

Count-matched $E/Z$ neighbor ratios in the raw samples are
$1.035\pm0.013$, $1.015\pm0.024$, and $1.024\pm0.066$.
The small-volume excess is retained rather than called perfect agreement.
The exact stationary ensemble is spatially exchangeable, so its true
ratio is one; these finite measurements do not establish binding.

## Consequence

The hidden fiber state is dynamically consequential even after every
defect position is retained. That is a concrete bottom-up memory effect
in the finite model, stronger than merely detecting a hidden variable
or a long unbound encounter. It does not yet identify a localized stable
object. The next useful intervention is to vary the original angular
rate: the charge projection is unchanged, while the orthogonal fiber
dynamics—and therefore the memory kernel—can change.

The [angular-memory analysis](fiber-angular-memory.md) now proves a
monotone resolvent response and a strictly positive finite-volume memory
gap that survives even infinite angular speed. The finite-rate numerical
differences themselves remain unresolved at the current sample size.

Apparatus and evidence:
[stationary connection construction](../tools/fiber_prime_stationary.py),
[raw stationary trajectories](../tools/fiber_stationary_memory.py),
[charge-field projection](../tools/fiber_charge_projection.py),
[drift disintegration](../tools/fiber_stationary_drift.py),
[raw covariance and trajectories](../data/fiber-stationary-memory.json),
[position-retaining comparison](../data/fiber-charge-projection.json),
[independent drift samples](../data/fiber-stationary-drift.json).

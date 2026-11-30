# Post-birth scale selection: lifetime control and full-link comparison

The [source-scale theorem](fiber-source-scale.md) gives a uniform nonzero
birth angle. Can subsequent motion preferentially retain small curvature?
This calculation separates two questions:

1. In the isolated-pair comparison process, lifetime conditioning does
   not bias a uniform angle. We can calculate the probability of ever
   visiting a small-angle window before annihilation exactly.
2. Full finite-link runs, including additional births and deaths, show
   no resolved positive angular-scale enrichment in the preselected
   comparison reported below. This is bounded evidence, not a no-go
   theorem for the full model.

Neither calculation identifies a physical energy, a bound molecule, or
emergent spacetime. The geometry and microscopic stochastic bank remain
the ones already supplied to the model.

## The isolated-pair comparison has a geometry-dependent angular clock

Let $Y_t=(i_t,j_t)$ be the identity and rotation positions in the
[generic one-constraint encounter process](fiber-dilute-encounter.md),
stopped at annihilation time $\tau$. Its positive killed operator is
$K=L_Y+\operatorname{diag}\kappa$. The number of reflection neighbors of
the rotation is

$$
n(Y)=3-\mathbf1_{i\sim j}\in\{2,3\}.
$$

For an odd prime fiber, let $m=(p-1)/2$ and $D\in\{1,\ldots,m\}$ be
rotation-class distance. The actual folded angular generator is the
reflecting path Laplacian $L_m$: each neighboring class transition has
rate one in its own operational time. At either endpoint only one
class-changing direction remains. The central signed-angle flip is
invisible to $D$.

Combining this angular generator with the already derived autonomous
position generator gives the comparison operator

$$
\mathcal K=K\otimes I_m+2\alpha\operatorname{diag}(n)\otimes L_m.
$$

This is an **angularly decorated isolated-pair comparator**, not an
assertion that the full finite-$p$ raw process closes on $(Y,D)$.
Additional finite-field coincidences and additional inherited relations
can invalidate the autonomous geometry assumption. The full-link
experiment below does not use this comparator to update its states.
Nor is a uniform approximation on angular mixing times established.

Conditioning on the entire geometry and death history leaves a path
walk with angular clock

$$
A_t=2\alpha\int_0^{t\wedge\tau} n(Y_s)\,ds.
$$

The angular walk can be taken independent of $Y$ before this time
change. Uniform initial $D$ remains uniform at every operational time.
Consequently its law is uniform even conditional on $\tau>t$ and the
complete surviving geometry history. Longer lifetimes do not favor a
particular angular class in this comparator.

## Exact residence and excursion bounds, including long-lived tails

Use the uniform-parent-fan birth law $\nu=\kappa/\sum\kappa$ from the
encounter calculation. On the full ordered position space,
$\sum\kappa=72F$ and
$\nu^T K^{-1}=\mathbf1^T/(72F)$. Since there are $F(F-1)$ ordered
positions and $3F$ adjacent ones,

$$
\mathbb E_\nu\tau=\frac{F-1}{72},\qquad
\mathbb E_\nu\int_0^\tau n(Y_s)\,ds=\frac{F-2}{24},
$$

$$
\boxed{\mathbb E A_\tau=\frac{\alpha(F-2)}{12}.}
$$

For a window of $w$ angular classes, uniformity gives

$$
\mathbb E\int_0^\tau\mathbf1_{D_t\le w}\,dt
=\frac{w}{m}\frac{F-1}{72}.
$$

This expected residence is independent of $\alpha$. More visits to the
window under faster angular diffusion need not mean more residence there.

For uniform initial angle, the path Dirichlet form of $d\mapsto d$ is
$(m-1)/m$. The spectral inequality $1-e^{-u}\le u$ gives

$$
\mathbb E(D_{\tau-}-D_0)^2
\le\frac{\alpha(F-2)(m-1)}{6m}.
$$

There is also a maximal-excursion bound. A reflecting path walk can be
realized by folding a symmetric nearest-neighbor walk on the integers
with period $2m$. The folding map is one-Lipschitz. Conditional on its
operational horizon, the unfolded martingale has variance $2A_\tau$;
the maximal submartingale inequality therefore yields

$$
\boxed{\Pr\left(\sup_{t<\tau}|D_t-D_0|\ge r\right)
\le\frac{\alpha(F-2)}{6r^2}.}
$$

These bounds use the complete mean occupation, including the rare long
excursions responsible for broad lifetimes. At $F=512,p=65537,\alpha=1$,
the bound for a change of at least $0.1m$ is about $7.92\times10^{-6}$.
This number belongs to the comparator, not a measured bound for the full
finite-link process.

The dimensionless competition is $\alpha F/p^2$. In the earlier
few-defect scaling $p\sim F^2/\zeta$, it is of order
$\alpha\zeta^2/F^3$. Increasing computer throughput does not change this
ratio. Raising $\alpha$ does change the relative microscopic rates, and
large-$\alpha$, growing-volume limits are outside the existing
fixed-rate one-constraint coupling guarantee.

## The complete angular clock is a positive exponential mixture

The same reversible birth law gives more than a moment bound. Set
$N=\operatorname{diag}(n)$ and diagonalize

$$
B=N^{-1/2}KN^{-1/2},\qquad Bu_j=\beta_j u_j.
$$

For $\alpha>0$, Feynman--Kac gives

$$
\mathbb E_\nu e^{-sA_\tau}
=\nu^T(K+2\alpha sN)^{-1}\kappa
=\sum_j\rho_j\frac{\beta_j}{\beta_j+2\alpha s},
$$

$$
\rho_j=\frac{(u_j^TN^{-1/2}\kappa)^2}
{(\sum\kappa)\beta_j},\qquad \rho_j\ge0,\quad\sum_j\rho_j=1.
$$

Thus the operational horizon is a mixture of exponential variables
with rates $\beta_j/(2\alpha)$. Positivity uses the particular
$\nu\propto\kappa$ birth law; arbitrary initial position laws need not
have these positive mixture coefficients. Translation reduction uses
the equivalent normalization $\sum\kappa=144$.

## Exact probability of reaching a small-angle window

For an independent exponential angular horizon of rate $r$, put
$q=m-w$ and $\eta=\operatorname{arcosh}(1+r/2)$. Solving the one-dimensional
absorbing-window/reflecting-endpoint recurrence gives

$$
h_w(r)=\frac wm+
\frac{\sinh(q\eta)}
{2m\sinh(\eta/2)\cosh((q+1/2)\eta)}.
$$

The first term counts rotations born inside the window. Averaging over
the operational-clock mixture gives

$$
\boxed{\Pr_\nu(\exists t<\tau:D_t\le w)
=\sum_j\rho_j h_w\left(\frac{\beta_j}{2\alpha}\right).}
$$

At $\alpha=0$ this probability is simply $w/m$. The formula includes all
returns and the entire lifetime distribution, not a finite-time cutoff.
For the unit-step window $w=1$, numerical evaluation gives:

| $F,p$ | Born at unit step | Ever unit-step, $\alpha=1$ | Ever unit-step, $\alpha=16$ |
| --- | ---: | ---: | ---: |
| $32,31$ | $0.0666667$ | $0.1313033$ | $0.3710543$ |
| $32,257$ | $0.0078125$ | $0.0153871$ | $0.0458470$ |
| $128,4099$ | $0.000488043$ | $0.00141263$ | $0.00467791$ |
| $512,65537$ | $0.0000305176$ | $0.000134913$ | $0.000478973$ |

In the largest comparator, fewer than $0.05\%$ ever visit the unit-step
class even at $\alpha=16$. Faster angular motion increases the visit
probability while leaving expected fractional residence uniform. It
does not concentrate a persistent population at small angles.

The [calculation](../tools/fiber_one_pair_angle.py) uses a 1,022-state
spatial matrix for the last case instead of its 33,488,896-state
translation-reduced position/angle product. A direct joint sparse solve
at $F=32,p=31$ independently agrees with the formula. The reported
numbers are numerical evaluations of an exact comparator formula.
[Mixture weights and results](../data/fiber-one-pair-angle.json) are saved.

## Full finite-link experiment: no resolved population enrichment

For each of $p=31,257$ on 32 faces, sample 4,096 independent uniform
full-image all-reflection connections and follow the original rules to
their first reaction. All reached it before the predeclared cutoff of
eight time units. From each resulting raw connection, run paired
$\alpha=0,1,16$ trajectories to age three, with every later reaction
retained. These use 110,880,556 shared proposal slots across the two
fiber sizes. There are no frozen anchors, artificial particles,
replenishment rules, or ancestry-label conventions.

At each age read **all current rotation faces**. With $K$ their count,
the cosine excess is

$$
X=\sum_{f\in Z}\cos(2\pi z_f/p)+\frac{K}{p-1},\qquad
\Delta=\frac{\mathbb E X}{\mathbb E K}.
$$

Positive $\Delta$ indicates bias toward identity in this first angular
moment. The $\alpha=0$ reference has exact $\mathbb E X=0$ at all ages:
the entire word-only process retains dilation symmetry. Unit-step and
small-window excesses are recorded as additional observables.

The primary comparison, specified before the run, is
$\Delta_{16}-\Delta_0$ at age one for the two primes. Errors use paired
independent-trial ratio influence functions, not time samples treated as
independent observations.

| Fiber | Primary contrast | One standard error | Approximate joint-95% interval |
| --- | ---: | ---: | ---: |
| $p=31$ | $-0.008773$ | $0.007737$ | $[-0.02612,\ 0.00857]$ |
| $p=257$ | $-0.010484$ | $0.012455$ | $[-0.03840,\ 0.01743]$ |

The intervals use normal-approximation Bonferroni correction for the two
primary contrasts. They are statistical bounds on this cosine measure,
not bounds on every possible angular distribution or unit-step fraction.
Other ages, angular rates and windows are exploratory and are retained
without selecting a favorable one after seeing the results.

Additional reactions are substantial: by age one the $\alpha=16$ runs
average 29.32 forward and 26.36 backward reactions at $p=31$, and 5.74
forward and 5.35 backward reactions at $p=257$. This experiment is not a
single-pair simulation disguised as a full run. Nevertheless, the
preselected comparison does not resolve positive angular-scale selection.

[Original finite-link apparatus](../tools/fiber_postbirth_scale.py) and
[all trial observations](../data/fiber-postbirth-scale.json) are retained.

## Consequence and remaining question

Long lifetimes, repeated visits to low-curvature classes, and a fall in a
bounded angular observable each have nonbinding explanations. The
isolated-pair formula provides a quantitative baseline for them; the
full-link comparison has not yet shown a persistent excess beyond the
uniform source reference.

This does not exclude collective selection in other regimes or in
correlated preparations. It does mean the present source-plus-isolated-
pair mechanism is insufficient. Further work must identify an actual
collective correlation or primitive-level mechanism that creates and
maintains a scale, rather than infer it from activity, longevity, or an
isolated low-angle visit.

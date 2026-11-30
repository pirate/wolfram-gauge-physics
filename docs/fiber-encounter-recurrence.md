# Logarithmic encounter times and intermittent pair lifetimes

For the exact stopped one-constraint $E/Z$ phase, the uniform-position
mean annihilation time satisfies

$$\boxed{\mathbb E_{\mathrm{unif}}T
=\frac{\sqrt3}{40\pi}\,F\log F+O(F).}$$

The coefficient follows from the original local rates, not a fitted
diffusion constant. This sharpens the earlier
[nonbinding encounter baseline](fiber-dilute-encounter.md): newly born
pairs have mean lifetime $(F-1)/72$, but randomly separated pairs need
an additional logarithmic factor to find one another.

This is classical two-dimensional recurrence in a particular derived
position process, not a new general recurrence theorem. The spatial
torus remains supplied. The position closure is exact only during the
one-constraint phase in the generic fine-fiber model; it is not a
closure of the unstopped finite-fiber dynamics with additional reactions.

## Free relative motion and its acoustic branch

An identity defect exchanges with a reflection at rate six, and a
rotation defect exchanges with a reflection at rate four. Away from
contact, their relative motion is that of these two independent walks.
There are two sublattices for each defect, hence four internal relative
states per cell. On a side-$L$ torus, $F=2L^2$. With the existing convention,

$$\phi(k)=1+e^{-ik_y}+e^{ik_x},\qquad
\lambda_\pm(k)=3\pm|\phi(k)|.$$

The four free relative Bloch eigenvalues are
$6\lambda_\sigma(k)+4\lambda_\tau(k)$, with
$\sigma,\tau\in\{-,+\}$. Only one vanishes at zero momentum:

$$\Lambda(k)=10(3-|\phi(k)|)
=k^TD_{\mathrm{rel}}k+O(|k|^4),\qquad
D_{\mathrm{rel}}=\frac{10}{3}
\begin{pmatrix}1&1/2\\1/2&1\end{pmatrix}.$$

Its normalized eigenvector has squared modulus $1/4$ in each internal
component. The other branches have a positive gap. Thus the free
relative Green function, with its constant mode removed, has diagonal

$$g_L=\frac{1}{4L^2}\sum_{k\ne0}\frac1{\Lambda(k)}+O(1)
=c\log L+O(1),\qquad
c=\frac1{8\pi\sqrt{\det D_{\mathrm{rel}}}}
=\frac{\sqrt3}{40\pi}.$$

Compare the momentum sum with the integral over annuli
$L^{-1}\lesssim|k|\lesssim1$. The angular integral of
$(k^TD_{\mathrm{rel}}k)^{-1}$ is
$2\pi/\sqrt{\det D_{\mathrm{rel}}}$. The quartic dispersion correction
and gapped branches contribute bounded terms. On any fixed finite set,

$$G_L|_{S\times S}=g_L\mathbf1\mathbf1^T+H_L,\qquad
\sup_L\|H_L\|<\infty.$$

Subtracting a common diagonal removes the leading acoustic singularity:
fixed-position phase factors and acoustic projector differences vanish
at least linearly at zero, leaving an integrable $O(|k|^{-1})$ remainder.
These are standard Green-function methods; see
[Lawler and Limic, *Random Walk: A Modern Introduction*](https://www.math.uchicago.edu/~lawler/srwbook.pdf)
for background on two-dimensional potential kernels.

## Why the contact rules preserve the leading coefficient

The actual pair cannot collide. At distance one it can exchange its
positions at rate six and annihilates at rate sixteen; at distance two
it annihilates at rate four. These are exactly the original rates.

To compare matrices on equal spaces, add the two forbidden collision
states as isolated states with killing rate one. This is algebraic
padding: they are disconnected from the physical process, and no
simulated trajectory can enter them. Write

$$\widetilde K=L_0+V,$$

where $L_0$ is the free relative Laplacian on $N=4L^2=2F$ states.
The matrix $V$ is supported on just twenty relative states: two padded
collisions and eighteen physical states within annihilation range.
Its entries and support are independent of $L\ge4$.

Let $u=\widetilde K^{-1}\mathbf1$ and $j=Vu$. The two padded entries
of $u$ equal one; the others are the actual mean annihilation times.
Summing the Poisson equation and applying the free pseudoinverse gives

$$\mathbf1^Tj=N,\qquad u=\bar u\mathbf1-G_Lj.$$

Every state in the twenty-state support has strictly positive total
killing $\kappa=\widetilde K\mathbf1=V\mathbf1$: one, four, or sixteen.
Since $u\ge0$ and $\kappa^Tu=N$, each local $u_i\le N/\kappa_i$.
Consequently $\rho=j/N$ is uniformly bounded and $\mathbf1^T\rho=1$.
On the support,

$$u_i/N=\bar u/N-g_L-(H_L\rho)_i.$$

Both the left side and the last term are bounded independently of $L$,
so $\bar u=Ng_L+O(N)$. Removing the two padded entries gives

$$\mathbb E_{\mathrm{unif}}T
=\frac{N\bar u-2}{N-2}
=Nc\log L+O(N)=cF\log F+O(F).$$

This proves the coefficient despite contact exchange, exclusion, and
finite killing rates. It does not replace contact by an absorbing point
or assume instantaneous annihilation.

## Exact finite calculation with a twenty-state correction

Fourier inversion supplies the free Green matrix on the local support.
The same identities give the finite system

$$\begin{pmatrix}I+VG_L&-V\mathbf1\\\mathbf1^T&0\end{pmatrix}
\begin{pmatrix}\rho\\\bar u/N\end{pmatrix}
=\begin{pmatrix}0\\1\end{pmatrix}.$$

This is an exact algebraic reduction evaluated in floating point. It
agrees with the independent sparse position calculation at its five
available volumes. Extending it gives:

| Faces $F$ | Uniform-position mean $T$ | Newborn mean $T$ | $\mathbb E_{\rm unif}T/F-c\log F$ |
| ---: | ---: | ---: | ---: |
| 512 | 29.816739 | 7.097222 | -0.02774840 |
| 8,192 | 787.800517 | 113.763889 | -0.02803237 |
| 32,768 | 3,776.751965 | 455.097222 | -0.02804970 |
| 131,072 | 17,610.854320 | 1,820.430556 | -0.02805447 |
| 524,288 | 80,460.621833 | 7,281.763889 | -0.02805578 |

The final column illustrates the bounded remainder; the theorem does
not prove a value for its apparent limit. The largest case has 1,048,574
physical relative states. These are position-generator calculations,
not half-million-face full gauge simulations.

## Lifetime fluctuations grow even without binding

Use the physical relative generator $K$, its killing vector $\kappa$,
and the actual fan-averaged newborn law $\nu=\kappa/144$. Symmetry and
$K\mathbf1=\kappa$ imply

$$\mathbb E_\nu T^2
=2\nu^TK^{-2}\mathbf1
=\frac2{144}\mathbf1^TK^{-1}\mathbf1
=2\mathbb E_\nu T\,\mathbb E_{\mathrm{unif}}T.$$

Together with $\mathbb E_\nu T=(F-1)/72$, this gives

$$\boxed{\frac{\operatorname{Var}_\nu T}{(\mathbb E_\nu T)^2}
=\frac{2\mathbb E_{\mathrm{unif}}T}{\mathbb E_\nu T}-1
=\frac{18\sqrt3}{5\pi}\log F+O(1).}$$

Broad lifetimes therefore arise in the unbound encounter process.
Exponential lifetimes would have squared coefficient of variation one;
this diverges instead.

There is a stronger warning about the mean. On the infinite relative
lattice the free acoustic Green integral diverges, so the symmetric walk
is recurrent. The connected physical motion differs only by a finite
local modification and remains recurrent. Repeated visits to the reaction
neighborhood, each with a nonzero chance of annihilation, imply
$T_\infty<\infty$ almost surely from a newborn pair. The recurrence and
electrical-network argument is standard; see
[Doyle and Snell, *Random Walks and Electric Networks*](https://math.dartmouth.edu/~doyle/docs/walkspdf/walks.pdf).

For each fixed time, couple the torus and infinite processes until
wrapping. Jump rates are uniformly bounded and initial relative support
is finite, so fixed-time survival probabilities converge. For any fixed
$M$ and sufficiently large $F$,
$\Pr(T_F>\varepsilon F)\le\Pr(T_F>M)$.
Take $F\to\infty$ and then $M\to\infty$ to obtain

$$\boxed{T_F/F\longrightarrow0\text{ in probability},\qquad
\mathbb E(T_F/F)\longrightarrow1/72.}$$

The scaled lifetimes are not uniformly integrable: rare large excursions
carry the mean. A newborn lifetime of order $F$ in expectation must not
be interpreted as a typical stable object lasting that long.

## Consequence for the finite-fiber search

The [finite stationary population law](fiber-finite-organization.md)
identifies $p\sim F^2$ as a few-defect regime, but count hides encounter
history. In the stopped pair phase, an exponential death law with mean
$(F-1)/72$ would contradict the results above; matching the mean cannot
justify it.

This does not prove a corresponding limit for the full finite system:
at $p\sim F^2$ on time $F$, additional reactions need not be negligible.
Their interaction with recurrent excursions is the next unresolved
question. Stabilization must be distinguished from logarithmic search
times, broad lifetimes, and the previously established absence of
lifetime-integrated positional enrichment in this baseline.

Apparatus and calculations:
[free Green function with exact local correction](../tools/fiber_encounter_green.py),
[finite-volume results and lifetime moments](../data/fiber-encounter-green.json).

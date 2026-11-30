# Source slowdown from hidden elastic returns

The [first-source calculation](fiber-source-intermittency.md) measured a
waiting time substantially longer than the inverse mean instantaneous
reaction rate. Here the original elastic update words give a sequence of
**non-fitted lower bounds** on that slowdown:

$$
4,\qquad \frac{323}{71}=4.5492957746\ldots,\qquad
\frac{72930277681}{15719845999}=4.6393760909\ldots.
$$

These are fixed-volume, large-prime bounds, established by the finite
calculations below for the supplied triangular tori with $F=32,128$ faces.
They are not an exact limiting coefficient, a bound uniform in growing
volume, or evidence of quantum or molecular binding.

## The elastic words transport linear relations

Work in the all-reflection sector of the affine dihedral model over
$\mathbb F_p$, with $p$ an odd prime. Fix the raw edge signs. The remaining
raw connection coordinates form a vector $a\in\mathbb F_p^E$, where
$E=3F/2$. For every edge $e$, let $r_e$ be the primitive integer covector
expressing flatness of the quadrilateral surrounding that edge.
It has four nonzero entries, all $\pm1$, and $(r_e)_e=0$.

The original Hurwitz words act as sparse shears:

$$
a_e\longmapsto a_e\pm r_e\cdot a.
$$

Other raw coordinates are unchanged. Each sign occurs at rate two,
accounting for its two rooted realizations. The shear has determinant one;
its inverse is the opposite sign shear. Consequently an inherited relation
$\ell\cdot a=0$ follows the dual updates

$$
\ell\longmapsto\ell\pm\ell_e r_e,
\qquad\text{rate two for each sign and edge.}
$$

Primitive integer covectors are identified up to sign. This transport law
comes from the original connection updates, not an added particle motion.
The apparatus checks the raw symbolic words against these shears for every
rooted elastic channel on the 32-face torus, in both a constant and a
nonconstant compatible sign field.

Call a relation **visible** when its normal is one of the $m=E$
quadrilateral normals. Otherwise call it hidden: the relation persists,
but does not by itself make a reactive pair locally visible. This
terminology refers to a single generic relation; coincident independent
relations require the original full reaction law.

## Local competition and the first return layer

A single visible relation has reaction rate $48$. Its four nonzero
coordinates give eight distinct elastic exits of rate two each, all to
hidden relations. Thus its first reaction-or-hide event has total rate
$64$: reaction probability $3/4$, hiding probability $1/4$.

Four of its first hidden neighbors have six-edge support and total elastic
rate $24$; the other four have seven-edge support and total rate $28$.
Each has total return rate $4$ to the visible set. A return need not be to
the original quadrilateral. Hiding therefore does not erase the relation
or attach it permanently to a site.

## Finite return neighborhoods

Start with all visible normals and retain those reachable within $d$
elastic changes. On this finite set form $K_d$: its diagonal includes the
**full** outgoing elastic rate, its off-diagonal entries are minus the
rates to retained neighbors, and its visible diagonal receives an
additional $48$. Exits from the retained set are a Dirichlet boundary for
the calculation, not a modification of the simulated dynamics.

With $v$ the visible-set indicator, define

$$
a_d=\frac1m v^T K_d^{-1}v,
\qquad \gamma_d=\frac1{1-48a_d}.
$$

At depth zero, $K_0=64I$, giving $a_0=1/64$ and $\gamma_0=4$.
Depth one has three exact equitable classes of sizes $m,2m,2m$:

$$
Q_1=\begin{pmatrix}
64&-8&-8\\
-4&24&0\\
-4&0&28
\end{pmatrix},\qquad b_1=\begin{pmatrix}1\\0\\0\end{pmatrix}.
$$

This quotient is self-adjoint in the class-size-weighted inner product.
Solving it gives $a_1=21/1292$ and $\gamma_1=323/71$.

Depth two retains 1,536 normals at $F=32$ and 6,144 at $F=128$.
Exact refinement by summed transition rates produces the same 12-class
quotient in both cases. Rational solution gives

$$
a_2=\frac{9535071947}{583442221448},\qquad
\gamma_2=\frac{72930277681}{15719845999}.
$$

The full integer quotient and class sizes are in the
[calculation record](../data/fiber-source-capacity.json).
This is exact lumping of a finite linear equation, not approximate
grouping by support size. Enlarging the trial space increases the
variational bound; deeper returns can therefore raise these coefficients.

### A third layer and the return-probability interpretation

The [next-layer calculation](../tools/fiber_source_deeper_returns.py)
retains 11,712 normals at $F=32$, with layer sizes
$48,192,1296,10176$. All four sign-holonomy representatives give the same
66-class exact quotient and

$$
\gamma_3=4.651524238902\ldots.
$$

The rational value and full matrices are in the
[third-layer record](../data/fiber-source-deeper-returns.json).
This strictly exceeds $\gamma_2$: the earlier match to a finite-sample
measurement was not an exact endpoint. This new depth has not been
computed at $F=128$ or in a growing-volume limit.

Let $L_d=K_d-48\operatorname{diag}v$ remove the reaction killing while
keeping the Dirichlet exits. In these exact quotients all visible normals
form one equitable class. If $g_d$ is the expected total visible
occupation time before exiting the catalog, starting at a visible normal,
then

$$
a_d=\frac{g_d}{1+48g_d},\qquad \gamma_d=1+48g_d.
$$

Each visible visit lasts mean time $1/16$. Writing $q_d$ for the
probability of returning to the visible set after an elastic departure,
before exiting the catalog, the renewal equation gives

$$
g_d=\frac{1}{16(1-q_d)},\qquad
\gamma_d=1+\frac{3}{1-q_d}.
$$

For example, $q_1=\tfrac12(4/24+4/28)=13/84$. Thus the coefficient
measures repeated elastic visibility, not a fitted reaction strength.
Whether $q_d$ stays bounded below one as the catalog exhausts the integer
orbit remains open. Even establishing that would not by itself justify
interchanging the orbit, prime, and volume limits for the original
finite-field waiting time.

## Why this bounds the original waiting time

Let $H$ be the original elastic generator stopped before the first
reaction, $\lambda$ its reaction hazard, and $\pi_0$ the uniform full-image
reference conditioned on all faces being reflections. In a fixed sign
sector the killed operator is

$$
\mathcal K=-H+\operatorname{diag}\lambda.
$$

For the finite catalog of retained integer normals use trial functions

$$
\psi_\ell=\mathbf1_{\ell\cdot a=0\bmod p}
             -\mathbb E_{\pi_0}\mathbf1_{\ell\cdot a=0\bmod p}.
$$

For sufficiently large primes, distinct catalog normals remain distinct
hyperplanes. Before the full-image conditioning, their centered Gram
matrix is $(p^{-1}-p^{-2})I$: two distinct linear conditions have joint
probability $p^{-2}$. Removing the proper-image connections changes these
fixed-volume moments only at higher order. The original hazard law then
gives

$$
\bar\lambda_0=\frac{48m}{p}+O(p^{-2}),\qquad
b_\ell=\langle\psi_\ell,\lambda\rangle
       =\frac{48}{p}v_\ell+O(p^{-2}),
$$

$$
C_{\ell j}=\langle\psi_\ell,\mathcal K\psi_j\rangle
       =\frac1p(K_d)_{\ell j}+O(p^{-2}).
$$

Elastic shears permute the hyperplanes; transitions beyond the catalog
contribute the Dirichlet diagonal. Killing contributes $48/p$ when the
same visible condition is repeated. Distinct conditions and flat wedges
contribute only at order $p^{-2}$. All remainder constants here depend on
the fixed volume and catalog.

The usual Dirichlet-form variational principle, applied to constants plus
these centered indicators, yields the Schur-complement bound

$$
\mathbb E_{\pi_0}T\geq
\frac1{\bar\lambda_0-b^TC^{-1}b}.
$$

One can first use $s+\mathcal K$ and then let $s\downarrow0$; an infinite
true mean does not invalidate the lower bound. Substitution proves

$$
\boxed{\displaystyle
\liminf_{p\to\infty}\bar\lambda_0\,\mathbb E_{\pi_0}T
\ \geq\ \gamma_d.}
$$

The variational method itself is standard; see
[Aldous and Fill, Dirichlet forms](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch3.S6.html).
The model-specific content is the shear orbit and its coupling to the
original reaction hazard.

## Sign sectors and limits of the conclusion

Compatible all-reflection sign fields differ by $\mathbb Z_2$ cocycles.
Vertex sign frames identify fields within a cohomology class and conjugate
their raw-shift shears by a diagonal sign change. On the torus there are
four classes, represented by neither seam twisted, either seam twisted,
or both. The depth-two calculation covers all four representatives at
both $F=32$ and $F=128$; each gives the same exact quotient. The conditional
mean source rate is also the same, so the bound survives averaging over
sign fields at these volumes.

The previous finite-fiber runs measured slowdown ratios
$4.205\pm0.052$, $4.542\pm0.052$, and $4.639\pm0.052$ at
$(F,p)=(32,257),(128,4099),(512,65537)$ respectively. The depth-two bound
is strikingly close to the last measurement, but the limits differ:
the proof fixes $F$ and takes $p\to\infty$, whereas those runs vary both.
The comparison neither proves equality nor contradicts the smaller
finite-prime measurements. The measured means also have finite cutoffs.

The next mathematical questions are the contribution of the full hidden
orbit, an upper bound on the waiting time, and control uniform in volume
and fiber refinement. Until then, the result is a derived source-memory
mechanism in a classical gauge model on supplied geometry—not an emergent
force, a quantum amplitude, or a molecule.

Apparatus: [elastic covector and exact quotient calculation](../tools/fiber_source_capacity.py).

The [bulk symplectic follow-up](fiber-bulk-symplectic.md) derives a
conserved pairing of two inherited relations and an exact quadratic
growth law for the unfolded elastic dynamics.

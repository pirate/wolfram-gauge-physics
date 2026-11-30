# Bulk elastic geometry: a conserved pairing, but no quadratic energy

The all-reflection elastic words determine a sparse alternating form on
raw shifts, which becomes symplectic after removing vertex translations.
It is the dual-coordinate version of the previously derived
[bulk cycle-intersection form](fiber-constraint-intersection.md), not a
new conserved charge. It also connects to the earlier
[five-face, mod-three identification](triangle-overlap-algebra.md).

Two consequences matter for the physics search:

- The conserved pairing of inherited relations restricts which pairs can
  become simultaneously visible in contact. Charge counts and spatial
  distance alone do not distinguish these elastic sectors. This recovers
  the earlier intersection obstruction in sparse raw-link coordinates.
- This Hamiltonian structure does **not** supply a conserved energy.
  Indeed, no nonzero quadratic form is preserved by every elastic move,
  and a natural gauge-invariant squared mismatch grows exponentially in
  expectation in the unfolded model.

These are statements about the existing classical elastic sector, not
quantum commutators, a force law, or molecular binding. Reactions leave
the all-reflection chart; they are not covered by its conserved pairing.

## Derive the alternating form from the faces

Let $s_e\in\{\pm1\}$ be fixed raw edge signs with product $-1$ around every
triangle. Write $a_e$ for the affine shift of the edge transport. Its raw
orientation is $u\to v$, with $u<v$. A vertex translation changes it by

$$
a\longmapsto a+D_s\beta,\qquad
(D_s\beta)_e=\beta_v-s_e\beta_u.
$$

Within each oriented triangle $t$, choose vertex signs $\gamma_{t,u}$
so that all three transformed edge signs are $-1$:
$\gamma_{t,v}s_e\gamma_{t,u}=-1$. The face condition guarantees existence.
The two choices differ by a common minus sign.

For the three cyclically ordered edges, let $B_t$ have $+1$ on successive
edge pairs and $-1$ on reversed pairs. Define the diagonal local frame
$P_{t,ee}=\gamma_{t,v(e)}$, and assemble

$$
J_s=\sum_t P_t B_t P_t.
$$

The local sign ambiguity cancels. Oppositely oriented faces give
$J_s^T=-J_s$. In the all-minus sign field this is, up to orientation
convention, the familiar signed adjacency matrix of a triangulated
surface. That matrix and its rank theory are established mathematics;
see [Fomin, Shapiro and Thurston, Definition 4.1 and Theorem 14.3](https://arxiv.org/pdf/math/0608367).
The identification here is with the original raw-link shears, not a claim
that the update rules perform cluster mutations.

Let $r_e$ be the primitive flat-quadrilateral normal from the
[source calculation](fiber-source-capacity.md). On the two-triangle patch,
direct substitution gives

$$
(J_s)_{e,\cdot}=\epsilon_e r_e,\qquad \epsilon_e\in\{\pm1\}.
$$

Thus the form is obtained from the actual update words and face incidence;
it has not been selected as an additional physical postulate.

## Its kernel is exactly the vertex gauge freedom

First $J_sD_s=0$. There is also a local converse, valid whenever $2$ is
invertible. On each triangle its three shifts determine unique vertex
potentials solving $a_e=\beta_v-s_e\beta_u$, because the face sign is
$-1$. In a local all-minus frame, the difference between the potentials
assigned to a shared vertex by its two neighboring triangles is, up to
sign, half the flat-quadrilateral mismatch $r_e\cdot a$.

If $J_sa=0$, these potentials agree across adjacent triangles and glue to
a global $\beta$. Conversely a global potential gives zero mismatch.
Finally $D_s\beta=0$ forces $\beta=-\beta$ around any triangle, so $D_s$
is injective. Therefore

$$
\ker J_s=\operatorname{im}D_s,\qquad
\operatorname{rank}J_s=E-V.
$$

On our triangular tori $E=3V$ and $F=2V$, so the translation-reduced space
has dimension $F$. The pairing

$$
\Omega_s([a],[b])=a^T J_s b
$$

is well-defined and nondegenerate there. This is a dimension of internal
connection coordinates, **not** a measured spacetime dimension.

Vertex sign frames transform both the coordinates and $J_s$ by matching
diagonal sign matrices, preserving the pairing. At fixed raw signs the
remaining common sign acts as $[a]\mapsto-[a]$ and also preserves it; the
full residual quotient is not itself a vector space at its fixed point.

For prime $p$, the excluded proper-image all-reflection connections are
precisely $a\in\operatorname{im}D_s$: translating to $a=0$ puts every
transport in the same order-two subgroup. Any larger holonomy subgroup
containing a reflection is all of $D_p$. Hence the proper-image fraction
is $p^{V-E}=p^{-F}$, explaining that factor in the stationary source law.

## Each elastic move is a Hamiltonian shear

The original updates are

$$
S_e^\pm a=a\pm e_e(r_e\cdot a),
$$

where $e_e$ is the edge coordinate vector. Since $(r_e)_e=0$ and
$J_se_e=-\epsilon_e r_e^T$,

$$
(S_e^\pm)^T J_s S_e^\pm=J_s.
$$

Over the real lift, with convention $\iota_{X_h}\Omega=dh$, the quadratic
function $h_e(a)=\epsilon_e(r_e\cdot a)^2/2$ generates
$X_{h_e}=e_e(r_e\cdot a)$. Its time $\pm1$ flows are exactly $S_e^\pm$.
The same shear and form identities hold algebraically over odd finite
fields. No continuous physical time or quantum amplitude follows from
that finite-field identity.

The stochastic process chooses different shears and their inverses at
the original rates. It is not evolution under one common conserved
Hamiltonian $h_e$.

## A two-relation contact selection rule

An inherited flatness covector lies in the row space of $J_s$. Write
$\ell=u^T J_s$ and $m=v^T J_s$, and define

$$
\mathcal I(\ell,m)=u^T J_s v.
$$

Changing either representative by an element of $\ker J_s$ changes
nothing. Under a raw shear $S$, both covectors transform by $S^{-1}$;
their representatives transform by $S$. Thus $\mathcal I$ is conserved
under every common elastic event schedule. Primitive-normal sign choices
can reverse its sign, but not its magnitude or its zero/nonzero status.
For a two-dimensional relation space, being isotropic ($\mathcal I=0$)
is independent of the choice of basis.

Writing $C_s^{\mathrm{int}}$ for the matrix acting on cycle covectors in
the earlier intersection note (it is **not** the raw-shift matrix $J_s$
used here), the exact matrix calculations give

$$
J_s C_s^{\mathrm{int}}J_s=4J_s,\qquad
I_s(\ell,m)=-4\mathcal I(\ell,m).
$$

The second equality follows by substituting $\ell=u^TJ_s$ and
$m=v^TJ_s$. It identifies the normalization and shows that this calculation
does not add an independent invariant. The matrix identity is verified
for all the sign fields and volumes listed below.

For two distinct visible quadrilateral normals,

$$
\mathcal I(r_e,r_f)=\epsilon_e\epsilon_f(J_s)_{ef}.
$$

On these meshes it is nonzero exactly when the two center edges belong
to a common triangle. Therefore, as long as the two-relation space
evolves elastically:

- An isotropic pair cannot reappear as two independent visible
  quadrilateral relations sharing a face.
- A non-isotropic pair cannot reappear as two independent visible
  quadrilateral relations whose center edges share no face.

This applies to any independent visible basis of that inherited plane,
not just to artificially labeled carriers. It does not constrain all
accidental additional flat relations in a finite-field sample.

The existing `contact` preparation has pairing $\pm1$; `near_disjoint`
and `separated` have pairing zero. They are therefore different elastic
sectors, not merely different positions of two otherwise identical
independent particles. Nonzero pairing is **not attraction**: the
relations can spread and remain hidden, so no permanent spatial contact
or bound-state lifetime has been established.

## An exact obstruction to quadratic energy conservation

Suppose a symmetric matrix $A$ defines a quadratic conserved by every
shear. Expanding $(S_e^\pm)^T A S_e^\pm=A$ and subtracting the two signs
gives

$$
(Ae_e)r_e+r_e^T(e_e^T A)=0.
$$

For a nonzero $r_e$ in odd characteristic this forces $Ae_e=0$.
Every edge has such a shear, so $A=0$. Pulling back any quadratic form
on the gauge quotient gives the same conclusion. Thus there is no
nonzero conserved quadratic energy, even an indefinite one, for the
whole elastic move family.

There is a stronger diagnostic in the real or integer unfolded model.
The quantity

$$
Q(a)=\|J_sa\|^2=\sum_e(r_e\cdot a)^2
$$

is gauge-invariant, nonnegative, and zero only on the translation-gauge
kernel. Each column of $J_s$ has four unit-magnitude entries. With rate
two for each sign of each shear, its elastic generator satisfies

$$
H Q(a)=4\sum_e\|J_se_e\|^2(r_e\cdot a)^2=16Q(a),
$$

and consequently

$$
\boxed{\mathbb E_a Q(a_t)=e^{16t}Q(a).}
$$

Likewise the transported integer normal obeys
$H\|\ell\|^2=16\|\ell\|^2$. These moment identities concern expectation,
not a pathwise growth law, a typical Lyapunov exponent, or a proof that
hidden relations never return. Finite-volume Poisson clocks and bounded
linear shear matrices ensure finite moments at finite times.

Modulo $p$, coordinates wrap and this real quadratic law does not hold
globally. Reactions also change the chart. Therefore the result does not
rule out organization in the full model. It does rule out interpreting
this unfolded elastic sector alone as a stable quadratic low-energy
system. Its local Hamiltonian structure cannot substitute for deriving
stabilization from the complete dynamics.

## Calculation record and next mathematical step

The [exact calculation](../tools/fiber_bulk_symplectic.py) covers
$F=32,128,512$, all four sign-holonomy representatives, and one additional
nonconstant sign field at each volume. The form ranks are $32,128,512$;
the gauge-kernel dimensions are $16,64,256$. It checks every pair of
visible normals and transports each of the three two-relation
preparations through 2,048 common elastic slots at each volume.
All pairings are conserved exactly with integer arithmetic.
[Results](../data/fiber-bulk-symplectic.json) retain the preparations and
endpoint norms; these few trajectories are algebraic witnesses, not
statistical estimates of return or binding probabilities.

The earlier intersection calculation already shows that a first reaction
can lower the pairing rank, and that an inverse reaction can restore it.
The remaining stabilization question is quantitative: can the original
mixed-charge excursions counteract the exact elastic mismatch growth,
using a gauge-invariant observable defined across those charts? That
balance must be derived before interpreting any long-lived activity as
a stable low-energy structure.

The [mixed-charge drift calculation](fiber-mixed-mismatch.md) now includes
the original reaction bank at the first-source and known activation
preparations. Their combined one-face/two-face mismatch still has
positive initial drift; this is a snapshot result, not a global
instability theorem for the full process.

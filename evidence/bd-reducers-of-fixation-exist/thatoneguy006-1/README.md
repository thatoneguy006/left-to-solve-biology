# Weighted four-cycle reducers of fixation

The four-cycle with successive edge weights **96, 60, 5, 60** is a reducer of fixation under Birth–death updating and uniform initialization. Put \(S(r)=1+r+r^2+r^3\) and

\[
H(r)=3042+8788r+17229r^2+16155r^3+17229r^4+8788r^5+3042r^6.
\]

Its exact fixation probability is

\[
\Phi_G(r)=\frac{r^3}{S(r)}-\frac{1421r^5(r-1)^2}{2S(r)H(r)}.
\]

Every denominator coefficient is positive. The gap is strictly positive for every positive fitness other than 1. The output interval `[1,1]` records existence. The same calculation classifies the reflection-symmetric family of cycles described below.

## Reflection-symmetric cycles

Normalize the four successive edge weights to \(1,u,v,u\), with \(u,v>0\). These cycles are reducers exactly when there is a \(z>1\) with

\[
u=\frac{z^2-1}{2},\qquad v=\frac{u(z-1)^2}{2z},\qquad
(z-1)+\frac{2}{z-1}>1+\sqrt5.
\]

Rational \(z\) in this region gives rational edge weights. The witness uses \(z=3/2\).

For an oriented replacement, the reproducing vertex contributes its fitness times the edge weight divided by its weighted degree. The common total-fitness denominator cancels from the first-step equations. Multiplying all rates by the product of the two distinct weighted degrees clears their denominators. Reflection preserves all rates and gives eight transient orbits. The program verifies the orbit rates against the labeled transitions and weights the two singleton orbits equally.

Let \(A\) be the resulting transient matrix and \(b\) the column of rates into full fixation. Let \(h\) have coefficient 1 on each singleton orbit and 0 elsewhere. Set \(D=\det A\) and \(E=-\det\left[\begin{smallmatrix} A&b\\h^T&0\end{smallmatrix}\right]\). The first-step equations give \(\Phi_G=E/(2D)\), hence the well-mixed gap is \(G/(2SD)\) with \(G=2r^3D-SE\). The determinant is positive for \(r>0\). The transient system is invertible because a path of positive-rate replacements from every nonempty proper mutant set reaches full fixation. At \(r=0\), ordering by mutant count gives a triangular matrix with a strictly positive loss rate on every diagonal. Continuity then gives the sign on the whole positive axis.

At neutrality the uniform fixation probability is \(1/4\). Indeed, the sum of reciprocal weighted degrees of the mutant vertices, normalized by the sum over all vertices, is harmonic at neutrality by edge-by-edge cancellation. The reducer inequality on both sides of 1 therefore requires a zero derivative of the gap there. The derivative identity checked by the program makes \(G'(1)\) a strictly negative factor times

\[
(v-1)^2\bigl[u^4-2u(2u+1)v-(2u+1)v^2\bigr].
\]

If \(v=1\), all weighted degrees coincide and the probability of moving up versus down by one mutant has ratio \(r\) at every transient state. This gives the well-mixed fixation probability. Otherwise the quadratic in \(v\) has one positive root, given by the parameterization above with \(z=\sqrt{2u+1}\).

On this curve, use the polynomial weights \((4z,2z(z^2-1),(z^2-1)(z-1)^2,2z(z^2-1))\). The second determinant identity gives

\[
G=2^{14}z^{10}(z-1)^9(z+1)^{10}(z^2+1)^9
(r+1)^2 r^5(r-1)^2(z^2-2z-1)^2Q(z),
\]

where \(Q(z)=(z-1)^4-2(z-1)^3-4(z-1)+4\). The squared factor vanishes only at the regular graph within \(z>1\). For \(t=z-1>0\), \(Q(z)/t^2=(t+2/t)^2-2(t+2/t)-4\), which is positive exactly at the stated threshold. The program also verifies the factored denominator on this curve and specializes both identities to the witness.

## Exact checks and error analysis

Run `python3 -I run.py`. The program uses integer Bareiss elimination, checks each division for exactness, and uses rational arithmetic for the witness. The two bordered determinants each contain eight rate factors per term. Before imposing the tangency equation, each rate has weight degree at most two and fitness degree at most one. Thus \(G\) has degree at most 16 in each of \(u,v\) and at most 11 in \(r\). The verifier uses twelve fitness nodes to differentiate at 1 and checks the derivative identity on a 17-by-17 integer grid. After substituting the polynomial weights, each rate has degree at most eight in \(z\), so a 65-by-12 grid verifies the two identities on the tangency curve. The stated factored expressions meet the same degree bounds. These comparisons determine polynomial identities exactly. An additional check on 23 rational fitnesses uses all fourteen labeled transient states and tests the displayed witness formula. There is no floating-point error or sampling assumption in the sign certificate.

This builds on [PR #17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17) for the first submitted weighted witness and [PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) for the four-vertex context and a different symmetric family. The graph here has four edges, compared with five in the diamond of PR #164.

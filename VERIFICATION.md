# Numerical checks for the maximal operator estimates

The [article](paper.pdf) contains the analytic proofs. These files reproduce scalar calculations, finite-dimensional integrals, and tests of the limiting kernels. They use ordinary floating-point arithmetic. The reported errors compare particular inputs with the predicted expressions. They do not bound the operator norm errors uniformly.

## Reproduction

Run the following command in this directory with Python 3.9 or later and assertions enabled. Only the standard library is used.

```console
python checks.py
```

[Recorded output](results.txt) gives the values from one run. The last digits may vary with the mathematical library, particularly after cancellation in log-gamma differences. Failed checks raise an exception. The script reads no external data, writes no files and makes no network requests.

To typeset the article, run the following twice from the directory containing `paper.tex` with Times New Roman, TeX Gyre Termes Math and the TeX packages listed in the preamble installed.

```console
xelatex -halt-on-error paper.tex
```

## Calculations

1. **Angular optimum and the diameter ball, Sections 2 and 4.** The positive root of the stationary equation determines the saddle. Tests include zero displacement, both sides of aperture one, and exponents close to one and two. On a subset we differentiate the exponent numerically and compare the negative Hessian against all three analytic entries. The diameter-ball test uses the beta integral from the integral expression in [Grafakos and Montgomery-Smith, (14)](https://arxiv.org/pdf/math/9412218#page=5) and compares its mass against the leading constant in Theorem 1.1.
2. **Radial exponential, Section 5.** Bisection locates the maximum in the radial integral. The exact gamma density, after removal of the exponential growth factor, is integrated within ten limiting standard deviations of the saddle by the midpoint rule. A second integral compares the Gaussian mixture directly with its completed square at two pairs of arguments for each of twelve choices of exponent and aperture.
3. **Moving spherical density, Theorem 5.2.** The calculation below reconstructs the density before Taylor expansion. It tests the mixed derivative with either sign and at its zero. The normalizing constants are evaluated by the recurrence $k_2=1/\pi$, $k_{d+2}=d k_d/(d-1)$. The drift derivatives use symmetric differences of step $10^{-5}$.
4. **Critical scale, Theorem 6.3.** In the variables of Section 6.4 the exact density is $q_d(Z)Qe^{-ty/p}$ and the proposed limit is $\gamma(y-t/2+h)e^{-ty/p}$. We cancel the common weight and retain the exact Jacobian $Q$. The tests include $t=10^{-6}$, where direct subtraction of two terms near one would lose accuracy.
5. **Cubes, Theorem 8.2.** The small-aperture test uses the exponential input from the proof. We integrate the interval average on its central region and use the exact tails outside. We also test the strict comparison of the ball base with the cubical lower bounds at 10,000 exponents.

## Reconstruction of the moving density

Use the notation of Sections 4 and 5, with $\ell=0$. Fix $(p,b,\delta,T,Y)$ and put

$$
 \beta=\frac{b}{1+T/\sqrt d},\qquad
 w=(w_b+\delta/\sqrt d)(1+T/\sqrt d),\qquad
 u=u_b+\sigma_bY.
$$

Recover $Q=(1+\beta w)^2e^{2u}$ and $z=(1+w^2-Q)/(2w)$. Changing variables from $z$ to $Y$ in the sphere coordinate law gives the normalized density

$$
 k_d(1-z^2)^{(d-3)/2}
 e^{-du/p-d\phi_p(\beta)}\frac{Q\sigma_b}{w}.
$$

The comparison density from Theorem 5.2 is

$$
 A_p(b)e^{-k_b(\delta+\chi_bT)^2/2}
       \gamma(Y-H_b^*\delta-j_bT).
$$

The table gives the absolute relative error of the first expression against the second. These three examples were recomputed in a separate AI-assisted review. The script reproduces the results at the displayed precision.

| $(p,b,\delta,T,Y)$ | $d=10^3$ | $10^4$ | $10^5$ | $10^6$ |
|---|---:|---:|---:|---:|
| $(1.3,.35,.63,.8,-.3)$ | .038460 | .012519 | .003995 | .001267 |
| $(2,1,-.7,-.6,.4)$ | .023412 | .007209 | .002260 | .000713 |
| $(3,1.25,.63,.8,-.3)$ | .022427 | .007349 | .002350 | .000746 |

## Dimension restriction

Lemma 4.3 concerns spheres with center bounded away from zero. Its proof uses $d\ge 2\lceil\max(5/a,2p)\rceil$, with $a=1-1/p$. This is a sufficient threshold for that proof. When a sphere passes through zero, the mass in the angular variable has a divergent integral if $d/p\ge d-1$. The script checks the logarithmic growth of the truncated angular integral for $d=p=2$ at unit aperture.

The comparisons for ball averages in Theorem 4.1 and radial log-concave averages in Theorem 1.2 hold for every positive integer dimension. For bounded dimensions the paper uses enlargement of balls and a negative moment estimate, independently of the spherical estimate. The default range is $1<p<\infty$.

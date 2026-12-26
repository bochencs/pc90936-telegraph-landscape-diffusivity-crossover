# PC-90936 — Diffusivity and Crossover Law for a Walker on Independent Telegraph Sites

Complete solution to OpenPhysics Commons problem **PC-90936** (*Exact finite-renewal-rate diffusion coefficient for 1D hopping on a pure telegraph site-energy landscape*, `#7921`, alternative (2)).

## Main Result

In units of $D_0 = a^2 k_0$ with $q = e^{-2\gamma}$, $A = (1+q)/2$, $b = 4q/(3+q)$, and $d = b/A = D_{\rm q}/D_0$:

1. **Exact slow-flip square-root correction (Part I & Part III)**: For every fixed $0 < q < 1$,
   $$\frac{D_{\rm eff}}{D_0} = d + \sqrt{\frac{d\kappa}{2}}(1-q)^2\left(\frac{4+\sqrt{2}}{(3+q)^2} + \frac{1}{(1+q)^2}\right) + O_q(\kappa^{5/8}).$$
   Proved via coercive Walsh-basis variational equations for the corrector $u$ and invariant-measure perturbation $w$, exact flux identity, linear comparison with controlled $L^2$ residuals, and exact Fourier-integral evaluation showing cancellation of the cross spectrum.
2. **Exact low-temperature crossover law at fixed $s = \kappa/q > 0$ (Part II & Part III)**:
   $$\lim_{q\downarrow 0} \frac{D_{\rm eff}}{q D_0} = \frac{\mathbb{E}_s Y^2}{2\,\mathbb{E}_s \tau}, \qquad \left|\frac{D_{\rm eff}}{q D_0} - \frac{\mathbb{E}_s Y^2}{2\,\mathbb{E}_s \tau}\right| = O_s(q^{1/4}),$$
   where $(Y, \tau)$ is an explicit, strictly positive, finite-moment regenerative cycle in a parameter-free projected walk (gambler's ruin absorption + uniform mixing on low runs) with quantitative truncation bounds.
3. **Independent finite verification (`check.py`, `rings.csv`)**: Verifies idempotence, left/right generator annihilation, and exact rank of the limiting projection across all 2,046 binary strings of lengths 1–10, and checks exact finite-ring martingale quadratic variation across 68 parameter sets in `rings.csv` (max error $4.21 \times 10^{-11}$).

## Verification

```bash
python3 check.py
shasum -a 256 -c SHA256SUMS
```
Requires Python 3 with `numpy` and `scipy`.

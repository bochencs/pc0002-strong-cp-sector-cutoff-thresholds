# PC-000002 — Sharp Adjacent-Cutoff Convergence Criteria and Logarithmic Threshold Separation for Topological-Sector Truncation at Nonzero $\theta$

How many charge sectors reproduce a global Fourier sum and its derivatives? Retain $|q|<m$ and test both $m$ and $m+1$. Moving the edge by one charge distinguishes stable recovery from a cancellation at a single cutoff.

## Result

At fixed $0<\theta<\pi$, write $f$ for the full exponential decay rate and $I$ for the charge rate function. Under the hypotheses in [the proof](PROOF.md), put

$$B_V=V^{-1/2}\exp\{V[f(\theta)-I(m/V)]\}.$$

Relative partition-function recovery and CP-odd response recovery at both adjacent cutoffs are each **equivalent to $B_V\to0$**. Recovering the response and curvature together is **equivalent to $VB_V\to0$**. The oscillatory tail estimates are uniform down to $m/V\to0$.

At an interior crossing $I(x_*)=f(\theta)$ with $t_*=I'(x_*)$, the respective centers are

$$Vx_*-\frac{\log V}{2t_*},\qquad Vx_*+\frac{\log V}{2t_*}.$$

Within the logarithmic window, convergence requires and suffices that the excess over the relevant center tend to positive infinity. The centers are separated by $\log V/t_*$. At the floored crossing the maximum response error decays as $V^{-1/2}$ while the maximum curvature error grows as $V^{1/2}$.

The theorem covers symmetric independent increments (including the dilute instanton gas and binomial law) and Gaussian winding (the free quantum rotor and exact compact 2D $U(1)$ Villain lattice gauge theory by dual spanning-tree unfolding). In the binomial model, fixed $m$ drives the zero-angle susceptibility to zero. Taking $m=\lceil V^{3/4}\rceil$ recovers $\chi(0)=1/2$ but fails the adjacent response test at $\theta=\pi/2$.

The scope is global hard-truncated Fourier sums. Four-dimensional continuum QCD dynamics, the choice between local and global susceptibility prescriptions, and why nature selects $|\bar\theta|\lesssim10^{-10}$ alongside weak CP violation remain open.

## Relation to earlier work

**Janik, Nowak, Papp & Zahed** (arXiv:hep-ph/9901390v3, §III.B, Eqs. (8)–(9) and following discussion) identified the leading extensive transition in the hard-truncated Gaussian topological sum by comparing $N^2/(2\chi_*V)$ with $V\chi_*\theta^2/2$. Here $N=m-1$ and $\chi_*=a$. The refinement is the necessary-and-sufficient adjacent-cutoff theorem, including the zero-density tail estimate and the differentiated logarithmic thresholds.

- Cai, Cohen, Goldbloom-Helzner & McPeak (arXiv:1603.00478v5) studied exponentially sensitive reconstruction from fixed-density energies, including the instanton gas. Here the retained finite-volume coefficients are exact.
- Ai, Cruz, Garbrecht & Tamarit (arXiv:2001.07152v5, supplement S3.3) analyzed regulated sector ratios and order of limits. Benabou, Hook, Manzari, Murayama & Safdi (arXiv:2510.18951v1, doi:10.1103/mvlz-nzpp) examined rotor variance and clustering. Ai, Garbrecht & Tamarit (arXiv:2511.04216v1) and Wen-Yuan Ai (arXiv:2609.00620v1, §13) distinguish local charge correlators from global winding fluctuations.
- Aghaie & Sato (arXiv:2601.18248v2, doi:10.1007/JHEP06(2026)213, §§2–3) analyzed finite Gaussian and Bessel sums for the rotor and pendulum. The moving edge here can scale linearly with volume.
- Bahadur & Ranga Rao (*Ann. Math. Statist.* **31** (1960), 1015–1027, doi:10.1214/aoms/1177705674) and Féray, Méliot & Nikeghbali (arXiv:1304.2934, Thm. 3.4) give precise lattice deviations. The positive-tail factor at fixed positive tilt becomes an oscillatory kernel here, controlled even as the tilt vanishes.
- Janson & Norfolk (arXiv:0903.3866v2, Thm. 2.3) studied logarithmic displacement of binomial section zeros. The upper tail here is exactly $4^{-V}e^{iV\theta}\sum_{k=0}^{V-m}\binom{2V}{k}e^{-ik\theta}$. Morita & Nakamura (arXiv:1505.05985) studied stability of Yang–Lee zeros under fugacity truncation, including a Skellam comparison.
- Gattringer, Göschl & Sulejmanpasic (arXiv:1807.07793) developed a dual Villain formulation with quantized charge in the 2D gauge-Higgs model.

## Offline reproduction

Use Python 3 with SymPy and mpmath installed in the active interpreter (tested with Python 3.13, SymPy 1.14.0 and mpmath 1.3.0). From this directory run:

```sh
python3 -I certify_strong_cp.py
shasum -a 256 -c SHA256SUMS
```

The script writes sorted `results/certificate.json` and prints `ALL CHECKS PASSED`. Exact checks cover symbolic identities, determinants, integer jets through volume 80, threshold examples at 800, the dyadic tail bound and two independent quadratic-field calculations at 64, 256 and 1024.

The numerical branch uses 70 decimal digits and reports 15 significant digits. At each of $V=200,1000,4000$ it evaluates Gaussian winding ($a=0.4$) and Skellam ($\lambda=0.4$) at $\pi/2$, and the binomial law at $\cos\theta=8\sqrt3/9-1$. Reverse sums avoid subtracting nearly equal central sums. Infinite arrays stop at $2V$; Gaussian full derivatives use the principal image. A direct Bessel value checks the backward recurrence at the crossing.

For orders zero through two the certificate records maximum bracket residuals in (1), residuals after division by $B_V$ in (2), and extrema of the adjacent maxima divided by $B_V$ in (3). It compares the center gap with the continuous level gap and reports both rescaled errors at the floored crossing. These are finite diagnostics; [PROOF.md](PROOF.md) establishes the limits.

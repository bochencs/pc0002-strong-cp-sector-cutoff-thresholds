# Sharp adjacent-cutoff convergence criteria and logarithmic threshold separation for topological-sector truncation at nonzero $θ$

## Global sums and observables

Fix $0<θ<π$. Take integer $V\to\infty$, symmetric weights $p_V(q)$ on the integers, and write

$$F=\sum_q p_V(q)e^{iqθ},\qquad T_m=\sum_{|q|<m}p_V(q)e^{iqθ},\qquad m\ge1.$$

The index is the **first omitted** positive charge. Derivatives hold $m,V$ fixed. Define $D(G)=G'/(VG)$ and $C(G)=D(G)'$ wherever $G\ne0$. Thus $D=i\langle Q\rangle_θ/V$ and $-C$ is the free-energy curvature. Negative truncated values are allowed; there is no log branch convention. Consider either family:

1. **Independent increments.** $p_V$ is the law of the sum of $V$ independent copies of a nonconstant symmetric integer variable $X$ with support differences of gcd one. Its moment generating function is finite on an open interval containing $[0,T]$, $T>0$. Set $K(t)=\log E e^{tX}$, $φ(θ)=E e^{iθ X}>0$, $f=-\log φ$, $d=-f'(θ)\ne0$.
2. **Gaussian winding.** $p_V(q)=(2πaV)^{-1/2}\exp[-q^2/(2aV)]$, $a>0$; normalization at zero cancels. Set $K(t)=at^2/2$, $f=aθ^2/2$, $d=-aθ$; any finite $T>0$ works.

Let $x=m/V$ range in $[0,K'(T)]$. Write $K'(t)=x$, $I(x)=tx-K(t)$ and

$$B_V=V^{-1/2}\exp\{V[f(θ)-I(x)]\}.$$

**Theorem.** Along any such sequence, each of the following first three assertions is equivalent to $B_V\to0$:

1. Both $T_m/F$ and $T_{m+1}/F$ tend to one.
2. Both truncated responses $D(T_m),D(T_{m+1})$ are eventually defined and differ from $D(F)$ by $o(1)$.
3. At the **single** cutoff $m$, $T_m/F\to1$ and $D(T_m)-D(F)\to0$, provided $\liminf x>0$ (this additional hypothesis applies only to assertion 3).

Moreover assertion 2 **together with** convergence of both curvatures to $C(F)$ is equivalent to $VB_V\to0$. At fixed nonzero θ the curvature thus has a distinct cutoff requirement. These are stability tests under moving the edge by one charge, not necessity statements for every isolated phase cancellation.

## Proof

All asymptotic errors below are uniform for the indicated densities at this fixed θ. In family 1 exponential integrability permits termwise differentiation, since any fixed power of $|X|$ is bounded by a constant times $e^{ε|X|}$ for any $ε>0$. Under tilting by $e^{tX-K(t)}$, $K'$ is the mean and $K''$ the strictly positive variance. Compactness gives a positive minimum variance and bounded third moments, also on a slightly enlarged interval. For Gaussian winding the quadratic $K$ is the continuous normal cumulant, with constant second derivative $a$. Thus $t$ exists uniquely, $I'=t$, $I''=1/K''$, and $I(0)=0$. In family 1, $F=φ^V=e^{-Vf}$ exactly. Modulus one for $E e^{iuX}$ would require all support phases equal (zero complex variance), hence $u\in2π\mathbb Z$ by the gcd assumption. In particular $f>0$.

For family 2 the Fourier identity is

$$F=\sum_{k\in\mathbb Z}\exp[-aV(θ-2πk)^2/2].$$

Indeed integrating the right side over a period against $e^{-iqθ}/(2π)$ unfolds the real Gaussian integral and gives $p_V(q)$. The transform follows by integrating by parts to obtain $g'(q)=-qg(q)/(aV)$, with $g(0)=\sqrt{2π/(aV)}$ before dividing by $2π$ (square the integral and integrate radially). Equality follows since the continuous difference has zero Fourier coefficients: convolution with $|\sum_{j=0}^{n-1}e^{iju}|^2/n$ using normalized circle measure vanishes, while these kernels have integral one and are $O(1/n)$ outside any neighborhood of zero by geometric summation, so converge to the identity by uniform continuity. For fixed interior θ the other images have a strictly positive squared-distance gap growing quadratically at infinity; up to two derivatives add only polynomial factors in $V,|k|$, absorbed in an exponentially small relative error. In both families $F=e^{-Vf}(1+o(1))$, $d_V=D(F)\to d$, $d'_V=O(1)$.

**Edge estimate, including $m/V\to0$.** For $j=0,1,2$ define the one-sided tail

$$S_j=\sum_{q\ge m}p_V(q)e^{iqθ}(iq/V)^j.$$

We show, with additive errors inside the brackets,

$$S_j=\frac{e^{-VI(x)}e^{imθ}}{\sqrt{2π V K''(t)}}\left[\frac{(ix)^j}{1-e^{-t+iθ}}+o(1)\right].\tag{1}$$

Use the slightly larger tilt $s=t+1/V$, so even at the lower boundary all geometric series converge. For family 1 the tilted coefficients $p_V(q)e^{sq-VK(s)}$ are the Fourier coefficients of $H_s(u)=(E_s e^{iuX})^V$ by integration of individual modes. In family 2 they are samples of the normal density with mean $aVs$, variance $aV$ by completing the square. Their Fourier series is

$$H_s(u)=\sum_{k\in\mathbb Z}e^{-aV(u-2πk)^2/2+i aVs(u-2πk)},$$

by the same coefficient computation (the mean need not be integral). Therefore, putting $z=e^{-s+i(θ-u)}$,

$$S_j=e^{VK(s)-sm+imθ}\int_{-π}^{π}H_s(u)e^{-imu}\sum_{n\ge0}z^n[i(x+n/V)]^j\,\frac{du}{2π}.$$

Interchange holds by absolute summability for each $V$. The inner sums for powers $n^0,n^1,n^2$ are $1/(1-z),z/(1-z)^2,z(1+z)/(1-z)^3$ by differentiating the geometric sum. They grow at most polynomially in $V$ since $1-|z|\ge1-e^{-1/V}$. For sufficiently small fixed $|u|≤δ<θ/2$, denominators stay bounded away from zero, so the inner expression is $(ix)^j/(1-e^{-t+iθ})+O(|u|+1/V)$, including $j=0$. Outside this interval $H_s$ is uniformly exponentially small by compactness and the support-phase argument, or the Gaussian image bound. Thus the remote near-pole of the geometric kernel is harmless.

Near zero in family 1 the logarithm of the single tilted characteristic function is $iuK'(s)-u^2K''(s)/2+O(|u|^3)$, by Taylor expansion with uniform third moments and the log series near one. Shrinking $δ$ gives $|H_s(u)|≤e^{-cVu^2}$ for some $c>0$. Family 2 has the same main expression exactly with exponentially small other images. With $u=v/\sqrt V$, the residual linear phase is $iv\sqrt V[K'(s)-x]=O(|v|/\sqrt V)$. On bounded $v$ the remaining integrand thus equals the central geometric factor times $e^{-K''(t)v^2/2}$ up to uniform $o(1)$. The Gaussian bound makes the complement of any large bounded $v$ interval uniformly small after rescaling. Integration gives (1), since $VK(s)-sm=-VI(x)+O(1/V)$. This argument avoids assuming a uniformly summable geometric tail as $t\downarrow0$.

**No simultaneous cancellation.** Write $R_m=1-T_m/F$ and $A_{j,m}=V^{-j}\partial_θ^j R_m$. Reflection gives the full tail derivatives divided by $V^j$ as $2\operatorname{Re}S_j$. Differentiation of $1/F$ gives the multipliers $1,-d_V,d_V^2-d'_V/V$ after scaling. Thus (1) and the product rule give for $h=0,1$,

$$A_{j,m+h}=B_V\left[2\operatorname{Re}\{W(-d+ix)^j(e^{-t+iθ})^h\}+o(1)\right],\quad W=\frac{e^{imθ}}{\sqrt{2π K''(t)}(1-e^{-t+iθ})}.\tag{2}$$

For the shifted edge use $V[I(x+1/V)-I(x)]=t+O(1/V)$ and the slightly enlarged tilt interval. The modulus of $W$ is bounded above and away from zero. For complex $b$, the two real forms $\operatorname{Re}(bW)$ and $\operatorname{Re}(be^{-t+iθ}W)$ on $(\operatorname{Re}W,\operatorname{Im}W)$ have determinant $-e^{-t}\sin θ\,|b|^2$. With $b=(-d+ix)^j$ this stays away from zero. The entries are bounded, so the explicit two-by-two inverse is bounded. Hence for each order there are constants $0<c_j<C_j$ independent of $m,V$ for all large $V$ such that

$$c_jB_V≤\max_{h=0,1}|A_{j,m+h}|≤C_jB_V.\tag{3}$$

This proves assertion 1. The exact identities, suppressing the index, are

$$D(T)-D(F)=-A_1/(1-R),\qquad C(T)-C(F)=-V\left[A_2/(1-R)+A_1^2/(1-R)^2\right].$$

If $B_V\to0$, denominators tend to one, proving sufficiency for response. Conversely the maximum response error when defined is at least $c_1 B_V/(1+C_0B_V)$ by (3), proving necessity. For assertion 3 use the two rows at $h=0$ of orders zero and one, whose real-form determinant is $-x$; convergence forces $R,A_1\to0$ so the same inverse argument applies. For the curvature pair, response convergence first forces $B_V\to0$. After division by $V$ the quadratic term is $O(B_V^2)$ and replacing the linear denominator by one costs $O(B_V^2)$. The maximum curvature error is therefore bounded above and below by positive constants times $VB_V$. This proves the theorem.

The angle is fixed: at zero the odd response vanishes by symmetry and the kernel can approach its pole; at $π$ the adjacent determinant vanishes and Gaussian images tie. At a stationary angle $d=0$ the order-one determinant can degenerate as $x\to0$. The curvature test concerns simultaneous recovery, not curvature in isolation.

## Two logarithmic centers

If $0<f<I(K'(T))$, strict increase gives a unique $x_*>0$ with $I(x_*)=f$. Set $t_*=I'(x_*)>0$. The exact tests are $V(I-f)+\tfrac12\log V\to+\infty$ for response and $V(I-f)-\tfrac12\log V\to+\infty$ for joint curvature. Within $m=Vx_*+O(\log V)$, Taylor's remainder is $O((\log V)^2/V)=o(1)$ after multiplying by $V$. Thus the first omitted charge must exceed the respective centers

$$Vx_*-\frac{\log V}{2t_*},\qquad Vx_*+\frac{\log V}{2t_*}$$

by a quantity tending to positive infinity. A bounded rounding displacement alone at either center does not suffice for the corresponding test. At $m=Vx_*+O(1)$ both responses converge but the maximum curvature error grows on the scale $\sqrt V$. If the root is outside the density range use (3), not this expansion.

The center gap is exactly $\log V/t_*$. The continuous solutions of $B_V=1$ and $VB_V=1$ differ from their respective centers by $O((\log V)^2/V)$ by the mean value theorem. Their gap need not equal the center gap at finite volume. At $m=\lfloor Vx_*\rfloor$, (3) gives adjacent maximum response error of order $V^{-1/2}$ and curvature error of order $V^{1/2}$, with potentially oscillating prefactors.

## Realizations

**Compact 2D $U(1)$ Villain theory and free rotor.** On a periodic rectangular 2D square lattice with both lengths at least two, use independent Haar U(1) links, oriented plaquette angles $α_p$ modulo $2π$, and sum over integers $n_p$ with plaquette weights

$$\exp[-β(α_p+2πn_p)^2/2+iθ(α_p+2πn_p)/(2π)],\qquad β>0.$$

With all plaquettes oriented consistently their product is one because each link cancels, so $Q=\sum_p(α_p+2πn_p)/(2π)$ is integral. Omit one root plaquette. Choose a dual spanning tree; conditional on non-tree links, change its links to non-root plaquettes, processing leaves first. Each next plaquette contains exactly one as-yet unsolved tree link with exponent ±1. Rotation and inversion preserve Haar measure. Hence these $V-1$ angles are independent uniform and the root is their negative sum modulo $2π$. Unfold the non-root integer sums to real variables $y_p$ with measure $dy_p/(2π)$; for each $Q=q$ the last variable is uniquely $2πq-\sum y_p$. The sector weight up to a common constant is the convolution density at $2πq$ of $V$ centered normals of variance $1/β$ (their transforms multiply), i.e. family 2 with $a=1/(4π^2β)$. This is the Villain choice, not the Wilson action. It gives $x_*=aθ$, $t_*=θ$. The free rotor with winding action $2π^2 J q^2/V$ for inertia $J>0$ has the identical weights with $β=J$. Neither example uses a QCD assumption.

**Dilute instanton gas (Skellam law).** For each cell take the difference of independent Poisson counts of means $λ/2>0$. Summing $e^{-μ}μ^k e^{tk}/k!$ gives $e^{μ(e^t-1)}$, hence $K=λ(\cosh t-1)$, $f=λ(1-\cos θ)$ and $I=x\operatorname{arsinh}(x/λ)-\sqrt{λ^2+x^2}+λ$. This is an exact probability law, not a proof of dilute-gas dominance in QCD.

**Binomial law and zero-angle susceptibility.** Let $X$ have probabilities $(1,2,1)/4$ at $(-1,0,1)$. The generating polynomial gives $p_V(q)=4^{-V}\binom{2V}{V+q}$, $φ=\cos^2(θ/2)$, $K=2\log\cosh(t/2)$ and $I=(1+x)\log(1+x)+(1-x)\log(1-x)$ by solving $x=\tanh(t/2)$. At $θ=π/2$, $f=\log 2$, $d=-1$, $C(F)=-1$, and $3/4<x_*<4/5$ (raise $e^I$ to the denominator power; checked in the script). At zero the susceptibility $χ(0)=-C(F)|_{θ=0}$ is $1/2$. For $m=\lceil V^{3/4}\rceil$, the excluded probability is at most $V/(2m^2)$ by the second moment, and the omitted second moment divided by $V$ is at most $E Q^4/(Vm^2)=O(V/m^2)$ since expansion and independence give $E Q^4=V/2+3V(V-1)/4$. Here $I(m/V)\to 0<\log 2$. Thus the conditioned variance per volume converges correctly for both cutoffs, while (3) excludes adjacent response recovery at $π/2$. In contrast, for fixed $m$ the conditioned variance per volume is at most $(m-1)^2/V$ and tends to zero. For every $m=o(V)$, $B_V$ grows exponentially at this angle, so adjacent response recovery fails. This separates three limits without any appeal to numerical extrapolation.
## Exact finite checks

At $θ=π/2$ the binomial sum multiplied by $4^V$ has full value and first two derivatives $2^V(1,-V,V(V-1))$. Adding charge pair $±q$ of combined integer weight $w$ changes them by $(u,v,-q^2u)$ with $u^2+(v/q)^2=w^2$. At $V=1$, retaining only zero matches the value but misses the derivative. At $V=2$, retaining $|q|≤1$ gives $6-8<0$ at $π$ before normalization.

For the interior crossing $x_*=1/2$, $e^{2I}=27/16$, $t_*=\log 3$ and $c=\cos θ=8\sqrt3/9-1$. Both $\cos(qθ)$ and $\sin(qθ)/\sin θ$ obey $u_{q+1}=2cu_q-u_{q-1}$ in $\mathbb Q(\sqrt3)$. The first derivative is stored divided by $\sin θ$, so its square must be multiplied by $1-c^2$. The full response and curvature are $-\sin θ/(1+c)$ and $-1/(1+c)$. A second calculation multiplies powers of $9c+i\sqrt{81-(9c)^2}$ using integer pairs and clears denominators. Opposite-sign rational and radical parts are compared by squaring magnitudes. At $V=64,256,1024$, $m=V/2$, both $V\max_h|\Delta D|^2$ and $\max_h|\Delta C|^2/V$ lie strictly between $1/1000$ and $100$.

For the dyadic Gaussian, let $u_q=q^j2^{-q^2}$, $0≤j≤2$. For $q≥m≥1$,

$$\frac{u_{q+1}}{u_q}=(1+1/q)^j2^{-2q-1}≤4\,2^{-2m-1}=r_m≤1/2.$$

Iteration and geometric summation give $\sum_{q≥m}u_q≤u_m/(1-r_m)$. The symbolic check expands $4q^j-(q+1)^j$ in $q-1$ with nonnegative coefficients.

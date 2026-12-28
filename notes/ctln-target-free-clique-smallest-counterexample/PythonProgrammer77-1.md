# A stronger upper bound on stability thresholds in threshold-linear networks

This note addresses the asymptotic question in [Liu, Section 5](https://arxiv.org/pdf/2612.00072#page=11) connected to the [CTLN problem](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample). It supplies no new graph for either finite test in the brief. The asymptotic order remains open.

Take a common drive $\theta>0$ and dynamics $\dot x=-x+[Wx+\theta\mathbf1]_+$ with componentwise positive part. The diagonal of $W$ vanishes. Off diagonal $W_{ij}=-1+\varepsilon$ on edges $j\to i$ and $-1-\delta$ otherwise, with $\delta>0$ and $0<\varepsilon<\delta/(1+\delta)$. Full support means $x_i>0$ for all $i$. Liu takes the supremum of admissible $q$ for such stable nonclique examples with global nondegeneracy, assigning one to an empty class.

**Theorem.** On a loopless nonclique with exactly $n$ vertices, a linearly stable full-support equilibrium of a combinatorial threshold-linear network with legal parameters must satisfy, for all sufficiently large $n$,

$$
q=\frac{\delta(1-\varepsilon)}{\varepsilon}
< \frac{n}{(\log\log n)^{1/8}}.
$$

Consequently Liu's $q^*(n)$ is $O(n/(\log\log n)^{1/8})$. Global nondegeneracy is unnecessary. There is no uniformity assumption on equilibrium activity. All logs are natural.

[PR 1259](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1259) proposes an order-$\sqrt n$ lower bound and a matching upper bound under equal activity. The unrestricted upper estimate in [retiredrats, PR 1366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1366) is $O(n/\log\log\log n)$. I use that proof's reduction, Schur basis, integral coefficient pairs and final derivative argument. I give details throughout. The main changes are a dyadic estimate for cross terms between degree bands and a local comparison between coefficient pairs. In the latter step, positivity after shifting upgrades the local comparison to one across the whole tail. Using a global height estimate at the outset would lose the improvement.

## 1. Parameters and spectrum

Assume counterexamples for arbitrarily large $n$. Put $s=\log\log n$, $\kappa=s^{-1/8}$, so $q\ge n\kappa$. Write $N_{ij}=1$ if $i\ne j$ and $j\to i$ is missing and zero otherwise. Let $m$ count its ones and $J$ be all ones. Define

$$
h=\frac{\varepsilon}{\varepsilon+\delta},\quad
c=\frac{1-\varepsilon}{\varepsilon+\delta},\quad A=N+cJ.
$$

Since $I-W=(\varepsilon+\delta)(hI+A)$, all eigenvalues of $A$ have real parts greater than $-h$. We have $q=(1/h-1)c/(c+h)$ and $h<(n\kappa)^{-1}$. The fixed point yields $(N+hI)x=b\mathbf1$ for some $x>0$ and $b>0$. A nonempty column $j$ implies $x_j<b$, so row $j$ cannot be empty. Starting with a one and following rows to columns therefore finds a cycle. In particular $\rho(N)\ge1$.

Write the Perron root of $A$ as $\lambda=nc+D\ge1$, and let $\mu_1,\ldots,\mu_p$ be all other nonzero eigenvalues with multiplicity. By strict Perron comparison $D>0$. Rank and trace give $p\le m$, $\sum\mu_i=-D$, $D<ph$. For a Perron vector $u$ of sum $n$, each $u_i\ge nc/\lambda$. Thus $nD=\mathbf1^T Nu\ge mnc/\lambda$. Using $p<n$ gives

$$
p>D/h\ge\frac{mc}{h(nc+D)}>\frac{mq}{n}\ge\kappa m,
\qquad m<n/\kappa. \tag{1}
$$

Also $D\ge1/(2n)$, since if $D<1/2$ then $nc/\lambda>1/2$.

Set $S=\sum |\mu_i|$. We first record a sparse estimate. For $R$ the largest column sum of $N$, multiplying $\lambda u=nc\mathbf1+Nu$ by $\mathbf1^TN$ gives $c(nD-m)\le D(R-D)$. The sum of the absolute real parts of the $\mu_i$ is at most $2ph$. Using $\operatorname{tr}A^2=n^2 c^2+2cm+\operatorname{tr}N^2$ gives

$$
\sum |\mu_i|^2\le 8p^2h^2+2DR,\qquad S/m\le \sqrt{8mh^2+2mh}. \tag{2}
$$

In particular $S/m\le n^{-1/5}$ eventually if $m<\sqrt n$.

## 2. A spectral estimate by summing over bands

We prove for $m\ge\sqrt n$

$$
S/m=O\big(\sqrt{(\log s)/s}\big). \tag{3}
$$

Use the orthogonal projection $P$ off $u$. Then $B=PAP$ has the spectrum of $A$ with $\lambda$ replaced by zero, by placing the Perron line first. The difference $B-N$ has rank at most three and Frobenius norm at most $3\sqrt m$. Indeed $PNP-N$ is the sum of two rank-one corrections of norm at most $\sqrt m$ each. The eigenvector equation projected off the constants bounds the sine of the angle to the constants by $\sqrt m/\lambda$, so $\|cPJP\|_F\le nc\min(1,m/\lambda^2)\le\sqrt m$.

Fix a unitary basis making $B$ upper triangular. In this basis denote the Hermitian and skew-Hermitian parts of $X$ by $H_X,K_X$, the diagonal by $D_0X$, and the off-diagonal part by $X^\circ$. Use the real Frobenius inner product. Write $\mathcal S$ for the strictly upper part minus the strictly lower part. Thus $K_B^\circ=\mathcal S H_B$. The map $\mathcal S$ is self-adjoint for that inner product and bounded by $2\sqrt2$ in Schatten 4-norm. For the latter, if $C$ is the strictly upper part of $X$, then $C^*C$ agrees with $C^*X$ on and above the diagonal. Hence $\|C\|_4^4\le2\|C^*X\|_F^2\le2\|C\|_4^2\|X\|_4^2$, and likewise below the diagonal. We also use

$$
|\langle L,E\rangle|\le r^{1/4}\|L\|_4\|E\|_F
\quad(\operatorname{rank}E\le r),
$$

by projecting $L$ onto the column space of $E$ and applying Cauchy–Schwarz to $LL^*$ and the projection.

In the vertex basis classify each one of $N$ by the larger of the two endpoint degrees, counting row plus column sums. Let $a_1=s$, $a_{i+1}=a_i^8$, $1\le i\le t=\lfloor s/(3\log8)\rfloor$. Then $a_{t+1}\le n^{1/100}$ eventually. Let $X_0$ retain entries of class at most $s$ and $X_i$ those in $(a_i,a_{i+1}]$. The $X_i$ are orthogonal for the Frobenius inner product in every unitary basis. For each $i\ge1$ put $L_i=\sum_{j<i}X_j$ and $E_i=B-L_i-X_i$. We have

$$
\|L_i\|_{op}\le a_i,\quad \|L_i\|_F\le\sqrt m,\quad
\|E_i\|_F\le4\sqrt m,\quad
\operatorname{rank}E_i\le r_i=3+4m/a_i^8.
$$

The first bound uses both maximum sums. The last follows by covering the entries of higher class with the rows and columns of at most $2m/a_i^8$ vertices.

For fixed $i$ abbreviate $L=L_i$, $Y=X_i$, $E=E_i$, $U=\mathcal S H_L+K_L^\circ$. The following two forms are real bilinear and bounded in absolute value by an absolute constant times the product of Frobenius norms.

$$
F_1(L,Y)=\langle D_0 H_L,H_Y\rangle,\qquad
F_2(L,Y)=\langle U,K_Y^\circ-\mathcal S H_Y\rangle.
$$

For $E$ in the second slot, both forms are bounded by $C m^{3/4}a_i^{1/2}r_i^{1/4}$. Indeed transfer $\mathcal S$ to $U$ in the second term of $F_2$, use that $U$ has zero diagonal, and apply the rank estimate to each part of $E$ of rank at most $2r_i$. Every first-slot test matrix has fourth norm $O(a_i^{1/2}m^{1/4})$ by the preceding bounds, including the diagonal projection by its operator and Frobenius bounds.

Now $\|D_0 H_L\|_F^2=\langle D_0H_L,H_B\rangle-F_1(L,Y)-F_1(L,E)$, where the first term is at most $2a_i ph$. Also

$$
\|H_L^\circ\|_F^2-\|K_L^\circ\|_F^2
=\langle U,\mathcal S H_L-K_L^\circ\rangle
=F_2(L,Y)+F_2(L,E).
$$

Since $\|H_L\|_F^2-\|K_L\|_F^2=\operatorname{tr}L^2\ge0$ by entrywise nonnegativity in the vertex basis, we get

$$
\|D_0 K_L\|_F^2
\le2a_i ph+\sum_{b=1}^2 |F_b(L_i,X_i)|+C m^{3/4}a_i^{1/2}r_i^{1/4}. \tag{4}
$$

For either fixed form $F$, choose signs $\eta_i$ making $\eta_i F(L_i,X_i)$ nonnegative. Pad the sequence of blocks with zeros to a power of two. In the binary subdivision each ordered pair $j<i$ occurs exactly once with $j$ in a left half and $i$ in its sibling right half. The sum over this rectangle is $F(\sum_{j\in left} X_j,\sum_{i\in right}\eta_i X_i)$. By orthogonality and the bilinear bound its absolute value is at most a constant times the sum of squared norms in that interval. Each level therefore costs $O(m)$, giving $\sum_i |F(L_i,X_i)|=O(m\log(t+1))$.

Choose one $i$ for which the two absolute cross terms plus $\|X_i\|_F^2$ sum to $O(m\log s/s)$ by averaging. The first and last terms of (4) divided by $m$ are $O(a_i h)$ and $O(a_i^{1/2}m^{-1/4}+a_i^{-3/2})$. Thus $\|D_0K_L\|_F+\|X_i\|_F=O(\sqrt{m\log s/s})$. On the $p$ diagonal positions for the $\mu_i$, these two terms contribute at most $\sqrt p$ times this bound to the absolute imaginary-part sum. The term from $E$ costs at most the sum of its singular values, bounded by $\sqrt{r_i}\|E\|_F$. Adding $2ph$ proves (3).

## 3. Height bounds and local proportionality

Keep the $p+1$ nonzero eigenvalues. Use

$$
\det(I-zA)=(1-\lambda z)\prod_{i=1}^p(1-\mu_i z)
=\sum_{j=0}^{p+1} b_j z^j,\qquad b_j=v_j+c w_j.
$$

Rank one and multilinearity give integers $v_j,w_j$ by expanding each principal minor. In particular $v_j$ is the corresponding coefficient for $N$. For $1\le j\le m+1$ let $H_j=\max(1,|v_j|,|w_j|)$. We have

$$
\log H_j\le \log n+\tfrac32 j\log(Cm/j)+O(\log(j+1)). \tag{5}
$$

Indeed at most $m$ rows of $N$ are nonzero. For $v_j$ choose $j$ of them. By Hadamard and the arithmetic-geometric mean their determinant is bounded by $(m/j)^{j/2}$. For $w_j$ choose the row of ones in at most $n$ ways, then $j-1$ other rows, and bound the determinant by $\sqrt j\,(m/(j-1))^{(j-1)/2}$, using one for the empty product. The binomial bound $\binom{m}{r}\le(em/r)^r$ gives (5), also when $v_{m+1}=0$.

We can restrict to $n\le e^{10m}$. Otherwise (2) gives $S=o(1)$, $D=o(1)$. Let $i$ be maximal with $v_i\ne0$. The Perron root of $N$ and zero trace imply $2\le i\le m$. We have $w_{i+1}=-nv_i+O(e^{4m})$ with an error $o(n)$, also for bounded $m$. Indeed each isolated index chosen as the ones row contributes $-v_i$ upon expanding in its column. There are at most $2m$ other choices. Each is bounded in absolute value by $\sqrt{i+1}\prod_r(1+\sqrt{d_r})\le\sqrt{i+1}\,2^m$ using the row sums $d_r$ of $N$, and $|v_i|\le2^m$. Thus $|b_{i+1}|/\lambda\ge cn/(2\lambda)\ge1/4$ eventually. But this ratio is bounded above by $S^i/i!+S^{i+1}/(i+1)!$ by the product formula, a contradiction.

Put $L=\lceil\kappa m/10^6\rceil$. Then $L\to\infty$ and $p\ge 10^6(L-1)$. Fix any integer $L\le k\le p+1$. The estimates below are uniform in $k$. Write $M_j=|b_j|/\lambda$. For $0.58k\le j\le k$ we have

$$
M_j\le S^j/j!+S^{j-1}/(j-1)!.
$$

When $m\ge\sqrt n$, this and (3), (5) imply

$$
 M_j\le s^{(-3/8+o(1))j},\qquad
 H_j\le s^{(3/16+o(1))j}. \tag{6}
$$

Indeed $m/j=O(s^{1/8})$, $S/j=O(s^{-3/8}\sqrt{\log s})$, and $\log n=o(k)$. When $m<\sqrt n$, (2) gives instead $M_j\le n^{-j/6}$ eventually, and (5) gives $H_j\le n\,s^{(3/16+o(1))j}$.

For all $i$ in $[0.58k,0.62k]$,

$$
v_i w_k-v_k w_i=0. \tag{7}
$$

Indeed its absolute value is at most
$$(n+\sqrt m)(M_iH_k+M_kH_i).$$
For $c\le1$ substitute $b$ for $v$ and use $\lambda\le nc+\sqrt m$. For $c>1$ substitute $b/c$ for $w$. In the large-$m$ case the bound tends to zero by (6) since $0.58\cdot 3/8>3/16$. In the small-$m$ case the factor $n$ in the heights and the prefactor are absorbed as $k\to\infty$. Integrality proves (7).

If $M_k>0$, choose a nonzero coordinate of $(v_k,w_k)$. It has magnitude at least one. Proportionality yields $M_i\le H_i M_k$ throughout this window, including zero pairs.

## 4. Upgrading the estimate by positivity

We prove

$$
M_k\le n^{-k/100}\quad(L\le k\le p+1). \tag{8}
$$

Assume $M_k>0$ and write $r=p+1$. Define

$$
\sum_{j=0}^r a_j z^j=(1+(\lambda+h)z)\prod_{i=1}^p (1+(\mu_i+h)z),\qquad A_j=a_j/\lambda .
$$

All factors grouped into real singletons and conjugate pairs have positive coefficients by stability. Applying the binomial shift in both directions gives

$$
A_i\le\sum_{u\le i}\binom{r-u}{i-u}h^{i-u} M_u,
\qquad M_k\le\sum_{j\le k}\binom{r-j}{k-j}h^{k-j} A_j. \tag{9}
$$

Both total sums $\sum M_j$ and $\sum A_j$ are at most $3\exp(S+rh)=\exp(o(k))$ by $\lambda\ge1$, $S=o(k)$ and $r/k=O(1/\kappa)$. Whenever an index gap $d$ in (9) is at least $0.02k$, the multiplier is at most $(erh/d)^d\le n^{(-1+o(1))d}$. The part with $j<0.98k$ in the second inequality is at most $n^{-0.018k}$ eventually.

Let $I=\{\lfloor0.61k\rfloor,\lfloor0.61k\rfloor+1\}$. For $i\in I$, the terms with $u<0.58k$ in the first inequality likewise contribute at most $n^{-0.018k}$. The remaining indices are in the window (7), so

$$
 A_i\le n^{-0.018k}+\exp(rh)M_k
 \max_{0.58k\le u\le0.62k}H_u. \tag{10}
$$

For $0.98k\le j\le k$, positivity implies

$$
 A_j\le\sum_{i\in I} A_i\frac{(S+ph)^{j-i}}{(j-i)!}. \tag{11}
$$

To see this, each term of degree $j$ picks a degree from each grouped factor. Put the Perron factor first. Retain the initial groups through the first point at which their selected degrees reach $\lfloor0.61k\rfloor$. This gives an index in $I$ since no degree exceeds two. All remaining positive degrees come from non-Perron groups. Summing over the retained and remaining selections independently overcounts with nonnegative terms. The pair of selections recovers the original degrees by addition. For the remaining part replace each shifted root by its modulus and apply the elementary symmetric sum bound.

In (11) we have $j-i\ge0.36k$ eventually. For large $m$ the factorial ratio is at most $s^{(-3/8+o(1))(j-i)}$. Its product with the maximum height in (10) tends to zero even after multiplication by $2\exp(2rh)$, since

$$
 0.36\cdot 3/8>0.62\cdot 3/16.
$$

For small $m$ the ratio is at most $n^{-(j-i)/6}$ and again absorbs the height and those factors. The sum of multipliers in the second inequality of (9) is at most $\exp(rh)$. Substitution of (10) and (11) therefore bounds $M_k$ by $o(1)M_k+n^{-0.017k}$, proving (8).

## 5. Global comparison and contradiction

We now use the coarse bounds $H_j\le e^{O(m)}$ for all $j\le p+1$ from (5) and $n\le e^{10m}$. Since $L\log n/m\to\infty$, (8) and the same integer determinant argument as for (7) give proportionality for **every** pair of indices at least $L$. Compare with $p+1$ where $b_{p+1}\ne0$. We obtain

$$
 M_j\le e^{O(m)} M_{p+1}\le e^{O(m)}n^{-p/100}\quad (L\le j\le p+1).
$$

Write $G(z)=\prod_{i=1}^p(z-\mu_i)=\sum_{i=0}^p g_i z^{p-i}$. From $b_j=g_j-\lambda g_{j-1}$ with out-of-range indices set to zero, backward substitution gives $|g_i|\le\sum_{j>i}M_j$ since $\lambda\ge1$. Thus $|g_i|\le n^{-p/110}$ for $i\ge L$ eventually, using $p\log n/m\to\infty$.

Take the derivative of order $p-d$ of $G$, made monic, for $d=\lfloor p/1000\rfloor$. By Gauss–Lucas its roots have real parts greater than $-h$. Their sum is $-dD/p$. Its coefficients are $g_i\binom{d}{i}/\binom{p}{i}$ for $0\le i\le d$. Delete all terms with $i\ge L$, leaving a monic polynomial $T$ with at most $L-1$ nonzero roots. On the unit disk the discarded sum has modulus at most $(d+1)n^{-p/110}$.

Choose a radius in $[D/(8p),D/(4p)]$ at distance at least $D/(100pd)$ from every root modulus of $T$. The intervals excluded have total length at most $D/(50p)$. On the resulting circle, within the unit disk,

$$
 |T(z)|\ge (D/(100pd))^d\ge (200n^3)^{-d}>(d+1)n^{-p/110}
$$

eventually. Rouché therefore places at most $L-1$ roots of the normalized derivative outside the circle. Bounding their real parts by stability and the others by the radius gives

$$
\frac{dD}{p}\le\frac{dD}{4p}+(L-1)h
\le\frac{dD}{4p}+\frac D{10^6}
$$

by (1). This contradicts $d\ge p/2000$ for large $n$. This proves the theorem.

I used OpenAI Codex for this mathematical argument, submitted for review. The sources include desk notes #15861 and #21620–#21622, particularly the unrestricted proof in PR 1366. The proposed exponent concerns the growth of the parameter threshold only.

# An upper bound of order n divided by the square root of log log n for CTLN stability thresholds

This is a supplementary result for the asymptotic problem in [Liu, §5](https://arxiv.org/pdf/2612.00072#page=11) associated with [the CTLN question](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample). The two finite checks in the brief have separate submissions. This note concerns large networks.

Take a common drive $\theta>0$ and dynamics $\dot x=-x+[Wx+\theta\mathbf1]_+$ with componentwise positive part. The diagonal of $W$ vanishes. Off diagonal $W_{ij}=-1+\varepsilon$ on edges $j\to i$ and $-1-\delta$ otherwise, with $\delta>0$ and $0<\varepsilon<\delta/(1+\delta)$. Full support means $x_i>0$ for all $i$. Liu considers the supremum $q^*(n)$ of the quantity below over stable full-support nonclique examples on $n$ vertices with global nondegeneracy, assigning one to an empty class.

**Theorem.** On a loopless nonclique with $n$ vertices, any linearly stable full-support equilibrium satisfies

$$
q=\frac{\delta(1-\varepsilon)}{\varepsilon}
=O\left(\frac{n}{\sqrt{\log\log n}}\right).
$$

This holds without any arithmetic condition on the parameters, global nondegeneracy, or equality of the activities. In particular the same upper bound holds for $q^*(n)$. All logs are natural. The exact order is open.

[PR 1259](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1259) proposes a lower bound of order $\sqrt n$ and a matching upper bound for equal activity. I build on the unrestricted argument of [PR 1366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1366), in particular the triangular projection and the final polynomial comparison. This version strengthens my earlier exponent $1/8$. The key changes are to choose two adjacent low-mass bands, estimate a quadratic sum plus a small absolute sum, and compare integer coefficient pairs in two stages. A gap between non-proportional pairs becomes a whole interval of zero coefficients.

## 1. Parameters and spectrum

Suppose the theorem fails. Along a sequence with $n\to\infty$, put $s=\log\log n$ and $\kappa=q/n$, so $\kappa\sqrt s\to\infty$. Write $N_{ij}=1$ if $i\ne j$ and $j\to i$ is missing and zero otherwise. Let $m$ count its ones and $J$ be all ones. Define

$$
h=\frac{\varepsilon}{\varepsilon+\delta},\quad
c=\frac{1-\varepsilon}{\varepsilon+\delta},\quad A=N+cJ.
$$

As $I-W=(\varepsilon+\delta)(hI+A)$, all eigenvalues of $A$ have real parts greater than $-h$. We have $q=(1/h-1)c/(c+h)$ and $h<(n\kappa)^{-1}$. The fixed point yields $(N+hI)x=b\mathbf1$ for some $x>0$ and $b>0$. A nonempty column $j$ implies $x_j<b$, so row $j$ cannot be empty. Starting with a one and following rows to columns therefore finds a cycle. In particular $\rho(N)\ge1$.

Write the Perron root of $A$ as $\lambda=nc+D\ge1$, and let $\mu_1,\ldots,\mu_p$ be all other nonzero eigenvalues with multiplicity. By strict Perron comparison $D>0$. Rank and trace give $p\le m$, $\sum\mu_i=-D$, $D<ph$. For a Perron vector $u$ of sum $n$, each $u_i\ge nc/\lambda$. Thus $nD=\mathbf1^T Nu\ge mnc/\lambda$. Using $p<n$ gives

$$
p>D/h\ge\frac{mc}{h(nc+D)}>\frac{mq}{n}=\kappa m,
\qquad m<n/\kappa. \tag{1}
$$

Also $D\ge1/(2n)$, since if $D<1/2$ then $nc/\lambda>1/2$.

Set $S=\sum |\mu_i|$. We first record a sparse estimate. For $R$ the largest column sum of $N$, multiplying $\lambda u=nc\mathbf1+Nu$ by $\mathbf1^TN$ gives $c(nD-m)\le D(R-D)$. Indeed $\mathbf1^TN^2u\le R nD$. The sum of the absolute real parts of the $\mu_i$ is at most $2ph$. Using $\operatorname{tr}A^2=n^2 c^2+2cm+\operatorname{tr}N^2$ gives

$$
\sum |\mu_i|^2\le 8p^2h^2+2DR,\qquad S/m\le \sqrt{8mh^2+2mh}. \tag{2}
$$


In particular $S/m\le n^{-1/5}$ eventually if $m<\sqrt n$.

## 2. A quadratic estimate with a small remainder

For $m\ge\sqrt n$ we claim a decomposition $\mu_j=y_j+z_j$ satisfying

$$
\sum_j|y_j|^2=O(m/s),\qquad \sum_j|z_j|=O(m/s^2). \tag{3}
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


For $i\ge2$ split $L_i=L_{i-1}+X_{i-1}$. The rank estimate used for $F_b(L_i,E_i)$ applies also to $F_b(L_{i-1},X_i)$, since $X_i$ has rank at most $4m/a_i$. Hence, for $b=1,2$,

$$
|F_b(L_i,X_i)|\le C m a_{i-1}^{-3/2}+C\|X_{i-1}\|_F\|X_i\|_F .
$$

There is an $i$ between 2 and $t$ with $\|X_{i-1}\|_F^2+\|X_i\|_F^2=O(m/s)$, since the sum is at most $2m$ over all these indices. In (4), $a_i ph/m\le a_i h$ and $a_i^{1/2}(r_i/m)^{1/4}=O(a_i^{1/2}m^{-1/4}+a_i^{-3/2})$. This gives $\|D_0K_{L_i}\|_F^2=O(m/s)$.

On the nonzero diagonal entries of the triangular matrix $B$, put the real parts and the diagonal of $K_{L_i+X_i}$ into $y$, and the diagonal of $K_{E_i}$ into $z$. The absolute sum of real parts is at most $2ph$, with $(ph)^2=o(m/s)$ in this range. The full absolute diagonal sum of $E_i$ is bounded by its nuclear norm, at most $\sqrt{r_i}\|E_i\|_F=O(m/s^2)$. This proves (3).

## 3. Coefficient estimates

Set $r=p+1$ and write

$$
\det(I-zA)=(1-\lambda z)\prod_{j=1}^p(1-\mu_j z)
=\sum_{i=0}^r b_i z^i,\qquad
b_i=v_i+cw_i,\qquad M_i=|b_i|/\lambda.
$$

Here $v_i,w_i$ are integers, expanding the principal minors using the rank-one perturbation. Use $v_i,w_i$ also for higher indices in the determinant polynomial with $c$ treated as an indeterminate, even if the actual coefficient is zero. Put $H_i=\max(1,|v_i|,|w_i|)$. For $1\le i\le m+1$,

$$
 H_i\le 2n(Cm/i)^{i/2}. \tag{5}
$$

In fact $|1+z|\le\exp(\Re z+|z|^2/2)$. Apply this to the eigenvalue factors in $\det(I-zT)$ for $T=N$ and $T=N+J/n$. Both have trace at most one and $\|T\|_F\le\sqrt m+1$. Since the sum of squared eigenvalue moduli is at most $\|T\|_F^2$, the modulus on $|z|=R$ is at most $\exp(R+2mR^2)$. Take $R=\sqrt{i/m}$ in Cauchy's estimate for $v_i$ and $v_i+w_i/n$ and subtract. Also $H_i\le n\exp(O(m))$ for every such $i$.

We can restrict to $n\le e^{10m}$. Otherwise (2) gives $S=o(1)$, $D=o(1)$. Let $i$ be maximal with $v_i\ne0$. The Perron root of $N$ and zero trace imply $2\le i\le m$. We have $w_{i+1}=-nv_i+O(e^{4m})$ with an error $o(n)$, also for bounded $m$. Indeed each isolated index chosen as the ones row contributes $-v_i$ upon expanding in its column. There are at most $2m$ other choices. Each is bounded in absolute value by $\sqrt{i+1}\prod_r(1+\sqrt{d_r})\le\sqrt{i+1}\,2^m$ using the row sums $d_r$ of $N$, and $|v_i|\le2^m$. Thus $|b_{i+1}|/\lambda\ge cn/(2\lambda)\ge1/4$ eventually. But this ratio is bounded above by $S^i/i!+S^{i+1}/(i+1)!$ by the product formula, a contradiction.


Put $L=\lceil\kappa m/10^8\rceil$. Now $L\to\infty$, $p>10^8(L-1)$ and $\kappa<1$. We will use the integer bound

$$
|v_i w_j-v_j w_i|\le(n+\sqrt m)(M_iH_j+M_jH_i). \tag{6}
$$

Indeed $\lambda\le nc+\sqrt m$ by the operator norm. For $c\le1$ replace $v$ by $b$ in the determinant. For $c>1$ replace $w$ by $b/c$. When the right side tends to zero, the two pairs are proportional in the sense of vanishing determinant. If $(v_j,w_j)\ne(0,0)$, using a nonzero coordinate of absolute value at least one gives $M_i\le H_i M_j$.

Our intermediate goal in both size ranges is

$$
 M_i\le n^{-p/110}\quad(10L\le i\le r). \tag{7}
$$

If $m<\sqrt n$, $M_j\le S^j/j!+S^{j-1}/(j-1)!$ implies $M_j\le n^{-j/6}$ for all $L\le j\le r$, by (2), $m/j\le10^8/\kappa$ and $L\to\infty$. Since $H_j\le\exp(O(m))$ and $L\log n/m\to\infty$, (6) gives proportionality for all indices at least $L$ up to $r$. Taking $j=r$ with $b_r\ne0$ proves (7).

Suppose henceforth $m\ge\sqrt n$. Define positive coefficients $a_i$ by

$$
 \sum_{i=0}^r a_i z^i=(1+(\lambda+h)z)\prod_{j=1}^p(1+(\mu_j+h)z),\qquad A_i=a_i/\lambda.
$$

All shifted real linear factors and quadratic factors from conjugate pairs have strictly positive coefficients. Let $P_d$ be the degree-$d$ coefficient omitting the Perron factor, without normalization. For a sufficiently large absolute $C_0$ put

$$
 U=\frac{C_0}{\sqrt{\kappa s}},\qquad V=\frac{C_0}{\sqrt\kappa}.
$$

We have $U\to0$, $UV\to0$, and

$$
 H_j\le V^j,\quad M_j\le U^j\quad (L\le j\le r),\qquad
 P_d\le U^d\quad (L\le d\le p). \tag{8}
$$

The first follows from (5) as $\log n=o(L)$. For the others, group the non-Perron factors into real and conjugate factors, either unshifted or shifted. Replace each coefficient of each group by its modulus. At $R>0$ the product is at most

$$
 \exp\left(C\left[(ph+m/s^2)R+(m/s)R^2\right]\right). \tag{9}
$$

To check this, the absolute linear terms sum to at most $3phR$. For a quadratic group with root parameter $\nu=\mu_j$ or $\mu_j+h$, its remaining logarithmic cost is bounded by $\log(1+|\nu|^2R^2)$. This is at most $2(|y_j|+h)^2R^2+2\sqrt2|z_j|R$, by splitting the square and using $\log(1+t^2)\le2t$ for $t\ge0$. Apply (3). For degree $d\ge L-1$, take $R=\sqrt{ds/m}$, so the exponent is $O(d)$, since $d/m\gg1/\sqrt s$ eventually. The coefficient is at most $(C\sqrt{m/(ds)})^d$. For $M_j$ use degrees $j,j-1$ and $\lambda\ge1$, enlarging $C_0$ to absorb the one-step loss uniformly since $L\gg\log s$. This proves (8). Taking $R=1$ gives

$$
 \sum_i(M_i+A_i)+\sum_d P_d\le\exp(O(m)).
$$

## 4. From short comparisons to a long interval

Shifting in both directions and taking absolute values gives

$$
 A_i\le\sum_{u\le i}\binom{r-u}{i-u}h^{i-u}M_u,\qquad
 M_k\le\sum_{j\le k}\binom{r-j}{k-j}h^{k-j} A_j. \tag{10}
$$

In each sum the multipliers total at most $\exp(rh)$ by comparison to $(rh)^d/d!$ for index difference $d$. For $d\ge L/(100\log s)$ each multiplier is at most $n^{-0.9d}$ eventually, since $(erh/d)^d$ bounds it and $r\le m+1$, $h<1/(n\kappa)$. All $\exp(O(m))$ factors below can be absorbed in $n^{o(L/\log s)}$.

For $1\le t<j$ write

$$
 A_j\le A_t P_{j-t}+A_{t+1}P_{j-t-1}. \tag{11}
$$

Indeed each term in the product for $a_j$ selects degrees from the grouped factors. Put the Perron factor first. Keep the initial factors through the first time the selected degree reaches or crosses $t$. This gives degree $t$ or $t+1$. The remaining positive degrees come only from non-Perron factors. Extending each selection by zero degrees, the two selections determine the original one by addition. Summing over all possible pairs of selections thus gives an upper bound by positivity.

Fix $10L\le k\le r$ and suppose $M_k>0$. We show two alternatives.

**Proportional pairs.** If all pairs with $\lceil k/4\rceil\le u\le k$ are proportional to $(v_k,w_k)$, then

$$
 M_k\le n^{-k/100}. \tag{12}
$$

Take $t=\lfloor k/3\rfloor$. For $i=t,t+1$ the terms $u<\lceil k/4\rceil$ in (10) contribute at most $n^{-k/20}$ eventually. In the others, $M_u\le H_u M_k$, hence

$$
 A_i\le n^{-k/20}+e^{rh}V^{0.34k} M_k.
$$

In the second sum in (10), $j<0.95k$ contributes at most $n^{-k/30}$ eventually. For the remaining $j$, (11) applies with both remaining degrees at least $0.60k$. Using (8) and summing the multipliers, the coefficient on $M_k$ on the right is at most $2e^{2rh}V^{0.34k}U^{0.60k}=o(1)$ since $UV\to0$ and $rh=o(k)$. The errors imply (12).

**A gap between pairs.** Otherwise there are two consecutive nonzero pairs in that interval, at $a<b$, with nonvanishing determinant. Indeed proportionality is transitive among nonzero pairs only. Necessarily

$$
 g=b-a> b/\log s\ge k/(4\log s).
$$

If this failed, (6) and (8) would bound the determinant by $2(n+\sqrt m)(U^{1-1/\log s}V)^b=o(1)$, since $U^{-1/\log s}=O(1)$ and $\log n=o(L)$. All pairs strictly between $a$ and $b$ vanish. Set $t=a+\lfloor g/2\rfloor$. In the first sum of (10) for $i=t,t+1$, nonzero terms have $u\le a$. Thus $A_i\le n^{-g/3}$ eventually. In the second sum the part $j< k-g/10$ is at most $n^{-g/15}$. For every other $j$ use (11) and $P_d\le e^{O(m)}$. As $m=o(g\log n)$, this gives $M_k\le n^{-g/20}$.

In both cases $M_k\le n^{-k/(100\log s)}$ for all sufficiently large $n$. Substituting this estimate and $H_j\le e^{O(m)}$ into (6) gives proportionality of **all** pairs with indices between $10L$ and $r$. Now use the proportional case again for $k=r$, since $r/4\ge10L$ and $b_r\ne0$. This gives (12) at the top degree. Comparing each pair to that top pair yields $M_i\le H_i M_r\le n^{-p/110}$ for $10L\le i\le r$, proving (7).

## 5. Contradiction from the derivative

Write $G(z)=\prod_{i=1}^p(z-\mu_i)=\sum_{i=0}^p g_i z^{p-i}$. From $b_j=g_j-\lambda g_{j-1}$ with out-of-range indices set to zero, backward substitution gives $|g_i|\le\sum_{j>i}M_j$ since $\lambda\ge1$. Thus $|g_i|\le n^{-p/120}$ for $i\ge 10L$ eventually, using $p\log n/m\to\infty$.

Take the derivative of order $p-d$ of $G$, made monic, for $d=\lfloor p/1000\rfloor$. By Gauss–Lucas its roots have real parts greater than $-h$. Their sum is $-dD/p$. Its coefficients are $g_i\binom{d}{i}/\binom{p}{i}$ for $0\le i\le d$. Delete all terms with $i\ge 10L$, leaving a monic polynomial $T$ with at most $10L-1$ nonzero roots. On the unit disk the discarded sum has modulus at most $(d+1)n^{-p/120}$.

Choose a radius in $[D/(8p),D/(4p)]$ at distance at least $D/(100pd)$ from every root modulus of $T$. The intervals excluded have total length at most $D/(50p)$. On the resulting circle, within the unit disk,

$$
 |T(z)|\ge (D/(100pd))^d\ge (200n^3)^{-d}>(d+1)n^{-p/120}
$$

eventually. Rouché therefore places at most $10L-1$ roots of the normalized derivative outside the circle. Bounding their real parts by stability and the others by the radius gives

$$
\frac{dD}{p}\le\frac{dD}{4p}+(10L-1)h
\le\frac{dD}{4p}+\frac D{10^6}
$$

by (1) and $10Lh\le D/10^6$ eventually. This contradicts $d\ge p/2000$ for large $n$. This proves the theorem.

I used OpenAI Codex for this mathematical argument, submitted for independent review. Credit to desk notes #15861, #21620–#21622 and the related work referenced above.

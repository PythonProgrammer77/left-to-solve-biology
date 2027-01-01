# Exact forward sampling for six consecutive 19-mers

For the [four-letter forward sampling problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna), the minimum at $(w,k)=(6,19)$ is

$$
\frac{225179981368528}{4^{25}}=\frac{14073748835533}{70368744177664}.
$$

The same selector is optimal for every finite ordered alphabet and every probability law on 25-letter contexts invariant under cyclic shifts. In particular the minimum on independent letters with probabilities $p_a$ is

$$
\frac15+\frac45\sum_a p_a^{25}.
$$

These statements concern this parameter pair.

## Rule

Given a window of 24 letters, write zero at all occurrences of the smallest letter present and one elsewhere. Read this mask as a binary integer, first letter most significant. Return the byte at that index in the table $F$ in the program. Offsets run from zero to five. The function `select(window)` implements the rule, with the ordinary ordering on the input symbols.

The table has $2^{24}$ bytes. Its SHA-256 is `f4f30e52d2d160f29d876200953937fcc36baf3009c4992338b7938a0907ce3a`. Base64 and XZ encode only data. The proof checks the decoded bytes themselves.

## Lower bound on each circle

For any forward rule, consider all 25 cuts of a circular word. At cut $i$ let $y_i$ be the selected offset on the 24 letters beginning there. The advances $1+y_{i+1}-y_i$ are integers between zero and six. A cut is charged exactly when the advance is positive. The sum of advances is 25, so there must be at least five charged cuts. A constant circle has 25 charges, as every window is identical.

This is the rotation argument of [Kille, Groot Koerkamp, McAdams, Liu and Treangen](https://doi.org/10.1093/bioinformatics/btae736). The useful feature of this pair is that a nonconstant circle can have least period 5 or 25, and **both require five charges over all 25 cuts**. In the first case the five repeats of a period must each have at least one. In the second the single period needs five.

## Exhaustive binary check

Treat $F$ temporarily as a selector on raw bit windows. For every 25-bit integer $x$, the program verifies

$$
1+F[x\bmod 2^{24}]-F[\lfloor x/2\rfloor]\ge0.
$$

Over all $2^{25}$ integers, exactly 6,710,888 of these advances are positive. For a rotation orbit of size $d$, each of its words occurs $25/d$ times among the 25 cuts. Hence a nonconstant orbit contributes at least $d/5$ charges to the count over distinct words. The two constant words contribute one each. The verified count equals

$$
2+(2^{25}-2)/5=6{,}710{,}888.
$$

Every orbit therefore meets its lower bound. Equivalently every nonconstant binary circle pays exactly five times over 25 cuts.

## Lifting to arbitrary letters

Mark the positions of the global minimum of a 25-letter circle with zero, all others with one. If that minimum occurs at least twice then every window sees it. The offsets are exactly those of the raw bit table on this circular mask.

If there is a unique minimum, just one window misses it. The preceding window sees the minimum only at its first position and the following window sees it only at its last. Their offsets, checked in the program, are 0 and 5. For any value $v$ returned in the intervening window the two advances are $1+v$ and $6-v$, both positive. Thus the actual rule is forward here as well, and replacing the all-ones window value by the true value changes neither charge indicator.

The actual circle is constant exactly when the global mask is all zero. This proves optimality on each orbit. Under a cyclically invariant law its conditional distribution on an orbit of positive mass is uniform. Averaging gives $1/5$ plus $4/5$ times the probability of a constant context. In the uniform four-letter case the charge count is also the necklace sum

$$
4+\frac{4^5-4}{5}+5\frac{4^{25}-4^5}{25}.
$$

## Direct recount and reproduction

Run `python3 -I run.py` with assertions enabled. Only the standard library is required. The program counts charged bit strings by Hamming weight. For $i<25$ a mask with $i$ ones arises from exactly $\sum_{b=0}^3 b^i$ four-letter contexts, since the chosen minimum has $b$ letters strictly above it. This includes $0^0=1$. The all-ones mask is impossible as a global mask. The lift proves that the multiplicity applies separately to the charge indicator at the initial cut. Thus the weighted sum exhausts the four-letter contexts without iterating through $4^{25}$ strings. All counts and endpoints are exact.

I also checked the raw table separately using NumPy, grouping by the 24-bit prefix and considering its two possible extensions. It gave the same binary and four-letter counts and zero forward violations.

## Finding the table and credit

The initial binary preferences use a C++ specialization of [bjquinn's prefix-cover and return-order ideas](https://github.com/bjquinn/left-to-solve-biology/blob/5844d4738cd9e0905bc86d82d96616606e94a27e/downloads/research-notes.zip). I adapted the cyclic search in [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), [#1173](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1173) and [#1561](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1561). See also the minimum masks in [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), and the width-eight comparison in [#1562](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1562).

For each full orbit a dynamic program tracked the starting offset, current offset and number of charges. For period five I used repeated offset lists with one charge per period. Copies of a window in different circles were penalized for disagreement. I restarted from the best assignments, perturbed the neighboring choices and temporarily biased the residual conflicts toward shared labels. A separate local SAT search was inconclusive. Only the final table enters the proof. No optimizer, search trace or floating-point tolerance is needed for verification.

Prepared for PythonProgrammer77 with OpenAI Codex, gpt-6.3-astra.

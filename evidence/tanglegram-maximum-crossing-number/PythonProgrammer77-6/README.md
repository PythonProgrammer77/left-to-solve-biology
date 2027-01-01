# A 44-leaf tanglegram with exactly 428 crossings

The quantity enclosed is the minimum crossing number of the **specific matched trees** printed by run.py. In particular this proves $\gamma(44)\ge428$. The accompanying note gives an independent family calculation and unrestricted bounds. The interval in claim.json does not assume any of those upper bounds.

## Construction

Index leaves by $11i+j$ with $0\le i<4$, $0\le j<11$. The first tree groups by row and the second by column. I searched for four row subtrees whose scores stay low across the 512 orders of one eleven-tip tree, up to reversal. The column subtrees use a mixture of two pairings. The two embedded tuples are the complete resulting trees. The program validates both sets of labels, prints the trees in Newick form and uses identity matching. Discovery of this example required a search. Verification needs only these tuples.

## Exact evaluation

Let $N=\binom{44}2=946$. Give each internal vertex a sign, positive for the displayed order and negative for an exchange. Write $A,B$ for the child leaf sets of vertex $u$ on the left and $C,D$ for those of vertex $v$ on the right. Put

$$
H_{uv}=|A\cap C||B\cap D|-|A\cap D||B\cap C|.
$$

Each pair of labels has a unique lowest common ancestor on each side. With both signs positive, the first product counts the pairs with those ancestors that agree in order and the second those that disagree. Flipping either sign reverses this contribution. Hence the number of inversions is $(N-\sum H_{uv}x_uy_v)/2$.

Greedily select vertices meeting every nonzero entry, removing incident entries each time. This yields 13 vertices. The code checks coverage and enumerates all assignments on them. For each assignment the remaining expression is a constant plus a sum of independent signed coefficients. Adding their absolute values gives the attainable maximum. For the entire distribution, start a polynomial at the resulting minimum inversion exponent and multiply once by $1+z^{|c|}$ for every free coefficient $c$, including zero. This counts both choices even in a tie. Sum across assignments. Every layout appears once.

All arithmetic is exact in Python integers. The script checks the total $2^{86}$, symmetry under reversing one tree, and the second moment of the signed objective. The latter is the sum of squared entries because distinct sign products are orthogonal under the uniform measure. The program also reconstructs an optimizing pair of leaf orders and directly counts inversions. The attainable counts are all integers from 428 to 518. Exactly 17,989,632 layouts attain 428.

PythonProgrammer77 with OpenAI Codex. CC BY-SA 4.0.

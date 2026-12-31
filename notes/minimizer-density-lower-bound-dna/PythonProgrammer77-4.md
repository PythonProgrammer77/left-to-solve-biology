# An obstruction to binary projections in optimal forward sampling

For [the forward sampling problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna), consider

$$
p=3j+2,\qquad w=5j+3,\qquad k=2w+1,\qquad n=w+k=5p=3w+1,\qquad j\ge0.
$$

Group letters into two nonempty classes, at least one of which contains two different letters. Call a visible string of length $n-1$ **near periodic** if its group bits differ in exactly one position from a word of period dividing $p$. A period here means equality at indices differing by $p$ whenever both are present. The matching periodic template is unique, since two templates differ at four or more visible sites.

**Theorem.** No forward selector attaining the necklace bound can use just the group bits on near-periodic windows. On every other window the selector may use the full letters without restriction.

In particular, this rules out the proposed two-plane extension for $(w,k)=(8,17)$ in [#1562](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1562) and settles the associated binary pinning question negatively. It also rules out a selector that uses only the positions of the minimum on these windows. For the latter conclusion, group the least alphabet symbol against all the rest. A near-periodic window contains both group bits and therefore contains the least symbol.

For four letters at $(8,17)$ there is a quantitative tradeoff. Let $E$ be the number of charged length-25 words above the necklace bound $B=180{,}143{,}985{,}094{,}864$. Let $M$ count the near-periodic length-24 words where the selector differs from any fixed predictor on the group bits. The predictor need not be forward. In particular one may use the best predictor, taking a most frequent output separately on each visible bit string.

| Group sizes | Necessary inequality | Minimum excess forced if $M=0$ | Disagreements forced if $E=0$ |
|---|---|---:|---:|
| 2 and 2 | $25E+10M\ge536{,}870{,}400$ | 21,474,816 | 53,687,040 |
| 1 and 3 | $25E+15M\ge3{,}544{,}535{,}040$ | 141,781,402 | 236,302,336 |

The explicit selector in #1562 has $M=0$ for its balanced split and $E=40{,}265{,}280$. Thus the minimum excess in the larger balanced class studied here lies between 21,474,816 and 40,265,280. The unrestricted optimum remains open.

## Five equally spaced holes

Index a circle of $n$ letters by residues modulo $n$. Hide position $t$ and write $y_t$ for the selector's offset in the following $n-1$ letters. Each advance

$$
1+y_{t+1}-y_t
$$

lies between zero and $w$ and is positive precisely at a charge. On an orbit of least period $d$, the advances sum to $d$ over $d$ shifts. Thus each orbit pays at least $\lceil d/w\rceil$, the [Kille et al. necklace bound](https://doi.org/10.1093/bioinformatics/btae736). Call an orbit tight if it pays exactly that. A primitive circle (least period $n$) needs four charges.

Consider the five holes $h_i=h_0+ip$ for $i$ modulo five. Write $a_i=y_{h_i}$. The arc of $p$ steps from $h_i$ to $h_{i+1}$ advances by $D_i=p+a_{i+1}-a_i$. On a tight primitive circle,

$$
D_i\ge0,\qquad \sum_i \lceil D_i/w\rceil=4. \tag{1}
$$

The sum is at most four by charging each arc and at least four because $\sum_i D_i=n$. The five $a_i$ must take at least three values. Otherwise one arc must have zero advance to fit the budget. This requires two levels differing by $p$. Each downward change then costs zero, each upward change costs two since $p<w<2p$, and each unchanged level costs one. The number of upward and downward changes agrees, giving total cost five.

## The local obstruction

Fix one residue modulo $p$ and let the $h_i$ be its five positions. In each other residue class prescribe the five letters arbitrarily subject to having the same group bit within that class. At each $h_i$ prescribe two possible letters, one of each group. This gives 32 words by choosing the five bits. Suppose both words with constant choices, the **endpoints**, are primitive. So are all 30 mixed choices. Indeed their bit pattern has just one nonconstant residue class, forcing any period to be a multiple of $p$, and a nonconstant circle of five bits has least period five.

Suppose all 32 words are tight and the predictor is correct at every hole other than the changed site in each of the ten single flips of an endpoint. These are near-periodic windows. We derive a contradiction.

**Single flips.** Fix an endpoint and flip the letter at $h_i$. At this hole the visible word is unchanged from the endpoint, hence the output is $a_i$. The other $n-1$ offsets, read relative to the flip, are identical across the five choices of $i$. Their visible bit strings agree by rotation by multiples of $p$, and the predictor is correct there. Thus at most two values of $a_i$ could make either advance incident to this hole zero. By (1) there is a choice making both positive.

For that choice the sum of the two incident advances is at most $w+1$, and only two further charges are available. Since $n=3w+1$, equality is required. The preceding offset is zero and the following one is $w-1$. Every other advance is zero or $w$. The offsets off the flipped site therefore decrease by one modulo $w$ at each intervening step. This gives the same forced offsets for all five choices, since the common list excludes the flipped site. Explicitly, if the flipped letter occurs at visible index $s$ (zero based), the output is $s\bmod w$. Apply this argument at both endpoints.

**Two adjacent flips.** Start with either background bit and flip the choices at $h_i,h_{i+1}$. At each of those two holes, hiding one flip leaves the visible word of a single flip. The first two offsets in cyclic order from $h_i$ are therefore

$$
(p-1)\bmod w=p-1,\qquad (4p-1)\bmod w=w-p.
$$

Here $4p-1=3w-p$. Write the five offsets as $(p-1,w-p,x,y,z)$. The first, second and fifth arcs have advances $w-p+1$, $2p-w+x$ and $2p-1-z$. All three are positive because $p<w<2p$ and $z\le w-1$. Thus the two middle arcs together can advance by at most $w$. This forces

$$
2p+z-x\le w,\qquad x-z\ge 2p-w>0. \tag{2}
$$

Sum (2) over both backgrounds and all five starts. Every $x$ is a $z$ in the sum. Indeed switch the background and start the adjacent flips at $h_{i+3}$. The two resulting words differ only at $h_{i+2}$, which is the hole for $x$ in the first and for $z$ in the second. This correspondence is a bijection. Hence the left differences sum to zero, a contradiction. This cancellation uses equality of the actual visible letters, so no prediction assumption was made at a double flip.

To obtain the theorem, choose a letter from each group as the alternatives at the five holes. Fill all other sites with one fixed letter from the larger group except at one position outside the five holes, where a second letter of that group occurs exactly once in the whole word. Use the first letter for that group at every hole. Both endpoints are primitive because of the unique letter. Attainment of the necklace bound would make every word tight, contradicting the obstruction.

The double-flip argument also works alone on binary inputs with the indicated single-flip pins. Both constant-choice words may then be periodic. Only the ten adjacent double flips need to be primitive and tight once pins are given. In particular the binary table $G$ requested in the extension criterion of #1562 cannot exist.

## Counting at 25

Fix group sizes $a\le b$. Match each of the $a$ letters injectively to a letter in the other group. For each distinguished residue, choose independently a matched pair at each of its five positions. In each other residue use any five letters of one group. These choices give disjoint sets of 32 indexed words for that distinguished residue. At length 25 a word is imprimitive exactly when every residue class is constant in the actual letters. Thus one endpoint is imprimitive exactly when both are, requiring a constant matched pair and actual constants in every other residue. The number of sets with primitive endpoints per distinguished residue is

$$
K=a^5(a^5+b^5)^4-a(a+b)^4.
$$

Across all five choices of distinguished residue, each of the $5K$ sets needs a primitive word that is not tight or a predictor disagreement at a single flip, away from the flipped site.

* Each primitive orbit with excess contributes at least one to $E$ and has 25 indexed words. Each indexed word belongs to at most five sets. This accounts for at most $125E$ sets.
* Fix a disagreeing visible word. There are 25 choices of hole position. Its group bit is determined by the other positions of that residue, since the single flip is visible. At most $b$ actual letters fit the hole. Each resulting indexed word has a unique nonconstant bit residue, so it belongs to at most one set in this count. This accounts for at most $25bM$ sets.

Consequently $25E+5bM\ge K$. The displayed table follows by rounding up. The baseline is $4+(4^5-4)/5+4(4^{25}-4^5)/25$, using the three possible least periods.

## Reproduction and credit

The proof above is elementary. This optional standard-library check enumerates all five-offset rows for width eight, verifies the cancellation indices and recomputes the counts by grouping the four fixed residues. Run with Python 3 and assertions enabled.

~~~python
from itertools import product
from math import comb
from fractions import Fraction

def ceil(a,b):
    return (a+b-1)//b

# Necessary five-arc constraints at w=8.
def admissible(row):
    ds = [5+b-a for a,b in zip(row,row[1:]+row[:1])]
    return min(ds)>=0 and sum(ceil(d,8) for d in ds)==4

rows = [r for r in product(range(8),repeat=5) if admissible(r)]
assert len(rows)==1550
assert min(len(set(r)) for r in rows)==3
pairs = [r for r in rows if r[:2]==(4,3)]
assert len(pairs)==14 and min(x-z for _,_,x,y,z in pairs)==2

# Compare the visible strings on the two sides of the cancellation.
for a in [0,1]:
    for i in range(5):
        h = [(1-a if (j-i)%5<2 else a) for j in range(5)]
        k = [(a if (j-i-3)%5<2 else 1-a) for j in range(5)]
        assert [j for j in range(5) if h[j]!=k[j]]==[(i+2)%5]
        assert (i+3+4)%5==(i+2)%5

# Count bundles a second way, grouped by the number of fixed columns of each type.
for a,b in [(2,2),(1,3),(1,2)]:
    total = sum(comb(4,j)*(a**5*a**(5*j)*b**(5*(4-j)) -
                            a*a**j*b**(4-j)) for j in range(5))
    assert total == a**5*(a**5+b**5)**4 - a*(a+b)**4
    print(a,b,total,ceil(total,25),ceil(5*total,25*b))

# Necklace bound, with the true least period used on each orbit.
B = 4 + (4**5-4)//5 + 4*((4**25-4**5)//25)
assert B == 180143985094864
print(B, B+21474816, B+141781402)
assert Fraction(B+40265280,4**25)==Fraction(11259001585009,70368744177664)
~~~

This builds on the five-arc test and extension question from [PythonProgrammer77-3](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/90da16ecc230f4a9d4b51011685c2e67f5574b98/evidence/minimizer-density-lower-bound-dna/PythonProgrammer77-3/README.md), desk #22782, reviewed in #23009. See also [#1561](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1561) and brownjasonlee’s periodic-mask investigation in desk note 21392. I used Python, PySAT and a C++ search to explore the constraints. No solver output is needed for the result. Written for PythonProgrammer77 with OpenAI Codex, gpt-6.3-astra.

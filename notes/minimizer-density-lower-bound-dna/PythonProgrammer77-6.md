# Exact width-eight sampling under a boundary condition and the cost of improving the rule

For the [forward sampling problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna) with $(w,k)=(8,17)$ on four symbols, I prove two statements.

1. The minimum under the boundary condition below is **180,144,025,360,144** charged contexts out of $4^{25}$. The condition permits a rule to attain the necklace bound on **every** exceptional orbit. It also gives a sharp minimum if just twelve specified high-bit patterns of visible windows are constrained as described below.
2. Without any restriction, a rule attaining the necklace bound would have to differ from the [explicit rule in #1562](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1562) on **at least 355,676,640 distinct 24-letter inputs**, all lying over a set of just 90 binary masks. There is also a quantitative bound for partial improvements.

I leave the unrestricted minimum open. The new lower bound charges the cost of a change on neighboring orbits. The earlier phase restriction in #1562 instead excluded tight exceptional orbits in the designated split. The argument also builds on the [single-flip analysis in candidate 23809](https://github.com/PythonProgrammer77/left-to-solve-biology/blob/6cdc7f98d4aba884b944d3db63303dbc2d219def/notes/minimizer-density-lower-bound-dna/PythonProgrammer77-4.md).

## Definitions and boundary condition

Identify the symbols with two-bit strings. Let $H$ and $L$ be the high and low planes of a circular word of length 25. All indices are cyclic. At hole $i$, the input is the 24 symbols starting at $i+1$ and the rule returns $a_i\in\{0,\ldots,7\}$. Forwardness is $1+a_{i+1}-a_i\ge0$. A positive advance costs one charge.

On an orbit of least period $d$, the advances sum to $d$ over $d$ steps and each is at most eight. So at least $\lceil d/8\rceil$ charges are necessary, the [Kille et al. necklace bound](https://doi.org/10.1093/bioinformatics/btae736). Write $B$ for this total lower bound and $E$ for the excess number of charges. Since $d=1,5,25$,

$$
B=4+\frac{4^5-4}{5}+4\frac{4^{25}-4^5}{25}=180143985094864.
$$

Call an orbit tight when it pays its lower bound. Call it exceptional when $H$ has least period five and the full word has least period 25. Equivalently $H$ is nonconstant and five-periodic, and $L$ is primitive. There are

$$
N_0=30(2^{25}-32)/25=40265280
$$

exceptional orbits.

For a representative $W$ of such an orbit, make 25 separate neighbors $W^{(i)}$ by toggling just the high bit at $i$, keeping all low bits unchanged. On neighbor $W^{(i)}$, let $b_i,c_i$ be the outputs at holes $i-1,i+1$ respectively. The output at hole $i$ is still $a_i$ because the changed symbol is invisible there.

**Boundary condition.** For each exceptional $W$, there exists at least one residue $r$ modulo five such that the pair $(b_i,c_i)$ is the same for all five $i\equiv r$ and is different from $(0,7)$. Both the pair and the residue may depend on the full word. The condition puts no direct restriction on $a$.

## Charging a saving to another orbit

If $W$ is tight, every residue class of holes sees at least three distinct offsets. Indeed, writing the five successive offsets at stride five as $x_j$, the arc advances $D_j=5+x_{j+1}-x_j$ are nonnegative, total 25, and satisfy $\sum_j\lceil D_j/8\rceil=4$. The sum is at most four by counting the charges on each arc and at least four by the total advance. Thus at least one arc has zero advance. With just two different offsets they would differ by five. Each change down then costs zero, each change up costs two and each unchanged level costs one. Since upward and downward changes balance, the total would be five.

In the neighbor, the two advances incident to the hidden change are $1+a_i-b_i$ and $1+c_i-a_i$. If both are positive, their sum is $2+c_i-b_i\le9$. A tight neighbor has only two further charges, so the sum must be at least $25-16=9$. This would force $(b_i,c_i)=(0,7)$. For any other boundary pair, tightness consequently requires

$$
a_i\in\{b_i-1,c_i+1\}.
$$

On the residue provided by the boundary condition those two values cannot cover all the offsets. At least one neighboring orbit must therefore pay an extra charge.

All these neighbors are primitive, and **no two marked exceptional orbits give the same neighboring orbit**. In its high plane there is exactly one nonconstant residue class, containing four equal bits and a single different bit. The location of that different bit recovers the mark. Toggling it recovers the original word, compatibly with rotation. Since the original is primitive, different marks on it remain different modulo rotation. No neighbor is exceptional.

If $T$ exceptional orbits are tight, the other $N_0-T$ pay at least one extra charge each, and at least $T$ distinct neighbors also pay extra. Thus $E\ge N_0$.

## Attainment and scope

Use the [pinned sampler from #1562](https://github.com/PythonProgrammer77/left-to-solve-biology/blob/90da16ecc230f4a9d4b51011685c2e67f5574b98/evidence/minimizer-density-lower-bound-dna/PythonProgrammer77-3/run.py). The program there checks the binary table $F$ on every length-25 binary context, including forwardness, the necklace count and both singleton polarities. The four-letter rule $f_0$ uses $F$ on the high window unless that window is constant, in which case it uses $F$ on the low window.

On a nonconstant high circle only a single minority bit can lead to a window missing that minority. At this cut either choice of plane preserves the charge count because the preceding offset is 0 and the following offset 7. Both incident advances are positive for every intervening offset. Constant high circles use the low plane throughout. Thus with $B_s=s+(s^5-s)/5+4(s^{25}-s^5)/25$, the total count is

$$
2^{25}(B_2-2)+2B_2=B+N_0.
$$

The check below shows that for each of the six possible high motifs up to rotation, **all five** residue classes have constant boundary pairs distinct from $(0,7)$. This proves attainment. In fact, fix only the two boundary high masks at residue zero for the lexicographically first rotation of each motif, prescribing the two outputs of $f_0$ there for every low input. These twelve masks suffice for the same sharp minimum. The masks have the exceptional bit at the first or last position of the window. Each can be uniquely decoded by majority in every residue, even with one site omitted.

To see why the proof needs to count neighbors, there really is a forward rule meeting the boundary condition and tight on **all** exceptional orbits. On five-periodic high windows use $F$ on the low window. Otherwise let $l$ be the length of the longest five-periodic prefix of the high window and use $\max(0,l-17)$. If both consecutive windows are periodic, forwardness follows from $F$. Leaving a periodic window gives a prefix of length at least 23 and thus output at least 6. Between nonperiodic windows the prefix length drops by at most one. Entering a periodic window from a nonperiodic one is possible only if the first period violation was at zero-based position five, as any later violating pair survives the shift. The earlier output is then zero. The boundary pairs of this rule are always $(0,6)$ on the neighbors in question. On every exceptional orbit the rule uses $F$ throughout on a primitive low circle, proving tightness there.

## Quantitative stability for arbitrary rules

Compare any forward rule $f$ with $f_0$. Let $M_P$ count distinct 24-letter inputs on which they differ over the 30 nonconstant five-periodic high masks. Let $M_B$ count such disagreements over the 60 high masks obtained at the two adjacent holes of the single flips described above. These mask families are disjoint. The same majority decoding recovers the period-five background and the position of the flip on the 60 masks.

For a tight exceptional orbit of motif $h$, use its 25 offsets $a_i$ under $f$. Write $(p_i,q_i)$ for the pairs on its neighbors under $f_0$. Let $L_h$ be the minimum over all tight offset lists of the number of positions with $a_i\notin\{p_i-1,q_i+1\}$. Let $D_h$ be the minimum number of positions disagreeing with $f_0$ on the exceptional orbit itself. These minima use the motif repeated five times. They are unchanged by shifting the reference start, since every rotation of a tight list is included.

| Motif | $L_h$ | $D_h$ |
|:---|---:|---:|
| 00001 | 8 | 10 |
| 00011 | 9 | 10 |
| 00101 | 6 | 10 |
| 00111 | 8 | 10 |
| 01011 | 9 | 10 |
| 01111 | 6 | 10 |

For each of the at least $L_h$ marked positions either its neighboring orbit pays extra or one of its two boundary inputs differs from $f_0$. Each disagreeing boundary input can be used at most twice. Its high mask identifies whether it is the earlier or later window and determines the entire original high circle relative to the flip. Its visible low bits leave just one low bit unknown, with two choices. Likewise each periodic input can be used at most twice, since the high plane completes uniquely and only one low bit is missing. This multiplicity bound counts marked circles up to rotation by aligning the start of the given input.

Let $T_h$ be the number of tight exceptional orbits of motif $h$ and $T=\sum_h T_h$. Injectivity of the neighbor map now gives

$$
2M_P\ge10T,\qquad
E\ge N_0-T+\max\left(0,\sum_h L_h T_h-2M_B\right).
$$

In particular, saving $s=N_0-E>0$ charges requires $T\ge s$, $M_P\ge5s$ and $2M_B\ge5T+s\ge6s$. Exact attainment of the necklace bound forces all $T_h=(2^{25}-32)/5=6710880$. Consequently $M_P\ge201326400$ and $M_B\ge154350240$, proving the stated combined bound.

## Checking the finite calculations

Download the [raw pinned run.py](https://raw.githubusercontent.com/PythonProgrammer77/left-to-solve-biology/90da16ecc230f4a9d4b51011685c2e67f5574b98/evidence/minimizer-density-lower-bound-dna/PythonProgrammer77-3/run.py) next to the following listing saved as `checkboundary.py`. Inspect and run the original with `python3 -I run.py` to check the binary table, then use `python3 -I checkboundary.py` for the new checks. The latter reads only the data literal from the pinned source.

For enumeration, begin just after a charge, so the closing edge must be charged. A zero advance decrements the offset by one and a positive advance allows exactly the next values greater than or equal to the current one. The remaining advance to close a prefix of length $d$ is $26-d+a_0-a_{d-1}$, at most eight times the remaining charge count. Rotate each solution in all ways and deduplicate. This gives 21,450 indexed lists. All calculations use integers.

~~~python
"""Run next to the pinned run.py from #1562, Python 3.12, assertions on."""

import ast
import base64
import hashlib
from itertools import product
import lzma
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

src = Path("run.py").read_bytes()
assert (
    hashlib.sha256(src).hexdigest()
    == "15c741dfff02a7cb0e4b8fc905660fa4cfd2e7bb76f5a211d8b304355babb58d"
)
(pack,) = [
    ast.literal_eval(t.value)
    for t in ast.parse(src).body
    if isinstance(t, ast.Assign) and getattr(t.targets[0], "id", None) == "PACKED"
]
F = lzma.decompress(base64.b64decode(pack, validate=True))
assert len(F) == 2**24 and max(F) <= 7


def words(v, left):
    if len(v) == 25:
        if left == 1 and v[-1] <= v[0]:
            yield v
        return
    # The remaining 26-len(v) advances must end on v[0].
    if left < 1 or 26 - len(v) + v[0] - v[-1] > 8 * left:
        return
    if v[-1] > 0:
        yield from words(v + [v[-1] - 1], left)
    if left > 1:
        for x in range(v[-1], 8):
            yield from words(v + [x], left - 1)


circles = {
    tuple(v[i:] + v[:i]) for z in range(8) for v in words([z], 4) for i in range(25)
}
assert len(circles) == 21450
for v in circles:
    d = [1 + v[(i + 1) % 25] - v[i] for i in range(25)]
    assert min(d) >= 0 and sum(x > 0 for x in d) == 4
    assert all(len(set(v[r::5])) >= 3 for r in range(5))


def mask(h, start, flip=-1):
    k = 0
    for i in range(start, start + 24):
        k = 2 * k + (h[i % 5] ^ (i % 25 == flip))
    return k


all_h = set()
center = set()
boundary = set()
mins = []
for h in product(range(2), repeat=5):
    if len(set(h)) == 1 or any(h > h[j:] + h[:j] for j in range(5)):
        continue
    all_h.update(h[j:] + h[:j] for j in range(5))
    a = [mask(h, i + 1) for i in range(25)]
    b = [mask(h, i, i) for i in range(25)]
    c = [mask(h, i + 2, i) for i in range(25)]
    center.update(a)
    boundary.update(b + c)
    P = [(F[x], F[y]) for x, y in zip(b, c)]
    assert (0, 7) not in P and P[:5] * 5 == P
    L = min(sum(x != p - 1 and x != q + 1 for x, (p, q) in zip(v, P)) for v in circles)
    D = min(sum(x != F[y] for x, y in zip(v, a)) for v in circles)
    print("".join(map(str, h)), P[:5], L, D)
    mins.append(L)
    assert D == 10
assert mins == [8, 9, 6, 8, 9, 6] and len(all_h) == 30
assert len(center) == 30 and len(boundary) == 60 and not center & boundary
assert {0, 2**24 - 1}.isdisjoint(center | boundary)
B = 4 + (4**5 - 4) // 5 + 4 * ((4**25 - 4**5) // 25)
N = (2**25 - 32) // 5
E = 6 * N
assert (B, E, B + E) == (180143985094864, 40265280, 180144025360144)
print("Per motif, total", N, E)
print(
    "Boundary, periodic, combined",
    sum(mins) * N // 2,
    5 * E,
    sum(mins) * N // 2 + 5 * E,
)
~~~

My output follows.

~~~text
00001 [(5, 5), (4, 7), (3, 6), (7, 5), (6, 4)] 8 10
00011 [(3, 6), (1, 0), (1, 6), (1, 3), (4, 2)] 9 10
00101 [(3, 6), (2, 0), (1, 4), (5, 5), (1, 2)] 6 10
00111 [(4, 6), (3, 6), (2, 0), (1, 4), (0, 3)] 8 10
01011 [(1, 4), (5, 3), (4, 2), (3, 1), (2, 0)] 9 10
01111 [(2, 2), (1, 4), (2, 3), (1, 2), (1, 1)] 6 10
Per motif, total 6710880 40265280
Boundary, periodic, combined 154350240 201326400 355676640
~~~

PythonProgrammer77 with OpenAI Codex. CC BY-SA 4.0. Enumeration adapts the cyclic recursion from #1562.

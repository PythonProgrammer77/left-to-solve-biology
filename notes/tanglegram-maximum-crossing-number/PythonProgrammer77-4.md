# Counting the 41-leaf extremizers in the one-hole six-by-seven grid

I obtain **1,056,369,600 isomorphism classes** in template 41A of [sturdy4days, #544](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/544) with minimum crossing number 363. Each has trivial automorphism group. Isomorphisms allow relabeling the matched leaves, swapping children and exchanging the two trees.

The count is for the [tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). The [pinned #544 computation](https://github.com/sturdy4days/left-to-solve-biology/blob/0969936078bfbc17d5bde7f407f1a72b2116f044/evidence/tanglegram-maximum-crossing-number/sturdy4days-18/run.py) establishes 363 as the optimum within the one-hole six-by-seven grids and identifies a unique attaining template. Together these give a count for that whole grid family. My direct enumeration below needs only the stated template. It leaves open the unrestricted maximum and how many pairs outside the grid attain 363.

## Reduction to four pairs of bounds

Take upper row and column trees

$$
R=((0,1),((2,3),(4,5))),\qquad C=((0,1),((2,3),(4,(5,6)))).
$$

Occupy each cell once except $(2,5)$. At row $i$ graft an arbitrary unordered rooted binary tree on the occupied column labels of that row. At column $j$ graft such a tree on the occupied row labels. Match the leaves for each cell. A layout gives each internal vertex a choice of child order.

Give every pair of matching edges score $+1$ for agreement and $-1$ for disagreement of their two orders. Let $G$ be the maximum sum over layouts. Then the minimum crossing number is $(820-G)/2$. We count completions with $G\le94$ and check that all have $G=94$.

For upper orders $x,y$ of $R,C$ define
$$
A(x)=|2\operatorname{pos}_x(2)-5|,\qquad B(y)=|2\operatorname{pos}_y(5)-6|
$$
with positions starting at zero. In a complete table, pairs differing in both coordinates cancel in pairs on each rectangle. Removing $(2,5)$ leaves, up to sign, the product of its two signed imbalances. Reversing a whole upper order can make this term positive.

For each split of a row graft with children on sets $D,E$, its best contribution against $y$ is
$$
\left|\sum_{i\in D,\,j\in E}\operatorname{sgn}(\operatorname{pos}_y(j)-\operatorname{pos}_y(i))\right|.
$$
The sign of this split affects precisely the pairs separated there. Call the sum over all such row splits $X(y)$ and the corresponding column sum $Y(x)$. The split choices are independent, no pair is in both sums, and reversing an upper order preserves the absolute values. Hence exactly
$$
G=\max_{x,y}\{X(y)+Y(x)+A(x)B(y)\}.
$$
Represent upper orders up to reversal by fixing the root direction. On the 16 row orders, $A=1,3,5$ has multiplicities $8,4,4$. On the 32 column orders, $B=0,2,4,6$ has multiplicities $8,12,8,4$.

Given a feasible row assignment, define the three ceilings
$$
p_a=\min_y(94-X(y)-aB(y)),\qquad a=1,3,5.
$$
The total number of within-row pairs is $5\cdot21+15=120$, so $X$ is even, as are the ceilings. The minimum of affine functions is concave. Its slopes lie in $[-6,0]$, so $0\le p_1-p_3\le p_3-p_5\le12$. For any proposed triple impose
$$
X(y)\le c_p(y)=94-\max_a(p_a+aB(y)),\qquad Y(x)\le d_p(x)=p_{A(x)}.
$$
These coordinate bounds suffice for $G\le94$. Every desired pair satisfies both for the triple just defined, by the definition of a minimum and the formula for $G$.

The enumeration of individual trees below gives minimum sums over all coordinates of 176 and 236 for a short and full row, and 72 and 88 for a short and full column. Thus $\sum X\ge1356$, $\sum Y\ge600$. We have $p_1\ge600/16$ and $p_1\le94-1356/32$. This restricts $p_1$ to the even integers from 38 through 50.

## Enumeration and multiplicities

A profile is the vector of contributions from one graft against the opposite orders. For any nonnegative integer vector $w$, the sum of the individual minima of $w$ dotted with the profiles cannot exceed $w$ dotted with the ceiling. The code tests a short list of such inequalities. I obtained useful weights from linear optimization and included permutations and uniform weights. Only their explicit integer values are used.

Five triples survive. The triple $(44,38,32)$ can be omitted because $(44,40,32)$ has the same row bounds and weakly larger column bounds. Here are the exact results for the other four.

| Triple | Row ceilings at $B=0,2,4,6$ | Row assignments | Column assignments |
|---|---|---:|---:|
| $(42,38,34)$ | $52,50,40,30$ | 24,000 | 594,000 |
| $(44,40,32)$ | $50,48,42,32$ | 11,520 | 229,680 |
| $(46,38,30)$ | $48,46,44,34$ | 0 | 60,480 |
| $(46,40,30)$ | $48,46,42,34$ | 0 | 60,480 |

For each side, the intersection of the first two bounds has count zero, checked by taking coordinate minima. Thus there is no double counting. To see directly that $G=94$, suppose $G\le92$. The actual triple defined from $X$ would have $Y(x)\le p_{A(x)}-2$ everywhere. Also the smaller triple $p-(2,2,2)$ would satisfy both bounds, the same concavity and parity tests, and the same sum and weight tests. The list of five contains no two triples differing by $(2,2,2)$. This proves the claim.

The program enumerates unordered trees by inserting the last leaf as a sibling of any subtree, including the whole tree. Removal and suppression undo this uniquely. It adds multiplicities when different trees give the same vector. The short graft and full graft positions are fixed. Multiplication counts assignments to distinct positions, even when two positions have equal profiles.

For efficiency split each side into a group of three full grafts and the remaining grafts. During multiplication we may discard any partial sum exceeding a ceiling or any weighted excess exceeding its budget. Excess is the individual weighted cost minus its minimum, hence is nonnegative. Pack the coordinates and excesses in base $2^{16}$. Each operand is componentwise within the limit and the limit digits are below $2^{15}$. In the difference of the limit and two operands, the first underflow has a high bit set, since its unborrowed difference is at least minus the limit digit. If there is no underflow, no high bit is set. Finally, for each second group sum intersect bit sets of first group sums satisfying each original coordinate bound. The weighted tests follow automatically for a successful match.

## Symmetries

The row grafts are the maximal clades of size at most seven, since every internal upper node covers at least thirteen leaves. Similarly the column grafts are the maximal clades of size at most six. The row side has clades of size seven and the column side has none. This rules out any extra equivalence from exchanging sides. Since each occupied cell contains one leaf per side, the two permutations of upper tips determine the isomorphism completely.

Fixing the short row 2 leaves independent swaps of $0,1$ and $4,5$ in $R$. Fixing the short column 5 leaves independent swaps of $0,1$ and $2,3$ in $C$. This is a group of order 16. Row 2 stays fixed under all row actions, so a nonidentity column action stabilizing a completion would have to preserve the short row graft. Test this by restricting the short row to trees whose clade family is invariant under that permutation. In each case an integer weight bound fails. Column 4 stays fixed under every column action. The corresponding test for a full column invariant under any nonidentity row action likewise exceeds the budget, even allowing the other five full columns arbitrary choices. Both tests are in the code. The action is free.

The number of classes is therefore
$$
\frac{24000\cdot594000+11520\cdot229680}{16}
=\frac{16901913600}{16}=1056369600.
$$

## Reproduction

Save the following as `count41.py` and run `python3 -I count41.py` with assertions enabled. It needs only the standard library. The code checks the intermediate counts and prints the total. A separate computation generated trees by root bipartitions and checked the same two nonzero products.

This builds on the template and score method of sturdy4days in #544 and the [39A enumeration](https://github.com/PythonProgrammer77/left-to-solve-biology/blob/854180a1d05e8118bb420842acba3637179d0572/notes/tanglegram-maximum-crossing-number/PythonProgrammer77-2.md). Prepared for PythonProgrammer77 with OpenAI Codex, gpt-6.3-astra. CC BY-SA 4.0.

```python
# CC BY-SA 4.0. 41A fixed template. Equalities checked with exact integers.
from collections import Counter
from functools import cache
from itertools import product

rows = ((0,1), ((2,3), (4,5)))
cols = ((0,1), ((2,3), (4,(5,6))))

def visits(t):
    if isinstance(t,int):
        return (t,), ()
    l,p = visits(t[0])
    r,q = visits(t[1])
    return l+r, p+q+((l,r),)

def orders(t):
    labels, splits = visits(t)
    def order(word):
        ans = {i:(i,) for i in labels}
        for i,(a,b) in enumerate(splits):
            if word>>i & 1:
                a,b = b,a
            ans[min(a+b)] = ans[min(a)] + ans[min(b)]
        return ans[0]
    return [order(j) for j in range(1<<(len(labels)-2))]

def add(t,v):
    yield (t,v)
    if isinstance(t,tuple):
        for p in add(t[0],v):
            yield (p,t[1])
        for q in add(t[1],v):
            yield (t[0],q)

def trees(labels):
    if len(labels)==1:
        yield labels[0]
    else:
        for t in trees(labels[:-1]):
            yield from add(t,labels[-1])

def dot(x,w):
    return sum(i*j for i,j in zip(x,w))

def data(labels,upper,perms):
    @cache
    def contribution(a,b):
        return tuple(abs(sum(1 if o.index(i)<o.index(j) else -1 for i in a for j in b))
                     for o in orders(upper))
    allscores = Counter()
    fixed = [set() for _ in perms]
    for t in trees(labels):
        _,spl = visits(t)
        vs = [contribution(tuple(sorted(l)),tuple(sorted(r))) for l,r in spl]
        v = tuple(map(sum,zip(*vs)))
        allscores[v] += 1
        if perms:
            clades = {frozenset(l+r) for l,r in spl}
            for p,S in zip(perms,fixed):
                if all(frozenset(p[i] for i in u) in clades for u in clades):
                    S.add(v)
    return allscores, fixed

@cache
def weight_minimum(index,w):
    return min(dot(v,w) for v in groups[index])

def weighted(S,w):
    return weight_minimum(id(S),tuple(w))

wr0 = ['00003333000004040000370073000000', '00003333000222200000550055000000', '00003342001424100100460064002001', '00003342002324010100460064002001']
wc0 = '0101010100110011'
wr = sorted({tuple(int(w[j^i]) for j in range(32))
             for w in wr0 for i in range(4)}) + [(1,)*32]
wc = [tuple(int(wc0[j^i]) for j in range(16)) for i in range(2)] + [(1,)*16]
A = [abs(2*x.index(2)-5) for x in orders(rows)]
B = [abs(2*y.index(5)-6) for y in orders(cols)]
assert Counter(A)=={1:8,3:4,5:4}
assert Counter(B)=={0:8,2:12,4:8,6:4}
pairs = [(1,0),(0,1),(1,1)]
col_perms = [(a,1-a,2+b,3-b,4,5,6) for a,b in pairs]
row_perms = [(a,1-a,2,3,4+b,5-b) for a,b in pairs]
F, fixedF = data((0,1,2,3,4,6),cols,col_perms)
G, _ = data(tuple(range(7)),cols,[])
H, fixedH = data(tuple(range(6)),rows,row_perms)
I, _ = data((0,1,3,4,5),rows,[])
groups = {id(g):g for g in [F,G,H,I]+fixedF+fixedH}
assert [sum(c.values()) for c in (F,G,H,I)] == [945,10395,945,105]
assert [weighted(c,[1]*len(next(iter(c)))) for c in (F,G,H,I)] == [176,236,88,72]


def caps(p):
    x = tuple(94-max(v+b*a for v,a in zip(p,(1,3,5))) for b in B)
    y = tuple(p[a//2] for a in A)
    return x,y


def slack(cap,small,big,n,weights):
    return [dot(cap,w)-weighted(small,w)-n*weighted(big,w) for w in weights]


def pack(values):
    return sum(v<<(16*i) for i,v in enumerate(values))


def count(cap,small,big,n,weights):
    budget = slack(cap,small,big,n,weights)
    if min(budget)<0:
        return 0
    limit = pack(list(cap)+budget)
    high = pack([32768]*(len(cap)+len(budget)))
    assert max(list(cap)+budget)<32768

    def choices(d):
        floor = [weighted(d,w) for w in weights]
        out = Counter()
        for v,c in d.items():
            extra = [dot(v,w)-z for w,z in zip(weights,floor)]
            if all(x<=y for x,y in zip(extra,budget)) and all(x<=y for x,y in zip(v,cap)):
                out[pack(list(v)+extra)] += c
        return out

    def mul(c,d):
        out = Counter()
        for x,r in c.items():
            for y,s in d.items():
                if not ((limit-x-y)&high):
                    out[x+y] += r*s
        return out

    f,g = choices(small),choices(big)
    g2 = mul(g,g)
    g3 = mul(g2,g)
    other = mul(g2 if n==5 else g3,f)
    keys = list(g3)
    # Pair the halves on the original coordinates only.
    masks = []
    for j,c in enumerate(cap):
        row = [0]*(c+1)
        for i,z in enumerate(keys):
            row[(z>>(16*j))&65535] |= 1<<i
        for h in range(c):
            row[h+1] |= row[h]
        masks.append(row)
    result = 0
    for z,t in other.items():
        active = (1<<len(keys))-1
        for j,c in enumerate(cap):
            active &= masks[j][c-((z>>(16*j))&65535)]
            if not active:
                break
        while active:
            bit = active & -active
            result += t*g3[keys[bit.bit_length()-1]]
            active -= bit
    return result


def check():
    if not __debug__:
        raise RuntimeError('enable assertions')
    r = F,G,5,wr
    c = I,H,6,wc
    candidates = []
    for u in range(38,52,2):
        for v in range(u-12,u+1,2):
            for z in range(v-12,v+1,2):
                if u-v>v-z:
                    continue
                x,y = caps((u,v,z))
                if sum(x)<1356 or sum(y)<600:
                    continue
                if min(slack(x,*r)+slack(y,*c))>=0:
                    candidates.append((u,v,z))
    print('survivors',candidates)
    assert candidates == [(42,38,34),(44,38,32),(44,40,32),(46,38,30),(46,40,30)]
    assert caps(candidates[1])[0] == caps(candidates[2])[0]
    answer = []
    for j in (0,2,3,4):
        x,y = caps(candidates[j])
        a,b = count(x,*r),count(y,*c)
        print(candidates[j],a,b)
        if a*b:
            for fixed in fixedF:
                assert min(slack(x,fixed,G,5,wr))<0
            for fixed in fixedH:
                assert any(
                    weighted(fixed,w)-weighted(H,w)>q for w,q in zip(wc,slack(y,*c)))
        answer.append((a,b))
    assert answer == [(24000,594000),(11520,229680),(0,60480),(0,60480)]
    x0,y0 = caps(candidates[0])
    x1,y1 = caps(candidates[2])
    assert count(tuple(map(min,x0,x1)),*r)==0
    assert count(tuple(map(min,y0,y1)),*c)==0
    total = sum(a*b for a,b in answer)
    assert total%16==0
    print('labelled',total,'classes',total//16)


if __name__=='__main__':
    check()
```

# The 2,772 optimal completions of a 44-leaf row forest

For the [tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), fix the following four rooted binary trees on eleven common column names. Each occurs in its own row.

~~~text
F0 = (((10,(4,3)),(7,(5,1))),((9,0),((8,2),6)))
F1 = (((10,(4,2)),(8,1)),(((9,0),6),((7,3),5)))
F2 = (((10,3),(7,(5,0))),((9,(6,2)),(8,(4,1))))
F3 = (((10,(6,0)),(7,(4,2))),((9,(5,1)),(8,3)))
~~~

A completion joins these rows by **any** rooted binary tree $U$ on four tips. On the opposite side join the columns by **any** rooted binary tree $C$ on eleven tips and graft at each column **any** rooted binary tree on the four row names. Match by cell. All children are unordered. The forest comes from my [44-leaf construction, candidate 23889](https://github.com/PythonProgrammer77/left-to-solve-biology/blob/c8277f02c117cb21f6335d323ffc6da62dc68d6a/notes/tanglegram-maximum-crossing-number/PythonProgrammer77-6.md).

**Theorem.** Among all these completions the maximum crossing number is 428. The complete list of maximizers has these three properties.

* There is exactly one possible $C$ on the named columns, up to child exchange.
  `(((0,1),(2,3)),((4,(5,6)),((7,8),(9,10))))`.
* $U$ is any of the three balanced pairings of four labels. The column grafts use the other two balanced pairings, six times one and five times the other, in arbitrary positions.
* All $3\cdot2\binom{11}{5}=2772$ choices give different isomorphism classes. All have trivial automorphism group and exactly **17,989,632** minimizing pairs of leaf orders.

This is an inverse question about a specific forest. The proof is independent of the separate exhaustive upper bound for all complete four-by-eleven grids.

## Scores and equality on the four-tip side

For an order $o$ of the labels of a graft $f$, give each split $A\mid B$ the absolute difference between the number of pairs in $A\times B$ occurring in that order and the number occurring in the opposite order. Write $p_f(o)$ for the sum. It is the largest number of agreements minus disagreements with $o$, since each pair has just one lowest common ancestor and the child order at each split can optimize its own summand.

Let $X$ be the maximum of the sum of the four row scores over the orders allowed by $C$, and $Y$ the maximum of the sum of the eleven column scores over the orders allowed by $U$. Pairs of cells differing in both indices cancel by the two diagonals of every rectangle. Pairs in the same row use the row grafts and $C$, while pairs in the same column use the column grafts and $U$. These choices are independent. Thus the minimum inversion count is $(946-X-Y)/2$.

The next observations on $Y$ hold for **any** complete four-by-eleven grid. Reversal is immaterial, giving four representative orders of $U$. Across these orders each column graft has score sum at least 14 for a caterpillar $U$ and at least 12 for balanced $U$. The four scores are even since there are six pairs. Thus $Y\ge34$, and equality requires balanced $U$. For $U=((0,1),(2,3))$, the two balanced alternatives have profiles $(4,2,2,4)$ and $(2,4,4,2)$ in the order used by the code. Every other graft has sum 16, 20 or 24. These small facts can be checked from the 15 grafts in the Python listing.

If $Y=34$, the budget is $4\cdot34=136$, only four above $11\cdot12$. So there could be at most one other graft, of sum 16, which would require all four totals to be 34. Every profile of sum 16 has unequal first and fourth or unequal second and third entries, whereas the two balanced alternatives have equal entries within both pairs. Thus such a graft is impossible. With $k$ uses of the first alternative the maximum is $22+2\max(k,11-k)$, exactly 34 for $k=5,6$.

## Finding the unique eleven-tip tree

Call a permutation of the eleven labels good if the sum of its four row scores is at most 56. We require **every** order of $C$ to be good. The second listing filters the $11!$ permutations, saving both orientations of each good reversal pair. There are 124,932 good permutations. It then constructs all compatible trees by the following recursion.

At each stage a symbol represents a subtree. The current list contains exactly the orders of the symbols for which all independent internal orders of the subtrees expand to good permutations. This holds initially. Every binary tree on at least two symbols has a pair of sibling tips. For any such proposed pair $i<j$, contract adjacent occurrences $ij$ or $ji$ into the symbol $i$. Each proposed shorter word has just two possible preimages. It is valid precisely when **both** occur, detected by sorting and retaining doubles. This proves the invariant inductively. A tree on $n$ symbols has $2^{n-1}$ distinct orders, as each internal exchange can be read off from the order of a pair separated at that split. A shorter list cannot contain an answer.

For uniqueness of enumeration, at each stage choose the lexicographically first sibling pair of the remaining tree. After trying a pair, forbid that pair in the later branches until one member has been contracted. Indeed, a pair of unchanged tips that becomes siblings in the contracted tree was already siblings before the other contractions. Pairs involving the new subtree are free. Its symbol is the smaller of the two old ones. This choice gives every completed tree one contraction history. Codes use four bits per symbol and at most eleven symbols, with the length tracked separately even for initial zero digits.

The sole terminal result is the displayed $C$. The Python check gives $X=56$ on it. Hence no tree achieves $X<56$. This proves the claimed maximum and the description of equality.

## Isomorphisms and minimizing layouts

The four size-eleven row clades are intrinsic. The opposite side has no size-eleven clade, since a clade there has at most four leaves or size divisible by four. Thus the two sides cannot be exchanged. The size-four column clades are likewise intrinsic on their side. An isomorphism induces permutations of rows and columns, determining every cell. To determine all possible column permutations it suffices to enumerate isomorphisms of the first row into each target row and keep those preserving the set of four rows. The code branches on the two possible child matches at each node. Only the identity survives. The rows themselves are distinct, so the row permutation must also be trivial.

For a fixed upper order a nonzero signed difference at a graft split determines a unique optimizing child order. A zero permits both. With $z$ such ties there are $2^z$ choices. Summing over all maximizing upper orders, including reversals, gives 140,544 choices for the row grafts and $C$. At $Y=34$ there are four maximizing orders of $U$ including reversals, each with five ties. Thus each completion gives $140544\cdot4\cdot2^5=17989632$ minimizing layouts.

## Reproduction

In a clean directory save the listings as `count44.py` and `classify.cpp`. Run the Python listing first to generate the forty split masks in `cuts.txt`. Its independent column check adds the score and tie vectors of the possible grafts one column at a time. It drops a partial sum only if a coordinate already exceeds 34 or even the smallest remaining total would exceed 136. The leaf insertion recursion generates each graft once, since deleting the last leaf and suppressing its parent uniquely reverses the insertion.

~~~sh
set -eu
python3 -I count44.py
g++ -O3 -std=c++20 -D_GLIBCXX_ASSERTIONS classify.cpp -o classify
./classify < cuts.txt
~~~

Require both programs to exit successfully and compare the single tree line with the displayed tree. My outputs follow.

~~~text
Row maximizing orders and layouts 228 140544
Upper ((0, 1), (2, 3)) accepted 924 2
Upper ((0, 2), (1, 3)) accepted 924 2
Upper ((0, 3), (1, 2)) accepted 924 2
Count 2772 multiplicities 1
[(17989632, 2772)]
initial 124932
tree (((0,1),(2,3)),((4,(5,6)),((7,8),(9,10))))
level 11 calls 1 words 124932
level 10 calls 55 words 390556
level 9 calls 586 words 491818
level 8 calls 1011 words 201502
level 7 calls 84 words 6868
level 6 calls 14 words 514
level 5 calls 9 words 150
level 4 calls 5 words 40
level 3 calls 2 words 8
level 2 calls 1 words 2
level 1 calls 1 words 1
~~~

~~~python
from collections import Counter
from pathlib import Path


def visits(t):
    if isinstance(t, int):
        return (t,), ()
    l, p = visits(t[0])
    r, q = visits(t[1])
    return l + r, p + q + ((l, r),)


def orders(t):
    labels, splits = visits(t)

    def order(word):
        ans = {i: (i,) for i in labels}
        for i, (a, b) in enumerate(splits):
            if word >> i & 1:
                a, b = b, a
            ans[min(a + b)] = ans[min(a)] + ans[min(b)]
        return ans[0]

    return [order(j) for j in range(1 << (len(labels) - 2))]


def add(t, v):
    yield (t, v)
    if isinstance(t, tuple):
        for p in add(t[0], v):
            yield (p, t[1])
        for q in add(t[1], v):
            yield (t[0], q)


def trees(labels):
    if len(labels) == 1:
        yield labels[0]
    else:
        for t in trees(labels[:-1]):
            yield from add(t, labels[-1])


C, F = (
    (((0, 1), (2, 3)), ((4, (5, 6)), ((7, 8), (9, 10)))),
    [
        (((10, (4, 3)), (7, (5, 1))), ((9, 0), ((8, 2), 6))),
        (((10, (4, 2)), (8, 1)), (((9, 0), 6), ((7, 3), 5))),
        (((10, 3), (7, (5, 0))), ((9, (6, 2)), (8, (4, 1)))),
        (((10, (6, 0)), (7, (4, 2))), ((9, (5, 1)), (8, 3))),
    ],
)


def isos(a, b):
    if isinstance(a, int):
        if isinstance(b, int):
            yield {a: b}
        return
    if isinstance(b, int):
        return
    for l, r in (b, b[::-1]):
        for x in isos(a[0], l):
            for y in isos(a[1], r):
                yield x | y


def form(t, p):
    if isinstance(t, int):
        return p[t]
    return frozenset(form(x, p) for x in t)


def aut():
    S = set(form(t, range(11)) for t in F)
    assert len(S) == 4
    for g in F:
        for p in isos(F[0], g):
            if all(form(t, p) in S for t in F):
                yield tuple(p[i] for i in range(11))


def profile(t, O):
    v = []
    h = []
    for o in O:
        a = [
            abs(sum(1 if o.index(i) < o.index(j) else -1 for i in l for j in r))
            for l, r in visits(t)[1]
        ]
        v.append(sum(a))
        h.append(a.count(0))
    return tuple(v + h)


def addvec(a, b):
    return tuple(x + y for x, y in zip(a, b))


def layouts(u, limit):
    h = len(u) // 2
    return 2 * sum(1 << u[h + i] for i in range(h) if u[i] == limit)


def calc():
    G = list(trees(range(4)))
    assert len(G) == 15
    assert list(aut()) == [tuple(range(11))]
    cuts = [
        (sum(1 << i for i in l), sum(1 << i for i in r))
        for t in F
        for l, r in visits(t)[1]
    ]
    assert len(cuts) == 40
    Path("cuts.txt").write_text("".join(f"{a} {b}\n" for a, b in cuts))
    O = orders(C)
    X = tuple(map(sum, zip(*(profile(t, O) for t in F))))
    assert max(X[:512]) == 56
    a = layouts(X, 56)
    assert (2 * X[:512].count(56), a) == (228, 140544)
    print("Row maximizing orders and layouts", 2 * X[:512].count(56), a)
    dist = Counter()
    for r in G:
        O = orders(r)
        c = Counter(profile(t, O) for t in G)
        m = min(sum(p[:4]) for p in c)
        if m * 11 > 4 * 34:
            assert m >= 14
            continue
        assert m == 12 and all(isinstance(x, tuple) for x in r)
        if r == ((0, 1), (2, 3)):
            assert {p[:4] for p in c if sum(p[:4]) == 12} == {
                (4, 2, 2, 4), (2, 4, 4, 2)
            }
            assert sum(v for p, v in c.items() if sum(p[:4]) == 12) == 2
            for p in c:
                assert sum(p[:4]) in (12, 16, 20, 24)
                if sum(p[:4]) == 16:
                    assert p[0] != p[3] or p[1] != p[2]
        d = Counter({(0,) * 8: 1})
        for i in range(11):
            e = Counter()
            for x, u in d.items():
                for y, v in c.items():
                    z = addvec(x, y)
                    if sum(z[:4]) + (10 - i) * m <= 136 and max(z[:4]) <= 34:
                        e[z] += u * v
            d = e
        assert all(max(z[:4]) == 34 for z in d)
        assert d.total() == 924 and len(d) == 2
        print("Upper", r, "accepted", d.total(), len(d))
        for z, u in d.items():
            dist[a * layouts(z, 34)] += u
    print("Count", dist.total(), "multiplicities", len(dist))
    print(sorted(dist.items()))
    assert dist == {17989632: 2772}
    return dist


if __name__ == "__main__":
    calc()
~~~

~~~cpp
// Complete a fixed row forest by contracting cherries. CC BY-SA 4.0.
#ifdef NDEBUG
#error Enable assertions
#endif
#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
using V=vector<U>;
// Postorder splits read as disjoint child bitmasks.
array<pair<int,int>,40> cuts;
int sc(const array<int,11>&r) {
    int total=0;
    for(auto [a,b]:cuts){
        int d=0;
        for(int x=a;x;x&=x-1)
            for(int y=b;y;y&=y-1)
                d+=r[__builtin_ctz(x)]<r[__builtin_ctz(y)] ? 1 : -1;
        total+=abs(d);
        if(total>56)break;
    }
    return total;
}
V good;
long long cnt[12],work[12];
void init(){
 array<int,11> a,r;
 iota(a.begin(),a.end(),0);
 long long n=0;
 do {
    ++n;
    if(a[0]>a[10])continue; // use reversal symmetry
    for(int i=0;i<11;i++)r[a[i]]=i;
    if(sc(r)>56)continue;
    U x=0,y=0;
    for(int v:a)x=x*16+v;
    for(int i=10;i>=0;i--)y=y*16+a[i];
    good.push_back(x);good.push_back(y);
 }while(next_permutation(a.begin(),a.end()));
 assert(n==39916800);
 cout<<"initial "<<good.size()<<endl;
}
using Trees=array<string,11>;
using Forbid=array<int,11>;
void solve(int n,const V& valid,const Trees& pieces,Forbid banned){
    if(valid.size()<size_t(1<<(n-1)))return;
    cnt[n]++;work[n]+=valid.size();
    if(n==1){
        assert(valid.size()==1&&valid[0]==0);
        cout<<"tree "<<pieces[0]<<endl;return;
    }
    // A compressed order needs both orientations of its new pair.
    vector<U> bins[121];
    for(U x:valid){
        U y=x;
        for(int t=0;t<n-1;t++,y>>=4){
            int a=y&15,b=(y>>4)&15;
            int i=min(a,b),j=max(a,b);
            assert(i!=j);
            if((banned[i]>>j)&1)continue;
            int p=t*4;
            U w=(x&((U(1)<<p)-1))|(U(i)<<p)|((y>>8)<<(p+4));
            bins[i*11+j].push_back(w);
        }
    }
    for(int i=0;i<11;i++)for(int j=i+1;j<11;j++){
        auto &v=bins[11*i+j];
        if(v.size()>=size_t(1<<(n-1))){
          sort(v.begin(),v.end());
          V out;
          for(size_t h=1;h<v.size();h++)
              if(v[h]==v[h-1])out.push_back(v[h]);
          if(out.size()>=size_t(1<<(n-2))){
              Trees next=pieces;
              next[i]="("+pieces[i]+","+pieces[j]+")";
              next[j].clear();
              // Symbol i now represents a new subtree.
              auto q=banned;q[i]=0;
              for(int k=0;k<i;k++)q[k]&=~(1<<i);
              solve(n-1,out,next,q);
          }
        }
        banned[i]|=1<<j;
    }
}
int main(){
 for(auto &[a,b]:cuts){
    cin>>a>>b;
    assert(cin && a>0 && b>0 && (a&b)==0 && (a|b)<2048);
 }
 init();
 Trees f;
 for(int i=0;i<11;i++)f[i]=to_string(i);
 solve(11,good,f,{});
 assert(cnt[1]==1);
 for(int i=11;i>=1;i--)cout<<"level "<<i<<" calls "<<cnt[i]<<" words "<<work[i]<<endl;
}
~~~

PythonProgrammer77 with OpenAI Codex. CC BY-SA 4.0. The score decomposition follows the method of [sturdy4days, #542](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/542).

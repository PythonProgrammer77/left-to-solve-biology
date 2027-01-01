# A 44-leaf construction, optimality in complete four-by-eleven grids and unrestricted bounds

With [the certified construction](../../evidence/tanglegram-maximum-crossing-number/PythonProgrammer77-6/README.md), I get the following bounds.

| Leaves | Lower | Upper, all tanglegrams | Source of lower bound |
|---:|---:|---:|:---|
| 41 | 363 | 364 | [#374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374), also [#544](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/544) |
| 43 | 402 | 405 | [#711](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/711) |
| 44 | 428 | 429 | This contribution |

**The maximum over the entire complete four-by-eleven grid family is exactly 428.** Both upper trees can be arbitrary rooted binary trees and every graft can be chosen independently. I give the full family computation below. The last section proves the three unrestricted upper bounds separately. The remaining gaps in the table concern arbitrary tanglegrams.

I use the signed score of the README and the block decomposition used by sturdy4days in [#542](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/542). Previous related constructions include [#545](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/545). Write $G$ for the maximum over layouts of the number of agreeing pairs minus the number of disagreeing pairs. Then $2\,\mathrm{crt}=\binom n2-G$.

## The two sides of a complete grid

Partition one tree into four row clades and the other into eleven column clades, with one matched label in each intersection. Contract the clades to get upper trees $U,C$ on 4 and 11 tips. For a graft $f$ and an order $o$ of its labels, put

$$
p_f(o)=\sum_{A\mid B\text{ in } f}
\left|\sum_{a\in A,b\in B}\operatorname{sgn}(o^{-1}(b)-o^{-1}(a))\right|,
$$

where the outer sum uses the two child sets at every internal vertex. For fixed upper orders on both sides, pairs in two different rows and two different columns cancel in pairs, one diagonal against the other in each rectangle. For the pairs in a single row, each vertex sign of the row graft can be optimized independently. This gives exactly the displayed sum using the order of the columns. Pairs within a column work the same way. These terms use disjoint choices of signs, so with row grafts $F_i$ and column grafts $H_j$ we have

$$
G=X+Y,\qquad X=\max_{o\in C}\sum_i p_{F_i}(o),\qquad
Y=\max_{o\in U}\sum_j p_{H_j}(o).
$$

Here membership denotes realizable orders. Reversing the whole order preserves the absolute values. Thus fixing the root sign loses nothing and gives one order from each reversal pair.

For either shape of $U$, the mean of each column score over its four representative orders is at least 3. The short check below generates all 15 possible unordered binary grafts on four labels by attaching the last label as a sibling of any existing subtree, including the root. Deleting that label and suppressing the resulting unary vertex inverts the construction. The minimum sums over the four orders are 12 and 14. Therefore $Y\ge33$. Each score is congruent to the number of pairs in its graft modulo two, since absolute values preserve parity. So $Y$ is even and at least 34. Similarly $X$ is even. The following Python 3 code also recovers the exact submitted trees and checks $X=56,Y=34$ on the example. This gives $(946-90)/2=428$.

~~~python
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


def score(t, o):
    rank = {x: i for i, x in enumerate(o)}
    return sum(
        abs(sum(1 if rank[i] < rank[j] else -1 for i in a for j in b))
        for a, b in visits(t)[1]
    )


for r in [((0, 1), (2, 3)), (0, (1, (2, 3)))]:
    gs = list(trees(range(4)))
    assert len(gs) == 15
    sums = [sum(score(g, o) for o in orders(r)) for g in gs]
    print("Minimum four-tip sum", min(sums))
    assert min(sums) >= 12
C, F = (
    (((0, 1), (2, 3)), ((4, (5, 6)), ((7, 8), (9, 10)))),
    [
        (((10, (4, 3)), (7, (5, 1))), ((9, 0), ((8, 2), 6))),
        (((10, (4, 2)), (8, 1)), (((9, 0), 6), ((7, 3), 5))),
        (((10, 3), (7, (5, 0))), ((9, (6, 2)), (8, (4, 1)))),
        (((10, (6, 0)), (7, (4, 2))), ((9, (5, 1)), (8, 3))),
    ],
)
U = ((0, 1), (2, 3))
H = [((0, 3), (1, 2))] * 6 + [((0, 2), (1, 3))] * 5


def morph(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(morph(v, f) for v in t)


L = morph(U, lambda i: morph(F[i], lambda j: 11 * i + j))
R = morph(C, lambda j: morph(H[j], lambda i: 11 * i + j))
print(L, R)
X = max(sum(score(f, o) for f in F) for o in orders(C))
Y = max(sum(score(h, o) for h in H) for o in orders(U))
print("X,Y", X, Y)
assert (X, Y) == (56, 34)
~~~

## Excluding four rows with maximum at most 54

Here is an exhaustive proof that $X\ge56$. It is independent of the search that found the example.

1. Generate unordered shapes of $C$ recursively by child sizes, breaking ties lexicographically. There are 207. We may label the tips in traversal order since grafts range over every labeling. For a proposed graft split $A\mid B$ compute its signed sum by the child intersection determinant from the README at each upper vertex, multiplied by that vertex's sign. This works because each cross pair has just one upper lowest common ancestor. Take the absolute value **after** summing. The routine `dis` evaluates the sum of this cost over all 1024 sign words. It uses the absolute nonzero coefficients in sorted order since every sign is independent, and restores multiplicity for zero coefficients. At most ten positive base-32 digits of size at most $5\cdot6=30$ form an injective cache key.
2. For each nonempty tip subset $S$ let $v(S)$ be the minimum total cost over the 1024 signs of any graft on $S$. It is zero on singletons. For every unordered bipartition $A,B$ take the minimum of $v(A)+v(B)+\mathrm{dis}(A,B)$. This is exact by choosing the graft root and its independent children. Skip a candidate if the first two terms alone exceed the incumbent. For the full set $D$, four compatible rows require $4v(D)\le 54\cdot1024$. Only ten upper shapes pass.
3. A profile lists a graft's costs on the 512 representative orders. For any one member of a feasible quadruple the excess of its total over $v(D)$ is at most $54\cdot1024-4v(D)$. The procedure `profiles` generates all profiles within this allowance. Charge the nonnegative excess of the chosen split with optimal children, then the excess of the first child actually chosen and allow all remaining slack to the second child. Twice the coordinate sum is the total over all signs. Each coordinate is at most 55 since each of the 55 pairs is charged at exactly one split. Equal profiles can be merged and may be reused.
4. For each of the ten shapes the code supplies a vector of nonnegative integral weights on orders. These were chosen with the help of numerical optimization. For a profile with weighted cost $c$, let $b$ be the smallest weighted cost of any generated profile. A necessary test is $c+3b\le54\sum w$. Every cost and bound is recomputed in integers. This leaves six shapes. The weighted products are bounded by $55\cdot512\cdot10^6$ and accumulated in signed 64-bit integers.
5. Sort the surviving profiles by coordinate sum. The first member of a solution has sum at most $54\cdot512/4$. For this member only, take one representative up to automorphisms of $C$. Exchanging identical child shapes induces a permutation on the representative orders, identifying a word with its reverse. Applying such a permutation to all four profiles simultaneously preserves compatibility and sums, and the result comes from actual relabelled grafts. Every member of a transformed solution must therefore pass the weight test too, even for asymmetric weights. The orbit search can use intermediate images absent from the filtered list.
6. For a first and second profile $i,j$ of nondecreasing sums $s_i,s_j$, the two remaining sums have budget $a=54\cdot512-s_i-s_j$. Each is in $[s_j,a-s_j]$. Coordinatewise they must fit under $C_t=54-i_t-j_t$. All retained entries are checked to be odd and between 5 and 35. Discard if any capacity is below 10. For capacities below 36 intersect bit sets for entries at most $C_t-5$. The code indexes by half the odd entry rounded down. Larger capacities can simply be deferred to the final check.
7. Prune a candidate if adding even the coordinatewise minima of the current candidates breaks a capacity. Both members of any compatible pair survive by induction. The iteration cap only affects speed. Test the remaining pairs in sum order, allowing equality and repetition, with exact checks of the sum and all 512 coordinates. A compatible quadruple causes an exception.

Save this C++20 listing as `grid44.cpp`. I used GCC 15.2.0 on x86-64 with `g++ -std=c++20 -O3 -march=native -D_GLIBCXX_ASSERTIONS grid44.cpp -o grid44`, then `./grid44`. Require normal exit and the final success line. My run took about 98 CPU seconds. A residual pair in the log is a choice of the first two rows that still needs the last loop.

~~~text
shape 163 min 13656 profiles 11648 eliminated
shape 176 min 13464 profiles 42848 eliminated
shape 177 min 13696 profiles 13568 surviving 9600 first profiles 128 residual pairs 11436
shape 186 min 13808 profiles 3072 eliminated
shape 187 min 13696 profiles 13568 surviving 9216 first profiles 128 residual pairs 11436
shape 188 min 13280 profiles 96512 surviving 70720 first profiles 42 residual pairs 17272
shape 199 min 13760 profiles 2048 eliminated
shape 200 min 13536 profiles 19744 surviving 4864 first profiles 32 residual pairs 92
shape 205 min 13600 profiles 14208 surviving 4096 first profiles 24 residual pairs 722
shape 206 min 13296 profiles 98696 surviving 20480 first profiles 178 residual pairs 4990
All 207 shapes checked, no four-row sum at most 54.
~~~

~~~cpp
// Exclusion on complete four-by-eleven grids by PythonProgrammer77 with Codex.
// CC BY-SA 4.0. Build with GCC C++20 and assertions.
#ifdef NDEBUG
#error Please enable assertions
#endif
#include<bits/stdc++.h>
using namespace std;
using LL=long long;
const int M=2048;
int pc[M],val[M];

unordered_map<LL,int> memo;
int m,n;
vector<pair<int,int>> swaps;
int sides[2][14];
int visit(const string&s,int &z,int &cur){
 if(s[z++]=='.')return 1<<cur++;
 int u=z;
 int a=visit(s,z,cur);
 int v=z;
 int b=visit(s,z,cur);
 if(s.substr(u,v-u)==s.substr(v,z-v))swaps.emplace_back(a,b);
 assert(s[z++]==')');
 sides[0][m]=a;sides[1][m++]=b;return a+b;
}
int dis(int a,int b){
 int v[12]={};int t=0;
 for(int g=0;g<m;g++){
    int x=sides[0][g],y=sides[1][g];
    int z=abs(pc[a&x]*pc[b&y]-pc[a&y]*pc[b&x]);
    if(z)v[t++]=z;
 }
 sort(v,v+t);
 LL k=0;for(int i=0;i<t;i++)k=k*32+v[i];
 auto it=memo.find(k);if(it!=memo.end())return it->second;
 int c[1100]={};int all=accumulate(v,v+t,0);
 for(int i=0;i<t;i++)for(int j=0;j<(1<<i);j++)c[(1<<i)+j]=c[j]+v[i];
 int z=0;for(int j=0;j<(1<<t);j++)z+=abs(all-2*c[j]);
 return memo[k]=z<<(m-t);
}

using V=array<unsigned char,512>;
using U=uint64_t;
map<int,pair<vector<int>,string>> suggested={
{188, {{7812,0,3299,4514}, "AAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDD"}},
{206, {{660,6519,8112,334,6845,0,9625,0,1689,0,3809,7082,510,0,10557,6757}, "AAAABBBBCCCCDDDDAAAABBBBCCCCDDDDEEEEFFFFGGGGHHHHEEEEFFFFGGGGHHHHAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDEEEEFFFFGGGGHHHHEEEEFFFFGGGGHHHHKKKKLLLLMMMMJJJJKKKKLLLLMMMMJJJJNNNNOOOOPPPPIIIINNNNOOOOPPPPIIIIKKKKLLLLMMMMJJJJKKKKLLLLMMMMJJJJNNNNOOOOPPPPIIIINNNNOOOOPPPPIIIIAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDKKKKLLLLMMMMJJJJKKKKLLLLMMMMJJJJAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDKKKKLLLLMMMMJJJJKKKKLLLLMMMMJJJJEEEEFFFFGGGGHHHHEEEEFFFFGGGGHHHHNNNNOOOOPPPPIIIINNNNOOOOPPPPIIIIEEEEFFFFGGGGHHHHEEEEFFFFGGGGHHHHNNNNOOOOPPPPIIIINNNNOOOOPPPPIIII"}},
{176, {{0,0,7,0,11,21,11,0,0,0,24,0,21,32,0,7,44,0,0,19,0,19,0,0,0,0,0,0,19,0,0,0,37,6,5,0,0,4,0,0,0,24,0,11,0,16,0,0,0,0,0,0,15,3,0,3,0,0,0,0,14,4,0,6}, "AABBCCDDAABBCCDDEEFFGGHHEEFFGGHHAABBCCDDAABBCCDDEEFFGGHHEEFFGGHHIIJJKKLLIIJJKKLLMMNNOOPPMMNNOOPPIIJJKKLLIIJJKKLLMMNNOOPPMMNNOOPPooppqqnnooppqqnnrrssttjjrrssttjjooppqqnnooppqqnnrrssttjjrrssttjjuuvvwwmmuuvvwwmmxxyyzziixxyyzziiuuvvwwmmuuvvwwmmxxyyzziixxyyzziiQQRRSSTTQQRRSSTT001122ll001122llQQRRSSTTQQRRSSTT001122ll001122llUUVVWWXXUUVVWWXX334455kk334455kkUUVVWWXXUUVVWWXX334455kk334455kkYYZZaabbYYZZaabb667788hh667788hhYYZZaabbYYZZaabb667788hh667788hhccddeeffccddeeff99--__gg99--__ggccddeeffccddeeff99--__gg99--__gg"}},
{200, {{6211,9183,1369,4342,2948,0,5184,2013}, "EEEEEEEEDDDDDDDDEEEEEEEEDDDDDDDDFFFFFFFFBBBBBBBBFFFFFFFFBBBBBBBBEEEEEEEEDDDDDDDDEEEEEEEEDDDDDDDDFFFFFFFFBBBBBBBBFFFFFFFFBBBBBBBBGGGGGGGGCCCCCCCCGGGGGGGGCCCCCCCCHHHHHHHHAAAAAAAAHHHHHHHHAAAAAAAAGGGGGGGGCCCCCCCCGGGGGGGGCCCCCCCCHHHHHHHHAAAAAAAAHHHHHHHHAAAAAAAAEEEEEEEEDDDDDDDDEEEEEEEEDDDDDDDDGGGGGGGGCCCCCCCCGGGGGGGGCCCCCCCCEEEEEEEEDDDDDDDDEEEEEEEEDDDDDDDDGGGGGGGGCCCCCCCCGGGGGGGGCCCCCCCCFFFFFFFFBBBBBBBBFFFFFFFFBBBBBBBBHHHHHHHHAAAAAAAAHHHHHHHHAAAAAAAAFFFFFFFFBBBBBBBBFFFFFFFFBBBBBBBBHHHHHHHHAAAAAAAAHHHHHHHHAAAAAAAA"}},
{205, {{2666,1016,5276,6668,5147,6796,1712,1970}, "AAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDAAAABBBBCCCCDDDDGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEEGGGGHHHHFFFFEEEE"}},
{163, {{0,0,0,0,0,20,27,1,35,0,0,6,0,7,0,0,41,0,0,14,0,0,0,0,0,13,7,0,0,21,0,0}, "AABBAABBCCDDCCDDAABBAABBCCDDCCDDAABBAABBCCDDCCDDAABBAABBCCDDCCDDEEFFEEFFGGHHGGHHEEFFEEFFGGHHGGHHEEFFEEFFGGHHGGHHEEFFEEFFGGHHGGHHIIJJIIJJKKLLKKLLIIJJIIJJKKLLKKLLIIJJIIJJKKLLKKLLIIJJIIJJKKLLKKLLMMNNMMNNOOPPOOPPMMNNMMNNOOPPOOPPMMNNMMNNOOPPOOPPMMNNMMNNOOPPOOPPQQRRQQRRYYZZYYZZQQRRQQRRYYZZYYZZQQRRQQRRYYZZYYZZQQRRQQRRYYZZYYZZSSTTSSTTaabbaabbSSTTSSTTaabbaabbSSTTSSTTaabbaabbSSTTSSTTaabbaabbUUVVUUVVccddccddUUVVUUVVccddccddUUVVUUVVccddccddUUVVUUVVccddccddWWXXWWXXeeffeeffWWXXWWXXeeffeeffWWXXWWXXeeffeeffWWXXWWXXeeffeeff"}},
{177, {{4100,0,10501,0,5062,0,11587,0,7865,1179,0,4700,8092,4927,1654,2833}, "AABBCCDDAABBCCDDEEFFGGHHEEFFGGHHAABBCCDDAABBCCDDEEFFGGHHEEFFGGHHAABBCCDDAABBCCDDEEFFGGHHEEFFGGHHAABBCCDDAABBCCDDEEFFGGHHEEFFGGHHAABBCCDDAABBCCDDEEFFGGHHEEFFGGHHAABBCCDDAABBCCDDEEFFGGHHEEFFGGHHAABBCCDDAABBCCDDEEFFGGHHEEFFGGHHAABBCCDDAABBCCDDEEFFGGHHEEFFGGHHIIJJKKLLIIJJKKLLNNOOPPMMNNOOPPMMIIJJKKLLIIJJKKLLNNOOPPMMNNOOPPMMIIJJKKLLIIJJKKLLNNOOPPMMNNOOPPMMIIJJKKLLIIJJKKLLNNOOPPMMNNOOPPMMIIJJKKLLIIJJKKLLNNOOPPMMNNOOPPMMIIJJKKLLIIJJKKLLNNOOPPMMNNOOPPMMIIJJKKLLIIJJKKLLNNOOPPMMNNOOPPMMIIJJKKLLIIJJKKLLNNOOPPMMNNOOPPMM"}},
{187, {{0,0,11587,0,7865,1179,0,4700,10501,0,5062,4100,4927,1654,2833,8092}, "AAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDIIIIIIIIIIIIIIIIJJJJJJJJJJJJJJJJIIIIIIIIIIIIIIIIJJJJJJJJJJJJJJJJKKKKKKKKKKKKKKKKLLLLLLLLLLLLLLLLKKKKKKKKKKKKKKKKLLLLLLLLLLLLLLLLEEEEEEEEEEEEEEEEMMMMMMMMMMMMMMMMEEEEEEEEEEEEEEEEMMMMMMMMMMMMMMMMFFFFFFFFFFFFFFFFNNNNNNNNNNNNNNNNFFFFFFFFFFFFFFFFNNNNNNNNNNNNNNNNGGGGGGGGGGGGGGGGOOOOOOOOOOOOOOOOGGGGGGGGGGGGGGGGOOOOOOOOOOOOOOOOHHHHHHHHHHHHHHHHPPPPPPPPPPPPPPPPHHHHHHHHHHHHHHHHPPPPPPPPPPPPPPPP"}},
{199, {{2,0,0,2}, "AAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBAAAAAAAABBBBBBBBDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCCDDDDDDDDCCCCCCCC"}},
{186, {{0,0,0,4,0,4,0,0}, "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBBCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH"}},
};
const int root=2047;
map<pair<int,int>,vector<V>> entries;
V splitCost(int a,int b){
 int d[10];
 for(int k=0;k<10;k++){
    int x=sides[0][k],y=sides[1][k];
    d[k]=pc[a&x]*pc[b&y]-pc[a&y]*pc[b&x];
 }
 V ans;int total=0;
 for(int j=0;j<512;j++){
   int p=d[9];
   for(int k=0;k<9;k++)p+=((j>>k)&1)?-d[k]:d[k];
   ans[j]=abs(p);total+=ans[j];
 }
 assert(total*2==dis(a,b));
 return ans;
}
const vector<V>& profiles(int k,int slack){
 auto key=make_pair(k,slack);
 if(entries.count(key))return entries.at(key);
 auto &out=entries[key];
 if(pc[k]==1){out.push_back(V{});return out;}
 for(int a=(k-1)&k;a>(k^a);a=(a-1)&k){
    int b=k^a;
    int r=slack-(dis(a,b)+val[a]+val[b]-val[k]);
    if(r<0)continue;
    V h=splitCost(a,b);
    for(const V&x:profiles(a,r)){
       int extra=2*accumulate(x.begin(),x.end(),0)-val[a];
       assert(0<=extra&&extra<=r);
       for(const V&y:profiles(b,r-extra)){
          V v;
          for(int j=0;j<512;j++)v[j]=x[j]+y[j]+h[j];
          out.push_back(v);
       }
    }
 }
 sort(out.begin(),out.end());
 out.erase(unique(out.begin(),out.end()),out.end());
 return out;
}
// Permutations of representative orders induced by child exchanges of equal shapes.
vector<array<int,512>> orderMaps(){
 using Order=array<int,11>;
 map<Order,int> words;
 for(int k=0;k<512;k++){
    vector<int> seq{root};
    for(int j=9;j>=0;j--){
       auto it=find(seq.begin(),seq.end(),sides[0][j]+sides[1][j]);
       assert(it!=seq.end());
       int x=(k>>j)&1;
       *it=sides[x][j];seq.insert(it+1,sides[1-x][j]);
    }
    Order z;copy(seq.begin(),seq.end(),z.begin());
    words[z]=k;reverse(z.begin(),z.end());words[z]=k;
 }
 assert(words.size()==1024);
 vector<array<int,512>> out;
 for(auto [a,b]:swaps){
    int delta=__builtin_ctz(b)-__builtin_ctz(a);
    assert(delta>0&&(a<<delta)==b);
    array<int,512> perm;
    for(const auto &[src,k]:words){
       auto z=src;
       for(auto &t:z) t=(t&a)?t<<delta:(t&b)?t>>delta:t;
       perm[k]=words.at(z);
    }
    out.push_back(perm);
 }
 return out;
}
vector<int> origins(const vector<V>&v,const vector<int>&s){
 auto maps=orderMaps();
 vector<int> out;
 set<V> seen;
 for(int i=0;i<(int)v.size()&&4*s[i]<=54*512;i++){
   if(seen.count(v[i]))continue;
   out.push_back(i);
   vector<V> q{v[i]};
   seen.insert(v[i]);
   for(size_t t=0;t<q.size();t++)for(const auto &p:maps){
       V z;for(int j=0;j<512;j++)z[j]=q[t][p[j]];
       if(seen.insert(z).second)q.push_back(z);
   }
 }
 return out;
}
void check(vector<V> &v){
 sort(v.begin(),v.end(),[](const V&a,const V&b){
    return accumulate(a.begin(),a.end(),0)<accumulate(b.begin(),b.end(),0);
 });
 int m=v.size();
 for(const auto&u:v)for(int x:u)assert(x>=5&&x<=35&&(x&1));
 vector<int>s;
 for(auto &u:v)s.push_back(accumulate(u.begin(),u.end(),0));
 assert(is_sorted(s.begin(),s.end()));
 int nb=(m+63)/64;
 vector<vector<U>> mask(512*27,vector<U>(nb));
 for(int j=0;j<512;j++){
   auto ptr=&mask[j*27];
   for(int i=0;i<m;i++)ptr[v[i][j]/2][i>>6]|=1ull<<(i&63);
   for(int i=1;i<27;i++)for(int k=0;k<nb;k++)ptr[i][k]|=ptr[i-1][k];
 }
 auto ids=origins(v,s);
 cout<<" surviving "<<m<<" first profiles "<<ids.size()<<flush;
 LL tries=0;
 for(int i:ids){
   vector<int> pos;
   vector<U>b(nb);
   for(int j=0;j<m;j++){
     if(s[j]<s[i])continue;
     int avail=54*512-s[i]-s[j];if(2*s[j]>avail)break;
     int l=lower_bound(s.begin(),s.end(),s[j])-s.begin(),h=upper_bound(s.begin(),s.end(),avail-s[j])-s.begin();
     int start=l>>6,end=(h+63)>>6;
     V C;int bot=100;
     for(int t=0;t<512;t++)bot=min(bot,int(C[t]=max(0,54-v[i][t]-v[j][t])));
     if(bot<10)continue;
     fill(b.begin()+start,b.begin()+end,~0ULL);
     b[start]&=~0ULL<<(l&63);
     if(h%64)b[end-1]&=(1ULL<<(h%64))-1;
     for(int t=0;t<512;t++){
        if(C[t]>=36)continue; auto &p=mask[27*t+(C[t]-5)/2];
        for(int z=start;z<end;z++)b[z]&=p[z];
     }
     pos.clear();
     for(int z=start;z<end;z++)for(U a=b[z];a;a&=a-1)pos.push_back(64*z+countr_zero(a));
     if(pos.empty())continue;
     
     for(int round=0;round<24;round++){
        V cut;cut.fill(99);
        for(int k:pos)for(int t=0;t<512;t++)cut[t]=min(cut[t],v[k][t]);
        int q=0;
        for(int k:pos){
           int b=0;for(int t=0;t<512;t++)b|=(C[t]-v[k][t]-cut[t])>>31;
           if(!b)pos[q++]=k;
        }
        if(q==int(pos.size()))break;
        pos.resize(q);
        if(q<40)break;
     }
     if(pos.empty())continue;
     ++tries;
     for(int k:pos){
       if(2*s[k]>avail)break;
       
       for(int a:pos){
          if(a<k)continue;
          if(s[a]+s[k]>avail)break;
          int t=0;for(;t<512;t++)if(v[k][t]+v[a][t]>C[t])break;
          if(t==512){
              throw runtime_error("four compatible rows");
          }
       }
     }
   }
 }
 cout<<" residual pairs "<<tries<<endl;
}

int main(){
 for(int i=0;i<M;i++)pc[i]=__builtin_popcount(i);
 vector<vector<string>> trees(12);trees[1]={"."};
 for(int t=2;t<=11;t++)for(int a=1;2*a<=t;a++)
   for(auto x:trees[a])for(auto y:trees[t-a])if(2*a<t||x<=y)
     trees[t].push_back("("+x+y+")");
 assert(trees[11].size()==207);
 int tried=0;
 for(int idx=0;idx<207;idx++){
   string s=trees[11][idx];int z=0;n=m=0;swaps.clear();visit(s,z,n);
   assert(m==10&&n==11&&z==(int)s.size());
   for(int k=1;k<=root;k++){
     if(pc[k]==1){val[k]=0;continue;}
     val[k]=1<<28;
     for(int j=(k-1)&k;j>(k^j);j=(j-1)&k){
       int f=val[j]+val[k^j];
       if(f<=val[k])val[k]=min(val[k],f+dis(j,k^j));
     }
   }
   int slack=54*1024-4*val[root];
   if(slack<0)continue;
   tried++;entries.clear();
   auto &all=profiles(root,slack);
   cout<<"shape "<<idx<<" min "<<val[root]<<" profiles "<<all.size()<<flush;
   const auto &[w,word]=suggested.at(idx);
   const string alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";
   assert(word.size()==512);
   array<LL,512> cost;
   for(int i=0;i<512;i++){
       cost[i]=w.at(alphabet.find(word[i]));
       assert(cost[i]>=0&&cost[i]<=1000000);
   }
   auto price=[&](const V&u){return inner_product(u.begin(),u.end(),cost.begin(),0LL);};
   LL lo=LLONG_MAX,limit=54*accumulate(cost.begin(),cost.end(),0LL);
   for(const auto&u:all)lo=min(lo,price(u));
   assert(lo<LLONG_MAX);
   vector<V> keep;
   for(const auto&u:all)if(price(u)+3*lo<=limit)keep.push_back(u);
   if(!keep.empty())check(keep);else cout<<" eliminated"<<endl;
 }
 assert(tried==10);
 cout<<"All 207 shapes checked, no four-row sum at most 54."<<endl;
}
~~~

## Exhaustive upper bounds without any grid hypothesis

I use the exhaustive criterion, proofs and C++ source of [sturdy4days, #542, sections 1–4 and 8, pinned revision](https://github.com/sturdy4days/left-to-solve-biology/blob/eafaebd89f78cab7784f2410b9cd838f99794c4f/notes/tanglegram-maximum-crossing-number/sturdy4days-26.md). In each run the cutoff $s$ has the parity of $\binom n2$. If there is no completion with $G\le s$, then every tanglegram has $G\ge s+2$, giving the claimed upper bound $(\binom n2-s-2)/2$. There are no grid exceptions in these runs.

Here is how I apply the criterion. A partial state records two upper trees and the table of intersection sizes between their tips. The initial state is the single cell $n$. If a completion exists and a tip is chosen for splitting, its actual child intersection vectors occur among the nonnegative nonempty decompositions of the tip vector into two, up to child exchange. A split can therefore be made on whichever side the search chooses. Exchanging whole sides also preserves $G$. The equivalence cache compares whole tables together with tree shapes, and refinements strictly increase the number of tips. A cache hit can refer only to an equivalent earlier branch outside the current line of descent.

The cited necessary tests bound the best signed score from below, for instance by fixing upper signs and optimizing signs on the other side. The costs of hidden subtrees can be bounded by minimizing over possible splits. Weighted averages of scores achievable against the same completion also bound its maximum from below. The tests use integer inequalities even when the proposed weights come from numerical optimization. A cap on refinements or on computational effort in a test is never grounds to exclude a table. If a table is left unresolved, the program reports it and ultimately returns failure. Hence every exceptional completion would force an unresolved table in a completed traversal.

I changed only the availability and delay of the existing weighted test. It can now be attempted through total frontier size 17, with a longer initial delay at sizes 16 and 17. This uses the same modification as the last piece of my [39-leaf computation](https://github.com/PythonProgrammer77/left-to-solve-biology/blob/6bf4094a6ea4ea5cdc9bb0c548905221f05c74f9/notes/tanglegram-maximum-crossing-number/PythonProgrammer77-3.md), here with no partition. For frontier sizes $a,b\ge2$, $a+b\le17$, there are at most $2^{a+b-4}\le8192$ pairs of representative words. At most five plays per pair fit the dynamic vectors and integer indices. Neither side exceeds 256 representatives and the depth arrays have 21 entries. The cap of 18 leaves in a priced block and the total weight bound $2^{19}$ are unchanged. Even $3\cdot946\cdot2^{19}$ fits signed 32-bit arithmetic. Larger products and final comparisons use 64-bit arithmetic as in #542. The extension changes neither the validity of an individual test nor the coverage argument.

### Reproduction

Download the [pinned raw source note](https://raw.githubusercontent.com/sturdy4days/left-to-solve-biology/eafaebd89f78cab7784f2410b9cd838f99794c4f/notes/tanglegram-maximum-crossing-number/sturdy4days-26.md) as `542.md` in an empty directory. Read the source. Save the following generator as `make.py` and run with assertions.

~~~python
from pathlib import Path
from hashlib import sha256

note = Path('542.md').read_bytes()
code = note.split(b'~~~cpp\n',1)[1].split(b'\n~~~\n',1)[0]+b'\n'
assert sha256(code).hexdigest()=='2f440f76298392874cf6741a654effe6eac8b923ea1374924dddff5d66706d7c'
s = code.decode()
for old,new in [
    ('maxd = 15','maxd = 17'),
    ('depth > 15','depth > 17'),
    ('i <= 15','i <= 17'),
    ('d <= 15','d <= 17'),
    ('ready = energy() + delay *','ready = energy() + (k>=16 ? 9000 : delay) *')
]:
    assert s.count(old)==1
    s=s.replace(old,new)
assert sha256(s.encode()).hexdigest()=='e9d70d3901eebac1f06215a33c2338d81d10e5d1e7e7e2f4913cecfc2f776e80'
Path('all17.cpp').write_bytes(s.encode())
~~~

~~~sh
set -eu
python3 make.py
g++ -std=c++20 -O3 -march=native -ffp-contract=off -DCHECK_TABLES all17.cpp -o all17
./all17 8 8
rc=0
./all17 8 10 || rc=$?
test "$rc" = 1
./all17 41 90
./all17 43 91
./all17 44 86
~~~

Check the final lines as well as the exit codes. The controls at eight leaves should give upper bound 9 and one unresolved table respectively. My runs used GCC 15.2.0 on x86-64. The number of cache lookups is the second number on the `repeats` line. Work counts may vary with floating-point weight suggestions. These larger searches are separate from the short run.py sandbox check.

| Input | Cache lookups | Final output with exit code 0 |
|:---|---:|:---|
| 41 90 | 27,251,813 | `n=41 cutoff=90 exceptions=0 upper=364` |
| 43 91 | 52,216,032 | `n=43 cutoff=91 exceptions=0 upper=405` |
| 44 86 | 11,524,877 | `n=44 cutoff=86 exceptions=0 upper=429` |

PythonProgrammer77 with OpenAI Codex, CC BY-SA 4.0. The last calculation adapts the cited CC BY-SA 4.0 program by sturdy4days with the five substitutions shown above.

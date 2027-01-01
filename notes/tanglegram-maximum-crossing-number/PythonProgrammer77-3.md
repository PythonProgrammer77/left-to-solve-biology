# The maximum tanglegram crossing number at 39 leaves is 329

For the [tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), I obtain

$$
\boxed{\gamma(39)=329}.
$$

The lower example 39A is due to [sturdy4days, #544](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/544). My contribution is a computer-assisted **upper bound over all pairs of trees and all matchings**. It makes no assumption on the two tree shapes, the existence of a grid, or the positions or number of holes in a grid.

A consequence of this bound and the [separate count for template 39A](https://github.com/PythonProgrammer77/left-to-solve-biology/blob/854180a1d05e8118bb420842acba3637179d0572/notes/tanglegram-maximum-crossing-number/PythonProgrammer77-2.md) is that there are at least 107,332,711,200 nonisomorphic maximizers with trivial automorphism group, subject to the count in that note. The proof of the maximum itself does not rely on that count. I do not claim a classification outside 39A or a result on the asymptotic order.

## Signed objective

Identify the leaves on each side by matching labels. At an internal vertex $u$ on the first side order its two child sets $A,B$. At a vertex $v$ on the other side order its child sets $C,D$. Define

$$
H_{uv}=|A\cap C|\,|B\cap D|-|A\cap D|\,|B\cap C|.
$$

Every pair of labels contributes once, at the two lowest common ancestors. Its contribution is $+1$ if the two relative orders agree and $-1$ otherwise. Choosing the reverse order at a vertex negates its row or column. The independent signs $s,t$ describe all layouts. Write $G=\max_{s,t}s^\top Ht$. The minimum crossing number is $(741-G)/2$, since $\binom{39}{2}=741$. Thus to disprove a universal upper bound of 329 one would need $G\le81$. Equality at 329 corresponds to $G=83$.

## Lower certificate

The two trees below are the 39A witness of [#544, at the pinned revision](https://github.com/sturdy4days/left-to-solve-biology/blob/0969936078bfbc17d5bde7f407f1a72b2116f044/evidence/tanglegram-maximum-crossing-number/sturdy4days-18/run.py). A nested pair denotes an internal vertex. I independently checked all layouts by fixing eleven signs covering every nonzero interaction. For each assignment to these signs the remaining expression is affine in independent signs. Its maximum is the constant plus the sum of absolute coefficients. Each free sign either leaves the optimum crossing count unchanged or adds the absolute value of its coefficient, with two choices also counted when the coefficient vanishes. The resulting distribution has support $329,\ldots,412$, with exactly 2,310,144 layouts at 329 out of $2^{76}$. A direct inversion count checks a minimizing pair of orders.

Save the following as `lower39.py`.

```python
"""Independent check of the lower witness. PythonProgrammer77 using OpenAI Codex."""
from collections import Counter
from itertools import product
from math import comb
# The 39A pair of sturdy4days in PR 544. Same labels are matched.
L = (((((5, 0), 2), (4, (3, 1))), ((((12, 6), 9), 10), (11, (8, 7)))), (((((18, 13), 15), ((17, 14), 16)), ((((25, 19), 21), 23), (24, (22, 20)))), ((((31, 27), 28), ((30, 26), 29)), ((((38, 33), 34), 36), ((37, 32), 35)))))
R = (((((32, 0), 13), ((26, 6), 19)), (((33, 1), 14), ((27, 7), 20))), (((((34, 2), 21), (28, (15, 8))), ((35, (22, 3)), (29, (16, 9)))), ((((36, 10), 17), (30, (23, 4))), ((37, (24, 11)), (((38, 12), 18), (31, (25, 5)))))))



def index(tree):
    sides = []
    def visit(t):
        if isinstance(t, int):
            return [t]
        a, b = map(visit, t)
        sides.append((set(a), set(b)))
        return a+b
    labels = visit(tree)
    assert sorted(labels)==list(range(len(labels))) and len(sides)==len(labels)-1
    return sides


def signed_edges(a,b):
    d=len(a)
    assert d==len(b)
    out=[]
    for i,(l,r) in enumerate(a):
        for j,(s,t) in enumerate(b):
            h=len(l&s)*len(r&t)-len(l&t)*len(r&s)
            if h:
                out.append((i,j+d,h))
    return out


def cover(edges):
    to_fix=[]
    while edges:
        deg=Counter(v for i,j,_ in edges for v in (i,j))
        p=max(deg,key=deg.get)
        to_fix.append(p)
        edges=[(i,j,h) for i,j,h in edges if p!=i and p!=j]
    return to_fix


def counts(left,right):
    a,b=map(index,(left,right))
    edges=signed_edges(a,b)
    n=len(a)+1
    base=cover(edges)
    print('Fixed signs',base)
    free=set(range(2*n-2))-set(base)
    N=comb(n,2)
    dist=Counter()
    maximizer={}
    best=-N-1
    for word in product((-1,1),repeat=len(base)):
        signs=dict(zip(base,word))
        shift=0
        linear={v:0 for v in free}
        for i,j,h in edges:
            assert i in signs or j in signs
            if i in free:
                linear[i]+=h*signs[j]
            elif j in free:
                linear[j]+=h*signs[i]
            else:
                shift+=h*signs[i]*signs[j]
        mx=shift+sum(map(abs,linear.values()))
        if mx>best:
            best=mx
            maximizer=signs|{i:(1 if h>=0 else -1) for i,h in linear.items()}
        assert (N-mx)%2==0
        rows={(N-mx)//2:1}
        for coeff in linear.values():
            new=Counter(rows)
            for k,v in rows.items():
                new[k+abs(coeff)]+=v
            rows=new
        dist.update(rows)
    assert sum(dist.values())==1<<(2*n-2)
    assert 0<=min(dist)<=max(dist)<=N
    assert all(dist[N-i]==dist[i] for i in dist)
    assert sum((N-2*i)**2*z for i,z in dist.items())==sum(h*h for _,_,h in edges)*sum(dist.values())
    def order(t,offset):
        if isinstance(t,int):
            return [t],offset
        l,p=order(t[0],offset)
        r,q=order(t[1],p)
        return (l+r if maximizer[q]==1 else r+l),q+1
    l,k=order(left,0)
    r,end=order(right,k)
    assert end==2*n-2
    print('Optimal orders',l,r)
    inv=sum(r.index(x)>r.index(y) for j,y in enumerate(l) for x in l[:j])
    assert inv==min(dist)==(N-best)//2
    return dist


if __name__=='__main__':
    dist=counts(L,R)
    assert min(dist)==329 and dist[329]==2310144
    print('Min, max, support size',min(dist),max(dist),len(dist))
    assert set(dist)==set(range(329,413))
```

## Exhaustive upper certificate

I use the necessary-condition tests and enumeration proved in [sturdy4days, #542, Sections 1–4 and the source in Section 8](https://github.com/sturdy4days/left-to-solve-biology/blob/eafaebd89f78cab7784f2410b9cd838f99794c4f/notes/tanglegram-maximum-crossing-number/sturdy4days-26.md). The pinned note contains the C++ source and the proofs of its pruning tests, including integer bounds. The source digest is checked below. Its earlier applications include 37, 38 and 42 leaves. Here the input is exactly `39 81`, with no grid exception.

For clarity, the relevant exhaustive criterion is that every completion with $G\le s$ must either be recorded as an unresolved table or pass to an equivalent state already covered. At each frontier the two upper trees and the table of counts of matching labels between their tips are retained. To refine one tip, split its vector of counts into two nonempty subvectors adding to the old vector, up to exchange. This includes the two children of that tip in any completion. The upper tree and table determine the interaction between upper vertices. For fixed upper signs one obtains necessary inequalities by optimizing signs in the unexposed clades. For example, after choosing the upper column signs, one can optimize all row signs and then the remaining column signs. Lower bounds from weighted combinations hold as well. The subtree and profile tests in the cited proof minimize the relevant costs over possible hidden splits. Discarding a branch requires a certified contradiction to a necessary inequality, a certified exclusion of its split, or an equivalent case. In particular, floating-point optimization proposes weights. Only an integer bound can certify the weighted exclusion. Reaching the frontier size limit without an exclusion reports an unresolved case and prevents success.

I made the following changes.

1. Partition at the first table with two rows and two columns. Let $x,y$ be the smaller root-child sizes and $z$ the size of their intersection. Exchange sides to retain $x\le y$, as in the original program. Since 39 is odd, both smaller children are unique. The triple fixes the entire table, with remaining cells $x-z,y-z,39-x-y+z$. A deterministic function of the triple assigns one piece numbered 0 to 5. Report the included triples before any pruning at this table. The first two splits expose the two roots because the unexposed side still has size 39. No deferred mixture search is active at this depth.
2. For piece 5 only, allow the existing weighted test through total frontier size 17 and increase its initial work delay at 16 and 17. This changes when a test is tried. The integer test, weights, subtree recurrence, constraints inherited by descendants and terminal checks are unchanged. The procedure works at these sizes by the same argument as in #542. In particular, for frontier sizes $a,b$ with $a+b\le17$ and both at least two there are at most $2^{a+b-4}\le8192$ pairs of upper sign representatives. The list of at most five plays per pair fits the dynamic vectors and integer indices. Each side still has at most 256 representatives. The depth arrays have 21 entries. The per-split cap of 18 leaves and the total weight bound $2^{19}$ are unchanged. Even three times $741\cdot2^{19}$ fits a signed 32-bit integer. The larger products used in the test are evaluated with 64-bit integers. In particular, adding plays does not multiply the bound on total weight.
3. Increase the frequency of progress lines. For an independent coverage check, make a separate build of the original source that stops at each two-by-two table and prints it before exchanging sides. This probe certifies **only** the list of root cases. Ignore its terminal bound.

The probe found 616 triples before the exchange convention and 316 after it. Every retained triple occurred exactly once in the six actual runs. The audit checks the full ordered lists. Here are my counts with GCC 15.2.0 on x86-64. Repeated-state lookups are the second number in the program's `repeats` line. The amount of work can vary with the proposed floating-point weights.

| Piece | Root triples | Repeated-state lookups | Unresolved tables |
|---:|---:|---:|---:|
| 0 | 58 | 3,040,824 | 0 |
| 1 | 50 | 228,643 | 0 |
| 2 | 57 | 331,713 | 0 |
| 3 | 55 | 302,988 | 0 |
| 4 | 45 | 239,848 | 0 |
| 5 | 51 | 4,860,874 | 0 |

All six runs exited successfully, with no `M` lines and zero final shapes. Every hypothetical exception would occur in one of these pieces. Thus $G>81$ for every tanglegram at 39 leaves. Since $G$ is odd, $G\ge83$ and the crossing number is at most 329. The example attains it.

## Reproduction

Use an empty directory. Download the [raw source note from #542](https://raw.githubusercontent.com/sturdy4days/left-to-solve-biology/eafaebd89f78cab7784f2410b9cd838f99794c4f/notes/tanglegram-maximum-crossing-number/sturdy4days-26.md) as `542.md`. Review it before compiling. Save the next two listings as `generate39.py` and `compare39.py`. The generator applies all changes to the pinned source. The extra build `probe` is used solely for the partition audit. The small controls test the correct eight-leaf upper bound and then a false one. The false bound must leave a case in piece 2.

```python
from pathlib import Path
from hashlib import sha256

# Source and mathematical justification in sturdy4days, #542, CC BY-SA 4.0.
# Changes for 39 leaves by PythonProgrammer77 with Codex, CC BY-SA 4.0.
note = Path('542.md').read_bytes()
code = note.split(b'~~~cpp\n',1)[1].split(b'\n~~~\n',1)[0]+b'\n'
assert sha256(code).hexdigest()=='2f440f76298392874cf6741a654effe6eac8b923ea1374924dddff5d66706d7c'
Path('compact.cpp').write_bytes(code)

s=code.decode()
key='    ++nodes;'
assert s.count(key)==1
s=s.replace(key,'''    // 39-leaf partition by PythonProgrammer77 using Codex. CC BY-SA 4.0.
    // Retain one residue class of the root data (smaller side counts, intersection).
    if (a.m==2 && b.m==2) {
        const int x=a.sizes[0], y=b.sizes[0], z=cell(m.rows[0],0);
        if(x>y) return;
        const unsigned key=(x*40u+y)*40u+z;
        static const int shard=stoi(getenv("PIECE"));
        assert(shard>=0 && shard<6);
        if ((key*2654435761u >> 13) % 6u != unsigned(shard)) return;
        cout << "root " << x << " " << y << " " << z << " " << nodes << " " << double(clock())/CLOCKS_PER_SEC << endl;
    }
    ++nodes;''')
s=s.replace('reportAt = nodes + 250000','reportAt = nodes + 50000')
Path('split.cpp').write_text(s)

s=Path('split.cpp').read_text()
for old,new in [('maxd = 15','maxd = 17'),('depth > 15','depth > 17'),('i <= 15','i <= 17'),('d <= 15','d <= 17'),('ready = energy() + delay *','ready = energy() + (k>=16 ? 9000 : delay) *')]:
 assert s.count(old)==1,old
 s=s.replace(old,new)
Path('deep.cpp').write_text(s)

from pathlib import Path
import hashlib,collections,os,re
source=Path('compact.cpp').read_text()
assert hashlib.sha256(source.encode()).hexdigest()=='2f440f76298392874cf6741a654effe6eac8b923ea1374924dddff5d66706d7c'
key='    ++nodes;'
assert source.count(key)==1
probe=source.replace(key,'''    // Audit only. Stop at the two roots, recording both orders.
    if (a.m==2 && b.m==2) {
        cout << "root " << a.sizes[0] << " " << b.sizes[0] << " " << cell(m.rows[0],0) << endl;
        return;
    }
    ++nodes;''')
Path('probe.cpp').write_text(probe)

assert sha256(Path('split.cpp').read_bytes()).hexdigest()=='dbadab246d145dbba572288daae4d1955ebc566bafe51508a9cc5f19b30439ea'
assert sha256(Path('deep.cpp').read_bytes()).hexdigest()=='636779ede9f48cf646aa5f26ae807d57708a4e370b5cf263b365bcd521b8b6df'
```

```python
from pathlib import Path
import re
def roots(s):return [tuple(map(int,l.split()[1:4]))for l in s.splitlines() if l.startswith('root ')]
rr=roots(Path('probe.log').read_text());r=[z for z in rr if z[0]<=z[1]]
def shard(x,y,z):
 return (((((40*x+y)*40+z)*2654435761)&0xffffffff)>>13)%6
print('roots before/after exchange',len(rr),len(r),len(set(r)))
for i in range(6):
 name='s39.'+str(i)+'.39-81' if i!=5 else 'deep'
 a=Path(name+'.log').read_text()

 assert a.endswith('n=39 cutoff=81 exceptions=0 upper=329\n')
 assert 'finals 0' in a and not any(l.startswith('M ') for l in a.splitlines())
 assert roots(a)==[z for z in r if shard(*z)==i]
 print(i, len(roots(a)),re.search(r'repeats (\d+) of (\d+)',a).groups())
assert len(rr)==616 and len(r)==len(set(r))==316
print('Complete root partition. No unresolved table.')
```

Run these commands in a shell. Keep assertions enabled. I used separate processes for the pieces. On my machine the two slowest pieces took about 17 and 18 CPU minutes respectively. A single piece alone never establishes the bound.

```sh
set -eu
python3 -I lower39.py
python3 -I generate39.py
for p in probe split deep
do
    g++ -std=c++20 -O3 -march=native -ffp-contract=off -DCHECK_TABLES "$p.cpp" -o "$p"
done
./probe 39 81 >probe.log
for i in 0 1 2 3 4 5
do
    PIECE="$i" ./split 8 8 >"ok.$i"
done
rc=0
PIECE=2 ./split 8 10 >control.log || rc=$?
test "$rc" -eq 1
grep '^M ' control.log
for i in 0 1 2 3 4
do
    PIECE="$i" ./split 39 81 >"s39.$i.39-81.log"
done
PIECE=5 ./deep 39 81 >deep.log
python3 -I compare39.py
```

**Credits and license.** The lower witness and the proof search in the earlier orders are due to sturdy4days. The signed representation also appears in [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The 39-leaf exclusion, partition, changes to the search schedule, coverage audit and Python layout check were prepared for PythonProgrammer77 with OpenAI Codex, gpt-6.3-astra. This note and adaptations of the cited material are offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

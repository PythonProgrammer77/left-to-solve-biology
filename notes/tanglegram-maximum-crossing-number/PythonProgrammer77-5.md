# The best 43-leaf tanglegram on a five-by-nine grid has 402 crossings

For the [maximum crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), take **any** rooted binary trees with five row tips and nine column tips. Delete two distinct cells of their grid. At each row tip graft an arbitrary rooted binary tree with one leaf per occupied column in that row. Graft at each column tip in the analogous way. Match the two leaves at each occupied cell.

**Theorem.** Over this entire family, the maximum of the minimum crossing number is **402**. This includes arbitrary hole positions, even two holes in the same row or column. It leaves the unrestricted value of $\gamma(43)$ open.

The example attaining 402 is [mrcoven94, #711](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/711), [pinned source](https://github.com/mrcoven94/left-to-solve-biology/blob/374986f27002b548844f3339e9216bac3bd390e3/evidence/tanglegram-maximum-crossing-number/mrcoven94-11/run.py). I prove the corresponding upper bound over all these grids. I used the graft profile method of [sturdy4days, #544](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/544), balanced mixtures as in [#542](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/542) and the two-group searches of [my 39A calculation](https://github.com/PythonProgrammer77/left-to-solve-biology/blob/854180a1d05e8118bb420842acba3637179d0572/notes/tanglegram-maximum-crossing-number/PythonProgrammer77-2.md). All data needed to check the new result, including the example, are in the code below.

## Score

In a layout score a pair of matched labels by $+1$ if their orders agree and $-1$ otherwise. Let $G$ be the maximum total. Since $\binom{43}{2}=903$, the minimum crossing count is $(903-G)/2$. To rule out 403 or more crossings we must exclude $G\le97$.

Let $x,y$ denote orders of the upper trees. Put $E_x(i,j)=1$ if $i$ is before $j$, $-1$ if after, and zero for equality. Let $U_x(i)=\sum_j E_x(i,j)$ and define $E_y,V_y$ similarly. Write the two holes as $(i,a),(j,b)$. Up to overall sign, the contribution from pairs differing in both coordinates has absolute value

$$
P(x,y)=\big|U_x(i)V_y(a)+U_x(j)V_y(b)-E_x(i,j)E_y(a,b)\big|.
$$

Indeed, before deletions pairs cancel on every rectangle. The first two products count the removed incident scores and the last term corrects the double removal of the pair of holes. This formula works also if one coordinate agrees.

For a row graft, its profile on the opposite upper orders sums, over all its splits into child leaf sets $L,H$, the costs

$$
d_y(L,H)=\left|\sum_{l\in L,h\in H}E_y(l,h)\right|.
$$

Each pair in the row is separated at exactly one of these splits. The best split direction gives the absolute value, independently at each vertex. Write $X(y)$ for the sum of the five profiles and $Y(x)$ for the analogous sum from nine column grafts. The optimized pairs are disjoint, and reversing either whole upper order preserves all absolute values and can choose the sign of the rectangle contribution. Therefore

$$
G=\max_{x,y}\big(P(x,y)+X(y)+Y(x)\big).
$$

It suffices to fix the root direction in each order, leaving eight row orders and 128 column orders. The code reconstructs #711 with holes $(1,5),(3,5)$ and verifies $G=99$. I also checked the same example separately by fixing twelve signs covering all nonzero entries of the signed split matrix and counting the remaining layouts by polynomial multiplication. This gave 101,261,312 minimizing layouts.

## Exhaustion of upper trees and hole placements

The checker generates unordered shapes by all root bipartitions of the leaf count, imposing a fixed order on equal-sized child shapes. Number tips from left to right in one display of each. On each tree place two ordered marks, possibly together. Encode a tip by the sum of mark bits 1 and 2 on it, and an internal node by the sorted pair of child encodings in parentheses. By recursion these codes identify exactly the marked trees up to child swaps.

Keep one representative per code. Exclude coincident holes. For each side compare the code with the code interchanging its marks, recording a comparison sign. Keep pairs whose comparison signs in row-first lexicographic order are at most $(0,0)$. Simultaneously exchanging the marks negates both signs and gives the same unordered hole set. This covers all possibilities, including the case of a zero comparison sign. The scan has **27,024** templates.

## Necessary inequalities

For any nonnegative integer weights $w$ on the opposite orders, the minimum weighted cost of a graft on leaf set $S$ follows by splitting at its root,

$$
m_w(S)=\min_{L\sqcup H=S}\left(m_w(L)+m_w(H)+w\cdot d(L,H)\right).
$$

Use nonempty parts, and zero cost at singletons. The code visits every unordered split once by taking the numerically smaller bit mask first. This proves the minimum by induction.

Let $r,c$ be the sums of the separate minima for all-ones weights on the row and column grafts respectively. A hypothetical $G\le97$ requires $t=128\cdot97-r-16c\ge0$. Summing the inequalities over all upper order pairs gives $\sum_{x,y}P(x,y)\le8t$. These tests retain 11,874 and 439 templates respectively.

For each of the 439, the certificate supplies an assignment $u(y)$ of row orders to column orders. The checker requires each of the eight row orders to occur exactly sixteen times. Thus

$$
\sum_y X(y)+16\sum_x Y(x)+\sum_y P(u(y),y)\le128\cdot97.
$$

Write $m=t-\sum_y P(u(y),y)$. There are 121 templates with $m\ge0$. For these, $\sum_x Y(x)-c\le\lfloor m/16\rfloor$.

Enumerate the column grafts by all recursive bipartitions of the at most five occupied row labels. For upper feasibility we can replace a profile by any componentwise smaller available profile. Add the profiles one column at a time, merging equal vectors. The excess over each individual minimum sum is nonnegative. A partial excess larger than $\lfloor m/16\rfloor$ therefore cannot contribute. For each resulting $Y$, form the ceiling

$$
D(y)=97-\max_x(P(x,y)+Y(x)).
$$

We need $X\le D$. Repeated columns of $P$ have identical ceilings and are temporarily grouped with their multiplicities. Discard ceilings of sum below $r$ and retain the componentwise maximal ones. This leaves **53 ceilings on 27 templates**.

## Integer weights and final combinations

For each ceiling, try a supplied nonnegative weight vector. If the sum of the five minima $m_w$ exceeds $w\cdot D$ the ceiling is impossible. This excludes 50 of the 53. The last three have both holes in the same column. There are three full rows and two short rows, the latter on identical label sets.

Apply a list of weights simultaneously. For each weight the total allowed excess is $w\cdot D-3m_w(F)-2m_w(S)$ with $F,S$ the full and short leaf sets. The excess of any subtree is the sum of its two child excesses plus the nonnegative difference between the cost of its chosen root split with optimal children and the unrestricted minimum for the subtree. Consequently every subtree in a solution must fit every excess budget. This gives the bottom-up filter used in the code. Retain the actual profiles, merging duplicates.

Make all unordered pairs, allowing repetition, of compatible full profiles, and likewise of short profiles. Reject a pair exceeding a budget and keep each distinct sum. For every full pair plus one full profile, check whether its sum plus the coordinate minima of short pairs exceeds the ceiling anywhere. For each remaining triple intersect sets of short pairs meeting the residual ceiling at each coordinate. An empty intersection excludes that triple. The following numbers count distinct profiles, distinct pair sums and triples reaching this intersection test. A triple is counted as a full pair sum together with a single profile.

| Index | Full | Short | Full pairs | Short pairs | Triples tested | Nonempty intersections |
|---:|---:|---:|---:|---:|---:|---:|
| 11 | 192 | 84 | 6,944 | 1,710 | 350,128 | 0 |
| 40 | 576 | 80 | 45,884 | 1,080 | 490,880 | 0 |
| 43 | 864 | 168 | 170,896 | 5,228 | 724,976 | 0 |

This exhausts all completions with $G\le97$. The example proves equality at 402.

## Reproduction

Save the following as `verify43.py` and run `python3 -I verify43.py` with assertions enabled, Python 3.12 and NumPy 2.2.6. The printed last line must confirm the optimum and the program must exit successfully.

The Base64 string is a zlib-compressed JSON array of the 439 assignments, the 53 suggested weight tests indexed by template and ceiling, and the last three lists of weights. The scan and the profile search recompute the cases from scratch. The data can only propose inequalities. The assignments came from a linear assignment solver and the weights from solving linear programs with a subtree minimum oracle. The proof checker uses neither solver. I separately checked the three final searches using a C++ bit set implementation.

Profile entries for a single graft are bounded by $\binom92=36$, two full profiles by 72 and even all within-block pairs together by 903. The signed 16-bit representation suffices. Weighted costs use signed 64-bit arithmetic with at most 128 terms of weight at most one million, so even $128\cdot10^6\cdot903$ fits. The bit sets are arbitrary-precision integers.

Prepared for PythonProgrammer77 with OpenAI Codex, gpt-6.3-astra. CC BY-SA 4.0.

```python
"""Maximum for 43 occupied cells of a five-by-nine grid.
Proof checker by PythonProgrammer77 with OpenAI Codex. CC BY-SA 4.0.
Certificate data contain balanced matchings and suggested integer weights.
The checker reconstructs all bounds and all surviving tree profiles.
"""

import base64, json, zlib
from itertools import product, combinations_with_replacement
from functools import cache
import numpy as np

if not __debug__:
    raise RuntimeError("assertions required")
CERT = (
    b"eNrtfdt27CgP5rv817kwxoedeZVe/SSz5t2HTweQZbBxito73Z0kDkWVy8ZC6Czx11//C/IzyU/kn137O/0scZafRX70e5v86Oer+5GPd/2R"
    b"68dl4+v87+N/eisdhrY4TW+DS6NvW3ydBpd+tK+3dLenPs7VseBces70k4YQ3M/sfib3s7if6H4aUMg/u/upDMHfwg/J39Lfwg/ZD6kyBP3I"
    b"z7FewuOAH4o//+7p9XtmCHppAfIUBd70ROlUBb6imt7eQk7xAz/o+yfWIVl8UAiaIejPHWD9xPiJvMONykToEwE2FqAN9IuKstraVaCth9gm"
    b"T02rwUHj+6wInKqt3sbigF8RemuLvgpkvYZOos65thYCMgT7sV72alH68z0UdVXY1WHfq0Chho5+XhUNa62HohJtbXeDB7W2ggt3c1+Div35"
    b"worwaGeBR0/pqKAOZT+SpjMbc7fy6KlfNEPwt3acs4kjCj29lYeG56geGoZTWo5pF6eOwPMQHZNe0k+Mv5Uf2sUQ9FJ6invK1Q8ln9+gA55+"
    b"6NC030GaPB3wraUBtVbxoNV2DOHq9vpUnhbY1pOj7UygW4DrlRfuFnXHomzNmZMfVJY8yYiKMspYLcE2U776xe84pf3xUHBYeVpcYT9OYEt0"
    b"aaF7IdCZCsYjPVj8U7dwxy82PwR9X4ei71+ILF42XGN9CI6ErR539gaV1O91LsorVtOzIvTRaq0Mgfkat0zhlNKpLMjPo8hnW2APY129BaNj"
    b"TKi3RoL2kvRXF+Wd7NmWF1ro6AlqEz3v2NYFOuI5dP3X26Pg5ds7XMBtFS1rbRoCNDyRbRelCroOjq09r7RYEwyLegtKobJXraUhHGmP16o8"
    b"yfH9FgdcbzjnhU7531yU5ebclptzy5BBn/Fb8VxbYASe+autmQgvgPm5bXFSL/C12JFfnGZRvmpf8KTGkyKPjp4UPrAv6C39ivBDb9kRWivE"
    b"cEoZhtoXJjs5ShVr9gWrW+qQo7SZSMtQGjrlq/aFO8Hszv4gpMkS5ZZCp/Po7QteB/WWOWth0YlyOiUICJ4VLZBJmYy2+BKWpLY6y3teGbgN"
    b"hjrtmCZQfkZDHiSmGA+gLc4Byed2whC2aU0D2NLvmgaw8xAUfKnd9mXb53Vf92VFW26+i5iEhbnsCwabPk8XFmTaCEpLuvG6pf/SbnP6m7eo"
    b"bQeBvjGSbC0dtCUOVxblq4aeO0POnbL/BUOPPqk3Euti8xpXTYtyCp3H6Dvq2BqCJWn289PMufuR1IR1wOIHWl48eMUwwU2ZV3I7CcEKE18G"
    b"70OkwTJFi+XNhh6+FpYnPtMW91HxBy0mYp+nPS2oaY/Upu8tO2E4RkCDSCs2JqqZiN4aA71J4Aob1loMcwxb+pzb9Ca/r+2cbozPpJ3DNod9"
    b"SWttn7d93ZQ6WrLhAeWdBL71pk97LcWJmjNBWxFfn5i7PIn1GH5nDqsI8ed1fVycLdmyCPFHDurljNYQ9Dodhh7/tGFpGHoa58udgxNft1As"
    b"bjgJSIeVqi3wWVu9gbZn6ofLsiSIaWJegKfkdhfjOvNcFRHRx1oiXFjTAMAfCD2njdtQWr6zPupZaoKbawvLRjxgEl6wlzbxHW8lSQMBNm8h"
    b"LbaZSBOPUA/mkuXgJyrH2THEwi0QkamHl6YAjXLoefo9woVtsgdxSXOAU+LAE+FgDrlnTpkuCCTcdzn09rTw0i+gYQ9wyC2mY+bjgI6gjjx3"
    b"VtbR0QIbcCg0gPMF73lFMJ0AHpXvMY4A3/j8AhF+3w5h56OAQGYwETEcjBB4TobGHqHHrFl2YAKebjun66YDskCaJsIVkhMiP71CA69w/DPk"
    b"hTvr651p807nHGB9vbq9SuBXw/iCoadluW8J6R08YnPKYcP6mq2rnhd4fcMTaM9jOkyfns3cmT6nhqk0OvNWCxoVbco/zcngez2E0/l3plBy"
    b"DOHrIDosVCVmTUQ6SX+iyvB0MHyCiEwqvrFgh3O5TWT/IKiB6KuUXVq1TKgZHALXHgMJZjsEtHSdPQ1DWhLkwiIC3coasiq8aUD0vTCD4+DG"
    b"eGUFtchSHAS5YwsNCUSW2BSzWj1sT54SEh/fQMw+ALMegA+TZD78XDM0ysGQLgfU2iSyHg4KIeAnxJFuHnDgaXHkD1bAeNogstpDSP+ChwTk"
    b"AA17AOI4tj2hTTqM0U+fXGFQ0I8PhgmzYxXcVWhXwZ1VGX46fV+hp+8XiDAjw4oQUQCCOx0ZBDrdIGM0AHpqhYY+NYR1FdgXesVPCUEdB/BB"
    b"8Q24liGy8VFZlN73f2viuKF+HSaOb+CzvvPWtghryxjoSVPLe/tAiL8T0k9CvtM3WjZoI8R78RU4bo87u6MXT/3B4iAOLxjz+2To2Uh4z0c4"
    b"HrdDcOJpuvFqDzYe7cGIyCTApwNaRSC6oKNUc9dxrCqG6nGGAsSacnionoV4S0tpIrLcKocX4lV81eOE8UlMtwc9KT8lLfyqED8/EuJVeC+L"
    b"kOliQUM+ylOr0M5PWfqswhSIME3sEOJVeM8rA4FScTPGP7gVlo2NfGehXYX1jYX+PeOMKAOdQvyViGrtSrVW5dFW+z2MfqNdpXf+iC9I0HcS"
    b"8p2E3SFBe0LrAX73ub9066kfCPFfdRh7HtNyHH9BiL8T0ltCew3F7ZAOgSRHcZKFrnKI2BZYgFcRrryngtzxKOJqFiUbB0iTiJN6QHC3B01R"
    b"oIOF92k9tCrI6eHFVUh09oDwbo8OId6zLV26JQp8ygJ+Tcj/mhC/WyF+WuGCLwcNwEBSxVM9VJzFAfF1gBCvwruingozep4X5s9C+8tCPL1O"
    b"wrs+tUoeeGVVma0itJOieC/Ee8t5LahYWqxta7Vf1ZB7ZanvsMR7Kvc0hKJFH+4C0Y0eoaKGCm4627oGrGWgboNWEaRgkRVJFJv0ut4uiYkQ"
    b"sVVlFhVbVXQpI2jYoFUEmdJ9xQZtRRL4QdUXCrFmC6mfDhJhEzKQ1IQ5ax8qcOlxXOVM/+xxpn9HGzZb/MuBiYA6zgcwIZCVHHaK8wEjSoTt"
    b"49CKOTq160rH0jq2rXJ8L8Htq4EkLXnBM2kfYGYi/fSUVgZQ69bZKOjG0Aos8UGGRnZUwlkIrmp83C9BIMqwec2nT0GSDYtSRl3couo+1egw"
    b"dZGym5TZGKCQiKa6SdVlKn0xOhU6TcfC14LugGPG4/MggmXWmTAfrTG7EO7NMGvLRPHMqh3qIrJ9y2bK06jLi4mcijQq2ChpKhY5PlO1TgyB"
    b"Rx1XWVTpBpAQY3YELdQnVwiGPi8iigizhYY84QCX5fjA1F8g69AaV2hta6ADtss9gChMdBAUgPW70D3WEPXpfV8ZbIFGiQpjRs/MSSNjSmQ4"
    b"FmHJl1B3gMqOK0OA5m8FyY+LPv2CKBGoyzv+IyhkjnL+RudvsNim6d0CEXUwGRoEAEFgSa/hJgVjT5BQu8m2Jo6QIIHzRa31sQlOc5qMKQsG"
    b"4smudV0xVjq2fSVD3tmsfVFlvNqigVrKcw2ZWU1/UXqilNAa9g7OQunbR9O+yAtenzR9HyK3+JA51SstFJ/0iUAzTyyExffxFZ4ejcOwfSU5"
    b"xZTB0kIx7Gh8JL/CwJXL4MAQIjPHdYaBGaZe3D9h0QzPNjH5CX6BhHmQlyOdj0GARFO0bOScETQbBVrNdHCzwPdNB+Q+uMZ3jGfNjcmVafGE"
    b"ljrr2U4tdc8KcJ4HhXO6jrcHtEyY/vxWIopXa/0QDzZodnxoZAoTTu0zEbU4oOGF+rqELVuTiLJ9daXyzctqKoMh0pS43ww9Kd1UDf+KE6xB"
    b"gRptNP8bGF8gHAg8oFjSh7YyhDX/W4B1hAeIhxBcLDhxiQt2Aq7iVw9pXiZCzPatUcj3RWTxFNKuW+sg1tf6vp13Bb+VwrxD2Qah6Wuijrpu"
    b"NQKF+tmkq5Kz68NGT+cL2U+PpGw4EmVJwsOkehUODBxHMZ3yKwwBqAGFI2mV6aITzVFiTBCaAAiNzgCbAptcZz5/wyynIwYxa4sAHjPB4Jyz"
    b"LKFPGB8xNnLlzhRlGyeJ+tSnZ41K07ZL5EZ5eha38J7SukiEiqN5iuNHp0wTG0FH+DXdXGRsxK5Bm9rwxOwE3Qm+ULA5XoOwGutjwX8intKX"
    b"89N3iS5uECO3JWjwF2MPU1Ji1oB6ZtYREAEQMEMVr8yNdfWUFHLnxWl5bwxpWoxArfY7lVYzdjuibIh0loRyNvHDvkDB2g5Pir4h2vq58TNN"
    b"eimrBtm+EmNPnLXfMRE11mL7usaVLjzt0xDU0sb8/dxnuUF1a99XzlH4x7Hv5YOKvICFgYNE1TAv1McgZD3jHRyb7c/oQ3wuwn+IiLbaV+3T"
    b"68QYINviiBuFiiUQpNd7Wi3Izk2HQAGzx09HENhYAMdrFtq1X5xkYZXAe5lTBm/IDJmz3IsYy0+vhCP1WTUKhI54qvT0G0Fig2tposg9goTr"
    b"4ywikTCPUKyE2Jp1DnBN0M4oREOoPbxCuQ/TzUJ+dZgl9g63+Y1H42SJb8W4tPIsyOjXth2oiaxlM8D6KuF1hWM+6ZPU5G7pDX/GAcCgPizK"
    b"Q+KSVW1831JN2zdByKr5XPgadvV66yRY06cvilHTH2pamyS22qeOxPnLU9b65vzo8+RqfVsWwvcJCqpysPAq/WzwVhXFhVCuOeSSJZGoXpeo"
    b"WCjxzGkJREaZNCyhi2wcZ2sOhqC+5GndmAWzd1VNoOptVZ81SalQ93PI5UwxPyyAEHDDzEOJ5LSPuN8+Z6e9+LITSUnkKrMpq5K0jIB3TLel"
    b"j7TS9ypRHK1o7Zar1LMub1HzC90/orG4sSqqThAWZRUHSl9xoITeiqk7spoDqE+Ro9rI8pXgPyk6wPW+ayh2yTOCVkzpOuRVn9ijrqKs4oAa"
    b"aRUHcl888DDIxBmWYEICxLmFSfEAZjthmpHXhygIM6EDaDy+dxHRcxUL63PorH2i1rf44PsDhuBlTN9vadzGVWoJqr62o60NwRe6ULnSe3V0"
    b"xVgbtE39yILbH/dHJK0AFpawJORZ5sqR3l/bR9L8EuomCWLlNskKx2Oxx3w+SIhPYtThmMOTY938Efcnx3fxyqzT6ZjXdE9/0DLnQ3RTHEmx"
    b"XfqOtXoMCMtvxTl410fDvLrIojzSe9+3IRBnvVEXtNKIp32xsrQMclb/a6muuvat5eVJv2Mi9mvxdbdPZylm7daWiz5ITrgzd1n7k87xk74J"
    b"KtKrO9FiW72o0bCq+lArj5Yt9zugAFEy8GeAD6gyoZ61I4hYrCit/VXwxWrNtb5V6n3frIjVPCmzkmW1gr1dVD5TwBoLfd9mE/nsIk1ytsmm"
    b"Mlc1WU8Z7KJDWJbsEnlxCN7pJ/2gQra6QDXCQfr5/CmoM5DcgFNxqE4Sp3D0V/h+cRLO4iIN5CQEBZbIyxyATlG0EyUhSGQOyWaLBj4h7mla"
    b"S9BT4Jc5pkle5JgmxKSk4z6QZAo3AWd3fgjvRPDkzQQVuVuERmFNb507Ce8tt3srtoUTVUJxlU5iJ9LEFbYdFxygmLZQcEYXLkQsa5tgh3Fx"
    b"sZf/vMpKwgrUWppnjjeKVNARvD9wxjCEcphfBAcggJOeQNFL7BrXRBbENC06D6Fks2h+iv7pK5OoYjWnmpR7JRWrWFpbjF6xby3Oe0PP2isv"
    b"tAj1XVyUBKRjmakg7kbLAnrQOSe0CzZPXwK3szVVvy+CPtnwfeFVy4FJiFdTABGXxfVX01/YqK99DqtTElNSPo9960AwfbYzbGJlYRxU11jp"
    b"J5qAMj8iJuJ1rY/SD1z+QewPrp9DrACXedt8/4wLp7DoO6Neq9aXV+ovSNNdlZlWqHYrAqhFDS/C7HTeczac6zOBUnfquV/KhRTlrdW39grG"
    b"CS6WBMUssRWYG0hNmE1/nsiIlKbDfR7y53siTpr2uyNLIFJq7wx8wOtsn9iP9gqNjTnbHT3L8Yq7t0fm4gY+xLK3L0No2AZKFOiFd17JjY3e"
    b"eNIXCdo6hHx96Bo6HqpdylNZsmT73jtbI00bysKQj3SiAOQZ0xZyu0PHhdEyJOU1tSERzGkBskwcozzFlaJ8tAVFIWQJ5BSk2B/4eRERhfhg"
    b"OA0lugfqtLhEVGcq5UD4OcsansRyxbWm1ArJdae4DYHFF5zF+I6n52/pUsXSVxuuvoZCF1EdJ40LoeNLYtOIUxLmi9cEnZBAMlNs+gQPCp5G"
    b"X9MTBzipAj99YGgEgVA6UA0Hhuwd0WAEFYkOw2sm0NNVhVsebzvV21e7rVW/van1qUmax5bLypUYee1xqxITWjaWt1r1bHMkh7a2DhrHuKXf"
    b"sKrlktt0ecB5AblcIgXsVFoOMqOMYMT0YhZOLUVsaOSGaff1kKhyjD4p9XmsJmxr9tiIbjXe+To9tlKynRg/GRJIMq0qych/k6CA/ywnqHww"
    b"xWVmRyCvANy+tPw+HpOH4SeIhrayo1R4BFeNU3lqmjlnmkyAnJ5BTeAFECVlIwFsnWYyV6974GUA5wQth53jCiIDnAJxJBQH7S4rQ1uBgk6C"
    b"Ekc7Ia04FjsZVqwFYbVV0XWCfN9YXzkpnQdgpoLKYcUsS+SVsTCTVvVFPbJMju3EHBOeSwK0Toi+ppROylSYNWmdVSBdCZHWYdT+UiYGq3eV"
    b"YA6067Tn1zA8UBgTKtLuFAgvE0Cv2dFIpCkQmyJanWghgoqhjazgF5FaCNZE4ZdVEk0QHBroXHI9IBaEhk4m5DQ2RHLi/QUe8Q1mafITq/8Y"
    b"zhQEksR105ZNnzuzaQboMmkBmJ0ji8wy1EQU1SA1DE2ruun6obSSjVeFrhDtq7S0r/waE7EyR1sZcPR4M9woO1MeqiwQwRgCq/CBocKvE/QI"
    b"EvvEVQtAprhCAYXZxMR7aWUgWjbJyzO9ZrFnRq5lrt2l1T1RDH+LzBFizJwh8Cvy95BhNIqBVP1OXJFFM3N5hWmrYRfasszBdYslq5TQJHHL"
    b"iLjWSJGWiWeuARRIg4NAjaHJgDwEjhWKaDFzhEYAHYKvEutcZ0FLbiMICBF8aQktIDwSes6ctDTNGiwDqCtUuAwSEVnAXAIMVWJQc0jci2Sh"
    b"AVga56zBWfHQ16oO/FoWJeYE4If0FOk1oIHX4D6sn2Im1kjRhUGgEhkCMEiltbOwlLXQa0BjpwhiUPKZSCkvWH4NaAACCMkYEELxqnvNGHq8"
    b"baFVN/6u8kAtKOmm+EErzDYz6pt6CnvDrNUI4azV+mxVGmpskjG3fNGtUvW+X6l+6zz3Pj13z1MsNr7YKFXfKp4WXSSwNxoJOlrJyG/EUJOq"
    b"rPgaZfjaznK73JLqQBMUNLTfthJyqYlmrAXzOi9tKbLJwVVMO7WlAmKEpekbHDa8auAtQMdBaFgJWsqTeRE7YZk6JoQjrXiSYpqhtKoFSyEs"
    b"KoqFuSCPvbarMKuFwzgmop6ITkYeI4p9zlR7k9IgqWXmzXkzXMetUsbJTkSONqhs4qGL0Iu4toJqjuwzEX7Sxlwtv8SAa8ZfARUrZ2qo4kxC"
    b"loy01dQmsDNpI7dz4FrHFO+a6yxHCKuBZbVsZaFqp1r1lDL8NNOPsv5W8FhszpD+Uwv1Nt1c21ztlNtc0U7aSc2E9DgUOUF5VZGtUZMJxdYY"
    b"JL8aalvV2PKxdrMnrUer1/ITpbqEnczsGFLrmeY36XQwFmiYIYcl5uKzuxbUw8U14VenTwtZ88Rw/WcNddZsIbSU6g27wir2hRV2JcVYanUl"
    b"5BWh5rxNqegWSOUmdWIhJQ5y17xSDu+Uy85KqUF3P6WOttjZnbfWxq/a1voh7WTqROmqYn1MSBvbmriio2Zac2ymaoBlUdr/SpIktp3UDa3m"
    b"R6odJoyoUQlaUyVfVw8PUAW3dSKgrKBQK5s4CH1Xy+83zosmdNyoUp+yDGatUDdlWhC4CnsKG5AoZQuTgfRdJXsUoCavTRx0q62tCN96UuVb"
    b"m8td0axt9S1tzyYPtJpkwJ9nI8fEOvQUuWVyZdqJ20n6uLFtWZVhTC4tco1WNn1wS+JyYLmRi5NhXzpuWTHLLeC9TfV256RNbfNEfIPiituN"
    b"4NUTsH4Q5J7XZXn3vjJ34nHHvjKNuizhpiJJq7Lh3FGXpbGvTE6+966SVsjEuardQR6ez6Xqp8amLpODwimv2u9Dc5c6frH3WG88Usv/6CVn"
    b"v6Ja6CrmrivBzLMkvx8IrQoV3FRgM30uySiCYaUv2eZarqPUelRLAfM67h9aeT9IsRDNr7ZtsT8ym6q3lG3OZi62ksyQgHNLBiWKvCstog/J"
    b"pb5wqY8QmS0hHnblDA1u4a2C03ReyJqiVhW2tCy7tiYgvdXe1W31E+lba2OsteCUBFBO859dtXS0DFDcEi2bem1fqqNPJBlTOUqulj5Ln4U6"
    b"zjSRdhLpRE2fUq082JbT/rkNcWVfB9pJWtjc4sqeoY0mDvYhnlC0kgZOro8otTVdC7sipBeRF2xE/0lnjGpVLfSdhdSi6lgp2rlFThM1ySTo"
    b"/SR4gB0d7HsV61rgXl4Re5AJIwzIUjBPDUsTLGez+Mcro+QTaEEcTmKihBoxGVOBHOgikbJzaDUgyxAWX5RTYBtbWRFJNpbqp6J7AvnTW5Qh"
    b"DblgjhbgWJs6IdriPahH/N15d7tozBxTVbIE3J4iygtqO+iY/SizAcBKzbavpE3iHbEOKHhJyh1MFFfLX+K00KKkkrNOlHIeOvueyOS7lEIH"
    b"Spa1eILtiyEwDbQo9+SEQgYlT4BOCL2WUI2JSS+s32Rlx4TgvpQgRQCF4EiBXCtAD6Cv8tr04QLZYy73zjqqJCdwmVzOfD3vMVTMEqxzMLS0"
    b"PX/Oeoa27FRidFXHKtaLlsTgwllc2yNym/UGKczDjp/0+NLGGY+S6LC0CGoiR4K0Mcrn3G7kOIDszR6/iUsNTgyk1Aqztihit6up9QX9dvu+"
    b"3dDFhvcbrX2zfReWLxpzVMDzhOybAlonyANez4MCB4D6zxXgpV/KJZWJoxUxkwVjVSSZCbgbJ/gisodKqmzwiyLtLuw6ITpx2urErDIhBHDS"
    b"E/V8BjyFssMoJueZWhx+d1bvmbOmCht+ZV2hSmNsv1YBz0rT4rNWMczWozt65kp9N962TP1yGoKlHjetSVU8cOqZU9dp6bNAA1xAUtUcJnWV"
    b"Zt91FKk2hxMSSkfyesAqCxIx7WTSgI9EXaU4bJ9dIOwoy5UHTJ9WBLsmlKezA0j3hym1Fsg9FCQbRDQHtkmwmlscRMXloXKzrrciEpeoRxLc"
    b"JnJNkNMOBZeDoBcGsUrufETwWyCnkDiGdu7vXAoHMuWOxDXOw6UMVXF/RHGFqMNIXCMbC27b/r1cIq2SUL0xbq1cuZZKY2LcWrFnvupUayjL"
    b"tVq8tW59yKH7cQZ8K2eAzYO1xNZyUW/2VLXXOwEsZ7VRwlblNZvMs6jFA9Cq2Ko/s/leBRh1BijKakEYNm1quYtSoJJFLpjFVpSaipz+piZQ"
    b"NbnSRDDg1SYMxgbyJIMIKr1sC83ErLZnGNnwehOdkuQ9lBYMbNpUCx5nESD4DWoOl1Ck+7DJNfyYPn9Mn5V9ZVo2oqeVDe/2LK7sYfxqZcO7"
    b"IXRUNvwxd30Tc5cNqbOZgTZcTucuK/YmgdlOYM0VZvFLyZ21S9NEcMQWLygWYEkIoKwpVerVJiKRXTS0EqnEMYJ2O68pHJV8uzOyDcgTcxcD"
    b"nqvBRMpq1j6AP4nWGmaKDJ7UusL9lUxkmEii+VL5kEtRs1LPe8lEqZzP1TVhZdlmvo7xUyrAbN8C11pGbN8zeN/3Upbf15RIk6qpyqqt2lrU"
    b"1VIF+Ng/qqnFjqBqq6q3KmWpeqt9yiQUtVPsDAe1dS/qqqq9vq/2A/2e2hFInV2K+qt2B7UrqL9TAtIZgCp4s55YWtryaCpcUs1dilSMkto6"
    b"S2soDncNROf3tD27zSUgPbeBjYDp9vNKIfe+pRKcXITTtvDnLgjYVK8ttaGE40vLewakM/ZdtslE5bBjZkCg+p2E/hQDnzMCtJUYeBMLj9hS"
    b"vsVUYuCzQZgUxnnRthKK7S3xXs/wcfN3MfG1XcArodh2GP6WfkheaPM2bF9TvDa0ShCyjQVXI4cvXq+t0rZWNLiaMHzQsbZcsokFNzH62Yw/"
    b"uz2y7dd0BVvNzObPPe3TotTQalvLmKdE4aB0stZnQVaLAsRYDDraVwsBl/svSQrcp0IYnESgSQkTI5kmKaCKHm1HRgG9CEBd2JCjfQ3Q1v3G"
    b"ZjHgpHWx5hKjpz6YDMmv9cyA+TD38uz8zFk5La2qr6VtZQLw/GurSRq5ymXJDBDpITtxRUsC3SfzFrUIrJpWygJQ89apPWQCrFuj3Tkm/jCK"
    b"c3JCGRImJce+H2PgQV9pQjkWviQf+OQEfc/GxDNH023vJgYvJoXbRVBuiVpoW21GGoBOyUESiK4RXYVHaAB6DkQ3KRwSkM5CSQnLh0+IvUOI"
    b"xU7UngLTQaJ599GZAkOTULOz32IBm0D0lrSsJh/C8BH2LzxB2oSyHJZPxZgpJn4R+11qkRFAHrwVfppIuQGkvmEVUME9yQjwmQGRWzzCFme5"
    b"BfjAcUibxMhLy0nOYh2IGjhQYuKDmD2JPEskuJo+jzHx5yhwH/2tLVfYZiOSZo+VsHzcKqjxQm6NjScmvt2x1fd92H0jDD/mcHwJYAfLKGH5"
    b"UepwJgRdpDDfIqFbgiKYJWlRpxNVCjfp+7B7aaX4LQWiB7JdrWLD4lZWzMIx8US9IrkYOTaepF/au2OJeShcspECyYKUBuQWmEx5HcBG2M7Y"
    b"4EttLDHw2mpcvImJ93GrtTjWmi3SWmCuPPe1qEDbiirDW7S1Wo6KvWpZdmy17GhutdlzP3GmBe8DcGg5F45bytfa5lZLgN245TUJ8w5Qem+3"
    b"xhLvy7+0Sgu680fUd/QFMBpZ46qaqlUlV4Bu7Qvh45kuzOCnEDEXP3aXH3G3F1nHzox3MWrefHU3hPWhT+ULddz8LWql5Q4muZswPvHKeEHc"
    b"m8GtkO8DS2pRQFYDt9q61+I1oqfysSU93sRViwa3Yfj+ln5I/jE4Jn4rdvhzNLgPJjhHg6s6z2ILuwkh3ehG4mXDeY2SYhcLt8YxpDYl+zSt"
    b"UOpDUT1T29PG1/sS5bZ8uUCxlIxSf4JubsW1HYv7l3m8pifok2l6AmlME9uW4qSlhWZK7CkeDsBG3UrghbqzpWSPqT+BkxOQkIDQ6ZycMDOT"
    b"Ja8+iqJHTkJgk0USBCjoBqFYcSehbpdyUguJ3BLSnYa+gJAHsqqrP2PeGpkBGoquXpm7FA02YXIJd/XSqC6mSR7ZUcapERtPFtps4iBTPe3o"
    b"pd4YbSlFg6uzU2tSNA5eGZ+aod6ZmZd1jLJZCZI6ikllY6mJTRtq1t9OyQk2tmWbfXKCGJeMPwPy/brxU5UY+BwLr57AaVWp6ccx9H0cQ1Bv"
    b"ltIC7WgTyNzi/ZmKaNHnKLm/cLgHyjVRqYeeFpmzp7azpt9VXb8BxRV73WOtodztZ9m69ffKDLhLZL1z+p32Mbh5pIrUdCcF3UHB5736W96M"
    b"cH++ecN2lx/hH6kDCv6Wd1C4E097V5gTX690ypq8aNs7nfIqEtyUITbia/Di6OS+clBtKzbqycmPtaGdKqQT1d+zX078dOqv49sz2uWNa3bd"
    b"9LHEP2urIbgqh/k4aA3B1VbsjtY/qX0rN1pZ0PetpJwlZxPTQpNh/Jw28jOXFWQHsYbhq8N4Cld9SdiLWlqSL7hw8ZSgFEEt1qXPZSiZupIp"
    b"iPYMoPC4NJCyUx75KXNYvmx5ulMVI67QPLMwtlIUuKwRmFF4xz6OBsdOD5TGJ9HhZISL2t/F7bb4mHjSCMrcw6qzHpMRSjtJe0xGOLcWN4rs"
    b"XVqJiWcTZjBtoO1jCTJR3GWmJXFfkhPCxlAMkpzgfVHqrdUwbQ3R1hBuEw3OkeBJJslh+VOUCHAOC8eQ1pAdxtQCHUnGnIO2fKtJbsWh+nZI"
    b"LP7OkqGcI/3UrFBrr8iW2htqoRW2RNjFXrirSXK2i0Xaxe4DUSuM1ErRsLfwQyLKYEgZkSZWubTVHcgm1ogmVWe2nVsmVyzq7uzwyvF/TJp4"
    b"eSYUWFXd0cA0S5L4e5lHKNHNZMb1V6e4W9VXSZD17D/ZYSfvwNbyvFMfiq964rW/HDMBeJc2fU7bZ/hwX7eWtH2ILKx+Zs97ox/UE5/tkjnw"
    b"nGNSWKiHJH/X50q43N9izo8QdWPahV3lNj9Nqz3sdn5ol1XjILgSsLYcv7BwHMMuu25BwdO4go2yPRBur+H5PPpWC0iRb8S2XILYhO+HRVui"
    b"eHtpQRdmqZ+UWhsaUTIFlv2QAXBMwTilaORHkTanaKxmghdK+ciZASt7KY/tQh6qLMwhpDW3M1dPmrklmgFXRqWlABry/2yrtmw23nNL3tpV"
    b"a5dlY6alflSDioLGwqQJv/RAROJXirSlrAhp8UsWcNwycvi8HZp+RKOSLBHeNInjEahiFA8lGk9p/pH8CgxbR4EZV4+lHZLeCn31WFJfhyTv"
    b"Y0VsVFOBgmmCfMSV9GJOYQJ15ign0BTsvQt/X6BiYJTKAHeCtDQUaOXSipNo1RaGDnxEUkP6pRi39MuZZxtVSZch0Wh4901mD3AEL2xS4TDn"
    b"JSB3jcpnSVqb3lLLIgEsxz6H8bPnAs6h75YZ8FMs6adYEi0SlFvVFosFGG5bmH43TregFYMFKy3tagzigrqMWKQY7ypmXxAKykuAzWyaeEUE"
    b"Wrnk7RbqCEoOscS0RFxB8TQzAEtcWgK+aQmoGDpaVATmlotVzxtHBoGOzEIduUgOOefRF7owkfF1y4sK1FNb+/R5UZEJmFt+P3CeUa7aPfNu"
    b"DCBFWOi0SzW3xJd3Agi1lBnAfWrSbAgNzSbobTZIvlFxWLa0igUY/tC8jdOCanJJToicwIFcAPQ3MQWTxXGhHZ12mfgguEDoJS1XZ/Sck1su"
    b"KscJWlMsuXbEA6RFGIhr46HFkEz7Uw7kpxzITzmQb1gOJNK+IQhwxn4hO/cnzo7kcHNyP1E/t2HR94kbwr1Ya2Ha2Zf9qsUQwjxBqwCb2ReO"
    b"kLctiS2Rd0YARyJISD8gFA1DhnEDj7Dxbr5k2KC8PYnwDtukLWswCATiFiLLTvXGA+kIJBguQUVYtHhaGiK3Iv8xUYcwj/dX3qEn0G2IWdAt"
    b"CRqEL5BLpcUvSdg7cTkOp9kXTfinRwoo5KnmnYncQRJhvqAsLA2Fqy7QJaglgw/fGpdg61IkXYH6UgyA+hQYKvvzMbPG9bEAqKXhbsqRZtUt"
    b"iMVIS0F4cIxJe/x84c+xNKSl95d1kZb0Dgjo1MqiFEU73zINZRd0oVvI0E63pPf3KJc8DUnej4c+WWZ5KDpk4AIqBnORemKmxNID29U4HH1n"
    b"ayhkN4p8XCeOhkdcfBRSyIkZhBuQLSRSfp047DxItCN5lgU7GUWpIgnmGhC4bNP3Wi17pKl03WxFE22JL1y0tN8UZ5qrLpnj3WerSy7F2Ael"
    b"aOLy27xtdwhRgnBV2Cv9okuqmhtFyWbdlmVHoBhXgiYTDrnwKfR0XtgGSjkGHCW+IzqBt0bFKZT6zkSYwk4n2osC1kIOQ50o1HTXiaCxyEg4"
    b"/owFt4e+qZNf6Cv7WXrHEDB7Z7QhQZBXQGB1ljN1JQ48IJUiiGZNivXE8WWc6l407FmMFqrORlX+yQvOmjVNRLophgB7P8hTaLck4DdaFFJU"
    b"EtRqibo22p+c+2+Uc//ndUq6BcXWbLvVKTeJ6rE8axNdUhU63tAY+x+zVXKWHZlAqFU1ggMr8h7kpGKpVqVa3PfQpjgEi5iPadm2SHNmWt4s"
    b"mrbYKeZPsDlQvM4WVNO2P0nO3yfJ2a9nz668tuS1L6+6eAWwI37hO+gRuPXCGbW8XQhHzmH9LZN6LmDgZWu7CvEkw4uYg2UEfQRytOoPIFUq"
    b"SS/iq5XQQPYJiCRPBfUOEu7jlhYc/DNfbHUIKhGrhJsl5CI57+Kp8X06f5UhqTAPAok0ICNJK0FXSVr7MhEEEwgWCcCHfpoA7ZMlPbCOv+68"
    b"2ZFyK9Z1EtzTm6JJLVDyiCKK5By0Tx9AFZpUfPVGuKwhSR1i1uhZdiQ9QYT3LMQjqQhCu23BL6Qt+l1paTiiWqrRT5UISWXFaGkYxk6o0jI5"
    b"hfC+tFl/kJY8Lvzgm6q5B9vlMtMH1KYxVWxNd7YhT3CfhvF7hkBq7UuR/achzDf+B8+EOpIT7mS/uyHfxMTVTJ93LpK7ZIW7GLnaEIzTjzcO"
    b"Ln31T0ZJ7qv1GTQUIrIBZVVxo0b7K+eSYpWpIseJNmuouErRGjXS5FmzmEK6pGmzDmnblmvUtuKw1axSe/9ZA60E22Uo2qpLtOWtNY7ao2tU"
    b"W1BH7OMjbSmWFOANoLqNoANgqkQpJ6aM7EBHwiLTCUmLnxV9SPtjcqNEgdgTtj4MWzb8kLxIL2bOglypsiHlbckeveCYmFeSCyeKLuK1TRo1"
    b"a9bWyEPuUaDgvMyHdmNPnFJH0kFFw87txPfl0rPkaaXSorg0bo9bIdaZHn1W/Z7Io6Qyz+S+hidWlXrhnpkAS0sWV9ncSHGAwhWkNcp9Yw/j"
    b"0DKH3+1N7KlrS+p6EIrd8i/cEew70tXBI+6o452Qfqd5n33WJ+p447XZnw5hPg/hzhBzR5DvQrHvJkojgNeFQySwQiepEYPQQ2Q8zuTpJNuo"
    b"GnK0z5aglawtoFbQfimoAxQQzczJPlgtiOXEouVgB8rzof4xioPSi7mColAbjAGmJZTrINuSaSO3PkqjHrURSvSGhlwEG8VRokiYiokVnlsm"
    b"fDS0IJLTKZCEKeoxWuMQtYEhSQtpCZZAkprETwk4QrxstFfbZxKGQ7cgPK63NEF4tEYrNuhMASetAzHl1g+JzhOlntUYKv63aetvcRqaO/97"
    b"Gf1+0nv/cHrvnZv8jhreEfQOCdpD4Wlck7/kHVQ8lH+SnDUOmmJNthzRQ33kk4qTh2g7VYxmMZb6UvlZDcCzsDfy8kIBJ+PDxEr+xKZcrpS5"
    b"cbQgmVvCLNRRInomjehRw681AN8FFZEJQ4KIsgFYWjYSFBcah+FQ3YlDRM8mJkzYH1xQkXed1oKKgEEUyTNxPiJNGKITdQOIffWRPJPavn9s"
    b"0J026P9WMuPdLe4MxN6Q0wpCrKgyqhzd3cJRu8mbz/0tWhK4V4nMRPjAUn+JFt9vKXoPcOEnq9TKCy3ANyYqf+xxyAO6JcIYbeonsfWbJLaS"
    b"3rexIqYqKPJCmAurcxh7TCPVZSJaz6nqKEC2km2RQm2myCW9oL6zfkHcELID4Zi2E5XOJbP5xLYmWnjwRUlAmfqmcMlKf2UfFrZXjgUitPvQ"
    b"wjkPYmSiBjtDsxeA+7P0A4fjIk7LBJhpFJcJP9MQtxzbdmgnbrMvqtGqD0J9VCRj7KTbU2sCzDTQjTMxAlftIiiXIemWPuQeo7FwjBupv9Ja"
    b"90cOKDMxbqTIrQxNDTBj39J69C0dfU2L+J4W7YvvSQPOyOYc96i+q0Mf3jmxBNf6Ek5Dgptt09c10Ewv1WoPj+BbqtkeaBYOLVbOQm6ynCsD"
    b"S6q0RVbcTcxbGVI1jI5MpxOZUNUDZ2PaFj80E7b3v78//vpr/fhrnT4e/cXt2d+6PPx7OJ63X/+940mzMH3c/c4fIf0P6XemY6IevzvTa3vu"
    b"8VW8vXqQO5QzY8e3ztc4jqPWr37v7wSChIfLr49Hf3F59rduz/6ejufd13/zeDrwMFR7OvPhCzgSHmKZXw+tMU1fuQfwcEt4uHxU/5r0rUEH"
    b"Wtd5TJeWQX/vvv6Y+1bwMGTKpzTv1d865ezFl9lQzRblu1sHob1u7vDwV/2vSQpaeDjX/5r0pDW/87O/d1+/dZ3mfevXqeLhfJq/Fn608HTO"
    b"nDUY3hw6sdbev46VPTSbxzBffOuAh2nKan8tPtvEw8Z1HuNJi4WNwsNB13/K9/vxMGbMidUZnDOu4liqOAhMWCufLN1UjEewGixeHtPheIV/"
    b"Hg/TDWp/ca7/NfGwcZ3HdKOFJw/547uv/xgPH/Dl6ZIiHalg6OaO8QEfP/PQ2VDqr0gFzfECD0P8DQLinxIo/5SA+LLCvOSpaxGw2IGAQJm9"
    b"+ely+f0t32e9EC17GLZFwL1+FhBxThQx7h/L+jF/fvCLNX7Yd+ZQPuIX3+38lc7BH73AV8w7fIXDOd/r/C7LzXN9dIR+85uuT4j4+fHXN6MQ"
    b"w1TUpxT9D51vELFF52KVJdZYZcjMPPYa8BqqSpDfK0oXL6/cVrJmI3IkypwRcf74R/81bZ0Pdf4/dD4hYri0iISmVtr6Vsvm0/deODDb+Vbq"
    b"u7pmuNHMxZYdp38+RWzJtT3y6Dc4nxAR0tOvqiQ3kaQXG5/+6lRmQ+j7MIQLsbIM5deF6IlPrwa01D6t4uJDo9l3OL9l/Owxcn6D82uKs8ec"
    b"efNnfHLD0/rp+CR9PywnHmous1qE+MQn7h7zL/3X0GiI/ae/9imQ6JO6s16ds7MYsTaRs8fC9tQi9xvPb1lEeyyf3+B8mDSG6QORFPHY4J7z"
    b"5Xs9BHe+5NX33qG5Zm+sIuJDU9p3OL9lEu0xfX6D8yHAV6e0134SLs+YH6nC86XOMt8Ig+Gj15FTR8RfH+WvRYF+Nf6+wflWPEv8Jf/1mEq/"
    b"wfkndh1uaFN8kWpuL9hq1g5kixdSY3VpECKG54Fh3+3PTnyLRS5b+ftm53/JvBi+eE64DPH56j3DayPOiPgPt+oc5DDLGe3EW2r0vc53iNhj"
    b"LZkvfLuhw+ZS9wmGL7tSmky37yqEiGs6Pj+WpNCk0dCLVV/wO3MsH/GL73Y+3BaB/ugFvmLe4Ssczvle5zcoYnjRwfFuh8vX7xWaiPjj+fvx"
    b"/P1pz9+C5AELrCPI4q6gbJxzAG7rnKfnm3MsIjav8+7rPzzfnnNYMPVzqogYXkSA0GSHfUE1S1MFCS8i7XqBiIl9JBgxy9iVZex4MxFM+bRx"
    b"Tj6T36mf8/R8cw7/T8MoZ56v8+7rPzzfnsP/510gWTvnISL+k39DOyhn+fwXRIf9s6PPKog45wDFV5IHwosULDygoC+xd0qn2pkiZoH6KFZD"
    b"FQgiX1fPOQjgrXOenm/OscpK8zrvvv7D8w8KllWq6ucIIoa3KAThRdYeOph9S6+viwShThEJEX9kxB8Z8U/LiEoRf2TEHxnxj8qI+9SmiE8p"
    b"5WMK+pySPaNwgyhri8I9pHyPKOJ7vRzvNOd8wf5JiLi2lZWnSsxT5eapkvFY+fhTtSWG136YTf7zfIhj7c2TCsPRNYxVVn7FH4r4QxG/AUX8"
    b"9WO++Ybmm3BKTPmdxpvp4y6jYTAlBSJ+5uQ+u2rPa9fSoafnu26VXuYLZorSf764/gyVWi7H+fT8p8/18PyhgbF/3F33lbsTIv7656eyxF//"
    b"6L9H0Te/Cy1DdzROuKxDUnuqatDD51WW6SBW9ZT1PxYV/lAW6yBR5ItBD31mkvmW/YY3UMzQFRgWDhTxIsv0YWWXxxWbmlmaD89/d/LW0+d6"
    b"eP4bEPE+zzNc+F7G0NMOSmgRMUzhR0j8ERK/gZAYQqAYnCrkRr3fxLhB77cwa9T7b4bPm2jiqzgXfh+mMibOZEp8BsiHmPIYcx+Op0XLntK4"
    b"1vtPMffheB5j4vx78aS7qlhXjMM1JoaDU9Y6ROvvH9/MjtXW+/cXDE2vcM943I3yOa33n46HvcXz7p+l9f7D8TzCxNAdVRO+GXbeYuLy7ypH"
    b"8g7V/M3n/zbu/JQzhxfP6lPK5x5M/IcUJnm3bv7m83+rnPgkBXS+zFS+8nfPhwCy2Ph8PtLE9f3pzU9jJd6+r8b32idjACaGjv/9Nbx++2/G"
    b"xHfvBPFuJ8Xbuf974UPbjxDtWCjz+fNj/fwIVDr718e+A113E7nKlZnonT1ImSDQ3E+AQpBs//hEhOs8Q5+ixOqZrQz0xZkKeDOlCtNMp/Gz"
    b"ok7YvmtxJ4SYozoEimoECTgfg3sL7km1nbbLKhTbhxSAmk1RtN+Ht8t7/57u2PLNdngZwsuDK7cZqvTym9JSxsTtJ47x+8cx2l0zjh7k8PEv"
    b"iAL/OiY+5LWPycRTTBxUsfbxLi9jdn/piqgNuSByzGWOtWJJqGBmeDH67A9h4vzx6O8p93yMiQ/H83ZMfMrQh2Pif4YmTh+P/lo7ujze6eXh"
    b"DjBPd4YZpa88xsTh3LkVg/Avyc5iTNw//noq9z2lWY//tvf+fbOSfKhe9KH7j21UvXCTHU3nR3tPXVVElC0BTjbARSqShT9p+yyY+JTbPqRZ"
    b"jzHxoZz49t1L31uTjyJ3bCW64HTceejsX8W7/lGaiIwXU7nAVlUY9b47JxdQGPW+lMIzRfCkCsOg998Mn2/okQl/ChN/Ysh+Ysj+eAzZPHHk"
    b"zqMl/ZBmPaahD8fjbpTPab3/dDyPaeuz8bwUuRO+RZxseC3zumDiTzTjTzTjH49mVJr4E834E834B6MZ//74v/8L4X//5y8BxXlbrbAcN1ci"
    b"P3o8OrfphHkVd3bYP8yGTPJiKaaI0IDw/nHaGyl14crf1Lf/ld+IUIBwtV9YiAgjgOvoDCHFkeAGakaY31vKI8vj2j3LrC3GwY9Ad7OpWfrY"
    b"XCLSeGca+8V3djz7C6CLtM3VXNmOqgDmEh/usaoDG3qQqnsdd2DUBT7cY5UAZr+dwhrgOhaTe+bQt5AmmUWe0S+TFkami8XEGBlrU6PlGyuD"
    b"NZPjF5JMs9vfrbWYdCG1ZqBG0nieec4vFpJM+ZdBRxjH2NcAzC0+3GNVBzb0IFXnI3Vg1AU+3GMVAWbYIhixIgcsgxELMm/GeY3f96ukb7Xd"
    b"LtoOJO8n0LdL7WLB8na5oxbBiBU5YBmMWJAMmEFUcwgJf5lsjiHgDJhb6a1DCLwX3npEwH7hrUcEvBDgOmjMUGH+Vc1iiDg/QrFAocdBUz0E"
    b"7wbM9RisoxIKA4X5VzWLIeL8CMUCgBmo/b2sig5Q/8YoogDMKAlkhDg0RAYZIQ01TVNX+1zL8wXsbf159T23z7VcYl3Ol05/5Up3+1sz86ck"
    b"h3h5ygqQzxc5kCuNbe+Eyt3e35h/PEV1z+8GTOQyNZjI5t9TN1x4y+/tcn3Qjt+8+/flWXt1ET2HCaGJeeYqvtTxJMcFLfbin8cT7nGFsEQR"
    b"prGACEsYY9qEe69+/LNHfHWP+NNWvC/O8wiMe2WahyCcLwg4YJ5fx7hXpnkIwh2gMoJ/jOBkr7CPIYzMQGUU/xjAyV5gH0MYWYZKpzhy8dD9"
    b"2HQH/w5ppAMT7pDpAiMtVDow4fp5OlHhEp268KAHmTpEmiZwBSpjnmcEZF99oCGgPULlZex/fR2+ivxDliFB5aHo2qYpDySalgzQK7neYsq9"
    b"QNOWijxUOqSR+vM8FIAvzQi3skiPQNMh/l7RlTHPMwKyIx5oCGjPUPky9r++Dkcg/5BlWNeDDvR0V6r3aT/65WGwqW1noe9t+WXhLLODa1z9"
    b"FcK0H5xFvyhYKXxsl7wmQWhJ/KZtpFox2O3zBoLTJ41s7tQVDetaf9G7mxjgWjf5DCfZYV9rzqvDVITp8JV0kcN1cFssq/kmYGFGbZC9fVaE"
    b"rf7aAfuJyfl1j0VjHmwYrF95slFgrmnWB8q2Z9o8bpVVV5pcwa40xBCmpZYW2RIuV9mERbZcUaK7lYZFhrUW5nss8jMvsw9Klyajd5UxLoaG"
    b"m7g4FSZ3jXC61j0KYPonzP58IfomVIx3USYNfPQQGvRgg2D9ypONAnPbVnPBy65Xm1tkS3WVxbPrRBbYVs5kRiZcrelQEU4WLjQJWmDrNUnD"
    b"EstcrdeelTBgLXOzG0L7NV7mEBK4eLghXSUcrsYTz0jQvJyQWEaE6as8jdDwc7+hRFcU9AE5vqbrnczhjoQ+ocQd9PyKMRxhVMf/DJ6OhdS3"
    b"IjvgM2UpTiA1fXkdMXSuVuIkwBFIXdhIhy2QYWv2lRUyarm2rMgXMtHr1LoHY++m9hGO3GPaFcI2Le3Cr2X2d7UxVeaiXyayIXRT5aYspYdn"
    b"KMCs+o5ad0gQDXz0ELrQLH8HxbaCxrVq+UBD7dFzrxRmC6MOaeWdFPsInztx5YHU0yM7XQlhFkbDFsiwNfvKChm1XIsnp/vx24B8RrEuwPjk"
    b"8W9h2EesmlDMEBqsPAxQZ15VHIYpMhlGg0jsQKL/OqEdRPjVD/ZAc7oSMR/JhVcCZv86u5Uue9S4C2olEBou9r0siL4u8g0TQQVGw5TPYerw"
    b"CBV0kErMXsTHJrM6X3tunWyY3vpNZh12tx7D5IXljSD0BgfPiy6nEc6dYc4mTkUbR2VHEf4hpHYI3ScIDVQaBqkxY1SHQaoMEgHGUZBRRG0Q"
    b"GRlC0+DHf+5IbCyRxz7blkOy373R4Y3scddeADlB6C1uwpccl2NchMNclshdG6t9jlCIB6mgQ/RhbEg90iQ/xEkwyjA/yFEgVaiHUJBxRG0Q"
    b"GRlC086xM6fz+EHz2xFD+Yz6SmaSTnE8jNPV4ueHS4xNuPGxN6Ptp4KWC6hMwK33cIVGaXKvpSsMIlzmFYb0MOmh1nS9cOfV/zqE+NSlA0IT"
    b"ILTcQmhiAEUA6JJp3UGJBzFdQik9EsCUALTeeGQbEMqPt50A1MKlDBYDKoUR4dByC6FJEEiwqUnTVztP9bUYDrCqMk9CIMGmC+v16xBSXGpD"
    b"SHCoB0KTIJBg0/QilK4gNAkCCTa1YNQFgWtQdmLIPar1P3wXpl3hSA+yCYyGLpFBKPn6Ihm0aBVGr2NR9yq6X479mNS1Gq/WUc+CzHWuBpKR"
    b"QVj0OiEZRNikstONwNIt+fSICP3gvBJaHkk/9zLUlSjGMBr1aMOAPeLRhoFaitTcCHWd0uFYLLoW7B5JiB1y5oW4SjAayrKHkP8xTHuQEEEw"
    b"GqxmDVBrxihagxQ/wGgcNRq0aMcskWFLFva1kWLNwJX2umAzSNCiMlGD1fWhK+0VhX2QAeHvvz/+t0ylLDPtg5wXLVLjaAeAicsPhZXNwbE4"
    b"/jbdVTnMbJGk5L11znY4yuxFHt4a1fxGZ3x+AOK6WTLteiS1ljbclwyT2/LR2t74+W/FjpvNxK52imFhO5KSs1ZLkCl7Ra8MmAyjwBCZBEQE"
    b"K4KHpkbPDK2Y8xIJRgQtAsimIFpNhUYyUycYCbQ2BkyG0SDwOBA5C3pZx9uHlsBSq7fuUrexjTdjSEGHRTblPnADAuNc4Ehf+6RCYuIbIRv3"
    b"wuiRUWFjq/UsyLVzGbSCcMg0XcmcHL9WCbJq6DVYog+/tAEYanraaWnp4xYYTHZ5KTgFdlNreSkE8uMKBArsCjwL8N69tBrL67i06L9iD9GS"
    b"Ku7I0rnFH12HSkoseTH4wyvHECaDO7IOC60ahT8FBLs8eAN/Ql3Lr1OejEKhIEyV+ggKJWAKuhyoj6yYTR9YqY9SnomRaVM4Cgq9h/K4BXSU"
    b"IDYDQAIhgUceNwOgPG2BQPx1FBsOoCvwLE9rIJAfN0OgwK7AswAvw3MMcLYDEBaDReEm1FSqzs5HUBj8yPzK8LADejmoWa5T0EF4k+VXysMy"
    b"WyucLt5m5T/7XQ78aKtgjUGpI8RKteIDnzpzsyqfOpOjCpeqMbMql6oxs9d+a5xqPhDkcL0iGTxnKecsDNWknLMsVJFxaqJQRcapi0ID6M4l"
    b"OXJyjpeDOLCxxoE8ZtTZmWd6FfZT41IVZlbneW8BzQFENV6WeR2D56xCnDWNmgpxVjQqCkRNz6goEHU9Y3oHBh3oy0GJ8EpGKa5z4M9nLl5l"
    b"9meZoMqdz0y8wutrIsE0gPrUF84N/QkWezz7qXKpMzOrsbw6/zmxqRo3qzK9N8nMFbl5rvE6Ntp3aQtdqke3ttCle4yQeS5Uhnulg8FTAYYH"
    b"WUMP8zCrgKIGsSooahB7VeLx4Nga8nKoIxwHU/dpUz2qWbcy1aWajf2t6FR3Wplsdn5PVDopVCdR6SZRo5bX3JCib2gTAmC7dM1OxbVT1+zW"
    b"XEfYepoK573KSlGLXdpUn2rWqUx1q2bDZZ8qujS1MtqU8qyfn7X4qn5+BmFFO68p8VXt/KzEj1FIj/KP1+CPEabb2WvRpS10qh6d2kK37jFK"
    b"LKyqDPdKB8DTJw/3Cded4nCncP0WlcItsUu5GtkbfaaKPrtHp6Wi2+7xRqU0bPcmD4CnT+Drkx475b1u6fENSmlDIa0KjlrD89aQ02kV6jTk"
    b"dJuFxpjDGtace3sQxMI+K3KfSbrTiNxtkn6bQuqU0oY1GuDpY9l9/L+TY3fy/2m05NOQepqsH2EtXc7zXk98n/O80xU/Tl+vetDvffAAT5cZ"
    b"sNOm2GkG7DYqjtPZ9yq4bqyJ0Lm6Ygs6AxU6Yws6IxWmgVrXViXVNyEKiIfqCy7oi1TojC3ojlQY7ikNj4IUyibaJMwvCx40wWgXXFmNsmES"
    b"7ZZfSDRc6TkXDiqYP3ixxQVpdTHgmWNgJJKtznahvtilbkEV8DUbvZBpONMtJMMZhpD1I+4fnzQFqfc5bK2FQ1Hu7cq9OvPpm4toYYc5gWeX"
    b"XgIaA9BIbIAFrwssQgIVg40gmGHKkGCoCM7tGWhYgwRJhipDgoFC8GFQRcbqXWEZ40DM0qcnkLk9bDNEN02k3KppPztF2qbHogcHtnwCHGns"
    b"kgG7GrD9oo8WAHSVUNF9KpKBpqXSQyLNkq39OyBCCy9BiAaTwJQRkXI9YxGaBB0T4BP45+WVDYNb8JIE1XTl5YSDBZY1eLEOTgBgYDAAOX7Y"
    b"EPO8GjN0CaQMXsCUgJuRh3FpYkDsGRD89AwJgioDeBdCmSBMUGUAE1QVwGM4X9+KFEvR/LGZjTw1HUjShBVVLAbZ1SiIZrDPIGVBVIMTBVMK"
    b"9licsqhWENCg5QFZ37kiFwPRgnlbPWhIyLGSIkuhMtkqcYaGuhmi51akrkYlRJY8FaJlaVmhcGVFHmnhWHhZKnVckY3VKPCSZWTXlllyR9pU"
    b"kIgX62ENZ4jmJWQWllluZhHatVlWbFnFdm2PM1HaVbZdQlVXrpUnutGmExGf4Uw/Lo6KMmpizz0GsjO7T0zoFjyeyAhPZI+B8lddWriXONh9"
    b"q9JnBksWPQ/yqJFnp7L6DphHkDSCpxFHD4JnFkeLPGulXCvRTmadjqT1Bt+yVGr55lL7prq73RNXQVMFYg3araetQaYOxTrEp8EUvwWd5STX"
    b"b0f/d59Y9UBQ65epnslqozmkk67uJTSF1+mJK6BpAPEM7frT1iHTkkxrEB+9HmvQ8RA8r8fuZda9cJ+ssSdrdxh/bK22+xXLPuGzrlhTKquq"
    b"Yk2nrGuKda2yrinWtcrXMaumLx4htrUkNuaUup99jxrdrZg/0aGf6OYD5dUbCaypkcM10asWdiuaT3TCJ7rmKH27qR3ea5js6To/cg02NRhW"
    b"gV1/2hZkalBsQfxl47PTrz18tjsIw3lRM5HWbKk1m2vVOFu3jrYsqTWra8tC+yK0vLW0ilPblUUW8KqpzFXduqKD15X1qrZc16zrWnhdYx9g"
    b"sz9qzx3wcho64NUNhl7APoHBE9i+Rxs6yq03EC3OxB4zTafh55mNpt/2M71NI1p6LT4Mr5pv42yLqNssKsaNunWhbomoWy3qFo6R1P5Iv7Yb"
    b"/MsWDYZXn5rTrzg90HGe6E5DKP6VtnOvMUEf6hUTugWPZzLCE9njHbTLymO3Egfg1WvW6jaUPbFpPbOVjeGOTevWvYUM8OpVC7sVzSc64RNd"
    b"czyGef3oVsMEvOq+oLOtvuEKOhv/W9b3mqW+btVveQBexq+qP6gte50s/lrOuicsojvQ4klMxJNYi9HyRE3ev4mwUHj1qDnditMzHeeJ7jR6"
    b"RS5na+G1xsThS33LrHvhPlljz9buaOrl/Wu3Kxbw6hVDuwXbJzLoE9n2XRJFgdKtRHss75ygMyPDKpCKECcmGlFnnPFplizLmIVAxqPV1BKj"
    b"29ICB7TJLmeD0UIC+izRprQ6fyHubokk0a5c3A5y7scmsZcvy6m6nCtc9rOx9rQs2MYxcwZSG6AUWLzfAaaFIJbJvEJoWg2cICfs9tIJYAwi"
    b"lXB+fZidFza6TKAQw1nBtBKEEpwStH4x6iVYJYhxFHQrmWgcvOqwMqaQnTNx8iecrwdYMTYFo3wqrI5wUnzKEqvgVYaVrGtNfZoKPlk4TYJO"
    b"vziiEzKXIBaQnBFr+s14dTAZAa9s4XAJZJ8XwSbGrGi3n14tBh3xivHpvPYyITTrL+OVrj/CJkYsRifCLEKnISnbT/HJwGsvGRYZaSwmGQSz"
    b"32SkKYhUkMtiXMGajEkWuczqLDiTEcmgV8G5Mb/HZ5lPQCSS1LA/lghVfuaMNQVDCtYYpJuOQXLTAQsNghisyfhhkKagnMHDA9JtY6XQxRAe"
    b"T5I85D6rsXAMGEueFVsOdFxAYwm+4QMZrpkQG+psaHYhUAfqbvHP496Y3EqCTgVnlirOObxTSDlGX5UIqrJDTcao8fmqRFATHaoyxhBKZXl+"
    b"kzIpvE50TUv6daBKN+51Y0o/8o2nUjVKdYl1AinPvqp8rsERT5yzwb0qfK7GEBuccxBWZQK13MLTYZVCqoen9TPJXpb2gEsOyWFpc7Z77qjR"
    b"89FRJ6ubFPkyk6LJcz9LwwwhKtSpUCxDxiwhyrhkaNZgzmf0ve1jv+Z8J7hxjale2btPmH8iendK82NlhIoEfi/Fa4Tumbed8KeOZhV8rCNF"
    b"FXsqeFbFyN8kdVYBaWOZO7WUfrWnV0l5oPeMwqYWhb/VdxhSdSnTiwQNyeEkYVT5fFUiqMoOdSHjbXL6AX8u5HQpNNlDqJ9Q/j46/YT0vygf"
    b"3NHre5rPG0h0iUndcle3lPRE8BqtI9fX2oXERVWq+hZV9yrtXlNPlukQyfNaB75enyj7UTewnGTMpjTqxdaq7FgVMusGlorc+g44da5AJS6A"
    b"VMXAUrXEVE0sFVNM1cBSNcXUDCwNS8wQO0JFClh6tUJAqtc+3mtw7zePP7C4T4MlBWclv5cUGFIVcbwitzes6yfBvSqONwT3mjjekNtftrhM"
    b"ZyHzgeUFUcmdAOiG6IPnfwLSaTAHPOLPLSxLvPst+emmZ93U5wlB+022qTYlQyRMhSTVaVedKJ2IV8NjVyFeNZJ0QbsGrb+v2agAqV7Nt1eV"
    b"7ld8u3XpIbapK/33XocGpDpRpRv3ujHlKfK9V06/wTraoqs73qAvgOFJuEFnBMNoGeHsgbj1MFOGXJ/LpduH0+1x6XfivJfvdXlvAKleLaVX"
    b"7elXUrr1nrdZiC9tLoe1SrVU+1zD/b7mXs9wv7P5j2nHBd1om7xYtsm7+o2gzFxWjF7N9Bqv8BmVlWNgHo7y/rf+PQSStSFA0ymvz/1wgsKx"
    b"/1+DgIfEvx8C5yf+t+OAh8R/Dwc8BP79OOBpv+cNnvqdecM/HQKF680ZF/jJGRL/fm54Xvf/NV5wB4F/Px1oywH/FV5wB4EfHGhLw/8mHLC0"
    b"3/OGfzo3/Pv//f3/AWCURdA="
)

assignments, tests, hard = json.loads(
    zlib.decompress(base64.b64decode(CERT, validate=True))
)


def splits(t):
    if type(t) == int:
        return (t,), []
    u, a = splits(t[0])
    v, b = splits(t[1])
    return u + v, a + b + [(u, v)]


def words(tree):
    labels, ss = splits(tree)
    m = len(labels)
    assert labels == tuple(range(m))
    e = np.zeros((1 << (m - 2), m, m), dtype=np.int64)
    for i, (a, b) in enumerate(ss):
        for x in a:
            for y in b:
                e[:, x, y] = 1 - 2 * ((np.arange(len(e)) >> i) & 1)
                e[:, y, x] = -e[:, x, y]
    return e


@cache
def trees(labels):
    if len(labels) == 1:
        return (labels[0],)
    return tuple(
        (u, v)
        for mask in range(1, 1 << (len(labels) - 1))
        for u in trees(
            tuple(x for i, x in enumerate(labels) if not (mask * 2) >> i & 1)
        )
        for v in trees(tuple(x for i, x in enumerate(labels) if (mask * 2) >> i & 1))
    )


def scores(labels, opposite):
    @cache
    def cost(u, v):
        return np.abs(opposite[:, u, :][:, :, v].sum(axis=(1, 2)))

    return np.array(
        [sum(cost(u, v) for u, v in splits(t)[1]) for t in trees(labels)],
        dtype=np.int64,
    )


@cache
def shapes(n):
    if n == 1:
        return [0]
    return [
        (x, y)
        for i in range(1, n // 2 + 1)
        for x in shapes(i)
        for y in shapes(n - i)
        if i != n - i or repr(x) <= repr(y)
    ]


def num(t):
    i = iter(range(15))

    def f(t):
        return next(i) if type(t) == int else (f(t[0]), f(t[1]))

    return f(t)


def prune(x):
    v = np.unique(x, axis=0)
    v = v[np.argsort(v.sum(1))]
    a = []
    for t in v:
        if not a or (np.any(np.array(a) > t, axis=1)).all():
            a.append(t)
    return np.stack(a)


def marked(t, a, b):
    if type(t) == int:
        return str((a == t) + 2 * (b == t))
    return "(" + "".join(sorted(marked(u, a, b) for u in t)) + ")"


def codes(n):
    for t in shapes(n):
        v = num(t)
        seen = set()
        items = []
        for a, b in product(range(n), repeat=2):
            k = marked(v, a, b)
            l = marked(v, b, a)
            if k not in seen:
                seen.add(k)
                items.append((a, b, (k > l) - (k < l)))
        yield v, items


class TreeDP:
    def __init__(self, T):
        self.T = T
        self.Z = Z = words(T)
        self.n = n = Z.shape[1]
        m = 2**n
        self.m = m - 1
        masks = (np.arange(m)[:, None] >> np.arange(n)) & 1
        l = []
        r = []
        self.layers = []
        for size in range(2, n + 1):
            u = []
            start = []
            for k in range(m):
                if k.bit_count() != size:
                    continue
                u.append(k)
                start.append(len(l))
                j = (k - 1) & k
                while j > (k ^ j):
                    l.append(k ^ j)
                    r.append(j)
                    j = (j - 1) & k
            self.layers.append((np.array(u), np.array(start), len(l)))
        self.l = l = np.array(l)
        self.r = r = np.array(r)
        self.mat = np.abs(
            np.einsum("bi,tij,bj->bt", masks[l], Z, masks[r], optimize=True)
        ).astype(np.int16)
        self.lo = self.mincost(np.ones(len(Z), int))

    def mincost(self, w):
        val = np.zeros(self.m + 1, dtype=np.int64)
        fee = self.mat @ w
        for u, t, e in self.layers:
            i = t[0]
            c = val[self.l[i:e]] + val[self.r[i:e]] + fee[i:e]
            val[u] = np.minimum.reduceat(c, t - i)
        return val

    def blocks(self, i, j, a, b):
        if i == j:
            return (self.m ^ (1 << a) ^ (1 << b),)
        return self.m ^ (1 << a), self.m ^ (1 << b)

    def mini(self, N, L):
        return int((N - len(L)) * self.lo[-1] + sum(self.lo[i] for i in L))


def charge(X, Y, i, j, a, b):
    U = X.sum(2)
    V = Y.sum(2)
    return np.abs(
        np.outer(U[:, i], V[:, a])
        + np.outer(U[:, j], V[:, b])
        - np.outer(X[:, i, j], Y[:, a, b])
    )


def scan(bound):
    groups = []
    rows = [(TreeDP(r), p) for r, p in codes(5)]
    cnt = [0] * 4
    for idx, (C, ps) in enumerate(codes(9)):
        dc = TreeDP(C)
        for dr, rs in rows:
            for i, j, sgn in rs:
                for a, b, oth in ps:
                    if (i == j and a == b) or (sgn, oth) > (0, 0):
                        continue
                    cnt[0] += 1
                    vec1 = dc.blocks(i, j, a, b)
                    vec2 = dr.blocks(a, b, i, j)
                    target = bound * 128 - dc.mini(5, vec1) - 16 * dr.mini(9, vec2)
                    if target < 0:
                        continue
                    cnt[1] += 1
                    P = charge(dr.Z, dc.Z, i, j, a, b)
                    if int(P.sum()) > target * 8:
                        continue
                    cnt[2] += 1
                    u = np.array(list(map(int, assignments[cnt[2] - 1])))
                    assert u.shape == (128,) and np.array_equal(
                        np.bincount(u), np.full(8, 16)
                    )
                    v = np.arange(128)
                    if P[u, v].sum() > target:
                        continue
                    cnt[3] += 1
                    groups.append((dr.T, C, i, j, a, b, int(target - P[u, v].sum())))

    assert cnt == [27024, 11874, 439, 121]
    print("templates", cnt, flush=True)
    return groups


@cache
def pieces(R, idx):
    return prune(scores(idx, words(R))).astype(np.int16)


@cache
def roomset(R, gaps, budget):
    groups = [pieces(R, u) for u in gaps]
    m = 0
    v = np.zeros((1, 8), dtype=np.int16)
    for h in groups:
        m += int(h.sum(1).min())
        y = (h[None, :, :] + v[:, None, :]).reshape(-1, 8)
        y = y[y.sum(1) <= m + budget]
        v = np.unique(y.view("V16"), axis=0).view(np.int16).reshape(-1, 8)
    return v


def gcells(R, C, i, j, a, b):
    return tuple(
        sorted(
            tuple(x for x in range(5) if (x, y) not in [(i, a), (j, b)])
            for y in range(9)
        )
    )


def xcells(R, C, i, j, a, b):
    return tuple(
        sorted(
            tuple(y for y in range(9) if (x, y) not in [(i, a), (j, b)])
            for x in range(5)
        )
    )


def caps(R, C, i, j, a, b, m, dc):
    P = charge(words(R), dc.Z, i, j, a, b)
    Y = roomset(R, gcells(R, C, i, j, a, b), m // 16)
    k, idx = np.unique(P, axis=1, return_inverse=True)
    idx = idx.ravel()
    f = np.unique(97 - (k[None, :, :] + Y[:, :, None]).max(1), axis=0)
    lo = dc.mini(5, dc.blocks(i, j, a, b))
    t = f[f @ np.bincount(idx) >= lo]
    if len(t) == 0:
        return []
    t = -prune(-t)
    return t[:, idx]


def makecaps(g):
    out = []
    dc = None
    for k, (R, C, i, j, a, b, m) in enumerate(g):
        if dc is None or dc.T != C:
            dc = TreeDP(C)
        res = caps(R, C, i, j, a, b, m, dc)
        if len(res):
            out.extend([(k, np.array(x)) for x in res])
    return out


# Attaining grid, mrcoven94, PR 711. Row and column graft labels
# are opposite tip numbers. These are not the names of individual leaves.
s = ((0, 1), (2, (3, 4)))
t = ((0, (1, 2)), ((3, (4, 5)), (6, (7, 8))))
rg = [
    ((8, (4, 2)), ((5, (1, 7)), (6, (0, 3)))),
    (((2, 6), (7, (4, 0))), (8, (3, 1))),
    (((5, (6, 2)), (7, (3, 1))), (8, (0, 4))),
    (((1, 8), ((0, 4), 6)), (3, (2, 7))),
    (((6, (2, 5)), ((3, 0), 8)), ((4, 1), 7)),
]
cg = [
    ((4, 1), ((2, 0), 3)),
    ((2, (3, 1)), (4, 0)),
    (((1, 2), 4), (3, 0)),
    ((4, 0), ((2, 1), 3)),
    (((2, 1), 3), (4, 0)),
    ((0, 2), 4),
    ((3, (1, 2)), (4, 0)),
    ((3, 0), (4, (2, 1))),
    ((4, 1), (3, (0, 2))),
]


def verify_example():
    X, Y = words(s), words(t)
    pairs = {
        (i, j) for i, j in product(range(5), range(9)) if (i, j) not in [(1, 5), (3, 5)]
    }
    assert len(rg) == 5 and len(cg) == 9
    assert sorted((i, j) for i, z in enumerate(rg) for j in splits(z)[0]) == sorted(
        pairs
    )
    assert sorted((i, j) for j, z in enumerate(cg) for i in splits(z)[0]) == sorted(
        pairs
    )

    def score(g, ord):
        return sum(
            np.abs(ord[:, l, :][:, :, r].sum((1, 2)))
            for z in g
            for l, r in splits(z)[1]
        )

    a = score(rg, Y)
    b = score(cg, X)
    P = charge(X, Y, 1, 3, 5, 5)
    best = int((P + a[None, :] + b[:, None]).max())
    assert best == 99 and (903 - best) // 2 == 402
    print("attained", (903 - best) // 2)


def read_prices(data):
    a = np.array(data)
    assert a.ndim == 2 and a.shape[1] == 128 and a.dtype.kind == "i"
    assert a.min() >= 0 and a.max() <= 1000000
    return a.astype(np.int64)


def filter_profiles(dp, W, ceiling, short):
    # A price minimum for each mask and weight, and the extra cost of each split.
    lo = np.zeros((512, len(W)), dtype=np.int64)
    fees = dp.mat @ W.T
    arcs = {}
    for u, t, e in dp.layers:
        for k, start, end in zip(u, t, list(t[1:]) + [e]):
            sl = slice(start, end)
            f = lo[dp.l[sl]] + lo[dp.r[sl]] + fees[sl]
            lo[k] = f.min(0)
            arcs[k] = list(zip(dp.l[sl], dp.r[sl], dp.mat[sl], f - lo[k]))
    budget = W @ ceiling - 3 * lo[511] - 2 * lo[short]
    assert np.all(budget >= 0)

    @cache
    def get(k):
        if int(k).bit_count() == 1:
            return np.zeros((1, 128), dtype=np.int16), np.zeros(
                (1, len(W)), dtype=np.int64
            )
        parts = []
        for l, r, h, extra in arcs[k]:
            if (extra > budget).any():
                continue
            a, b = get(l)
            d, e = get(r)
            block = max(1, 30000 // max(len(d), 1))
            for start in range(0, len(a), block):
                ok = b[start : start + block, None, :] + e[None, :, :] <= budget - extra
                i, j = np.where(ok.all(2))
                if len(i):
                    parts.append(a[start + i] + d[j] + h)
        if not parts:
            return np.empty((0, 128), dtype=np.int16), np.empty(
                (0, len(W)), dtype=np.int64
            )
        v = unique_rows(np.concatenate(parts))
        return v, v @ W.T - lo[k]

    return get(511), get(short), budget


def unique_rows(v):
    # A contiguous row of 128 signed 16-bit integers has 256 bytes.
    assert v.dtype == np.int16 and v.shape[1] == 128
    return (
        np.unique(np.ascontiguousarray(v).view("V256")).view(np.int16).reshape(-1, 128)
    )


def pair_sums(v, excess, budget):
    ii, jj = np.triu_indices(len(v))
    ok = np.all(excess[ii] + excess[jj] <= budget, axis=1)
    return unique_rows(v[ii[ok]] + v[jj[ok]])


def final_check(index, dp, cap, short):
    W = read_prices(hard[str(index)])
    (f, a), (g, b), budget = filter_profiles(dp, W, cap, short)
    u = pair_sums(f, a, budget)
    v = pair_sums(g, b, budget)
    print(
        "case", index, "profiles", len(f), len(g), "pairs", len(u), len(v), flush=True
    )
    # An index bit stands for one possible sum of two short rows.
    masks = []
    for j in range(128):
        buf = [0] * 98
        for i, c in enumerate(v[:, j]):
            buf[int(c)] |= 1 << i
        for z in range(1, 98):
            buf[z] |= buf[z - 1]
        masks.append(buf)
    limit = cap - v.min(0)
    # Ordering here affects only the running time.
    order = sorted(range(128), key=lambda j: int(limit[j] - 3 * f[:, j].min()))
    passed = 0
    # Each full profile is paired with each sum of two full profiles.
    # First test a few coordinates in bulk, then all remaining coordinates.
    head = order[:16]
    prefix = np.ascontiguousarray(u[:, head])
    for h in f:
        rem = limit - h
        maybe = np.flatnonzero((prefix <= rem[head]).all(1))
        if not len(maybe):
            continue
        for start in range(0, len(maybe), 10000):
            data = u[maybe[start : start + 10000]]
            good = data[(data <= rem).all(1)]
            passed += len(good)
            for c in (cap - h) - good:
                bits = (1 << len(v)) - 1
                for j in order:
                    bits &= masks[j][c[j]]
                    if not bits:
                        break
                assert not bits
    print("triples passed to intersection", passed, flush=True)


def run():
    verify_example()
    g = scan(97)
    todo = makecaps(g)
    assert len(todo) == len(tests) == 53 and len(set(k for k, x in todo)) == 27
    # Every computed bound has to be checked. Lookup only associates a hint to it.
    bank = {(k, tuple(x)): (i, w) for i, (k, x, w) in enumerate(tests)}
    pending = []
    dp = None
    for k, x in todo:
        i, w = bank[k, tuple(x)]
        R, C, r, h, a, b, m = g[k]
        if dp is None or dp.T != C:
            dp = TreeDP(C)
        w = read_prices([w])[0]
        price = dp.mincost(w)
        labels = xcells(R, C, r, h, a, b)
        floor = sum(int(price[sum(1 << t for t in cell)]) for cell in labels)
        if floor > int(w @ x):
            continue
        assert r != h and a == b
        pending.append(i)
        final_check(i, dp, x, 511 - (1 << a))
    assert sorted(pending) == [11, 40, 43]
    print("excluded all scores at most 97, optimum 402")


if __name__ == "__main__":
    run()
```

# From a bound on the final boundary to a shorter search for containment

Partial Lean result by PythonProgrammer77 with OpenAI Codex for [one firefighter on the honeycomb](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn). The unrestricted containment question remains open.

## What can be excluded by a finite search

Use [the one-origin model of gabriellignelli](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81), with one protection before each spread. Let $C_j$ denote the set burning after turn $j$ and let $R$ count its exterior vertex boundary at containment, including any holes.

Suppose a strategy wins with $R\le K$. **Some strategy wins by turn $K+\lceil K/\sqrt{3}\rceil$.** Thus an exhaustive exclusion of containment up to that date for the usual game rules out even a much later win with $R\le K$. The shorter search must allow one protection at every turn throughout. It can use more than $K$ guards in total and may change the target. For a test requiring the original final set see [retiredrats #1367](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1367) and [jamesl34j, desk 21937](https://github.com/jamesl34j/left-to-solve-biology/blob/be9b41f81f13e2a0430eeae38a20a0d31bc5e015/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-21.md).

More precisely, take any nonnegative integer $r$. It suffices to search through $K+r$ when

$$K^2 < 6|C_K|+3r(r+3).$$

For example, take $K=766$. Given the lower bound of 54,094 at date 765 from desk 21937, one may take $r=295$, ending at turn **1,061**. The Lean example takes the site bound as an explicit premise. The general result needs no numerical premise.

## Proof

Use the internal distances from the origin in a target $A$. A boundary vertex is due by date $j$ if it touches a vertex of internal distance at most $j-1$. Each due vertex needs a guard by that date. Conversely, if the number due by each date through $h$ never exceeds that date, placing guards in deadline order makes the burning sets exactly the internal balls through $h$. These are the necessity and realization lemmas in #1367.

Take any actual prefix through $t$. For the target $C_t$, all deadlines through $t$ are already feasible. If its boundary has at most $t+1$ vertices, the final deadline at $t+1$ is feasible too. Replay in deadline order. All of $C_t$ burns by $t$ and there is no growth on turn $t+1$, giving containment by then.

Now suppose there is no win through $K+r$ and consider a play that wins at $m$ with $A=C_m$ and $R\le K$. Necessarily $m>K+r$. For $K\le t<K+r$, the preceding argument forces at least $t+2$ vertices on the exterior boundary of $C_t$. Each such vertex either burns next or lies outside $A$ and is due by $t+1$. Indeed, a neighbor protected through the next spread cannot burn later. If $d_j$ is the number due for $A$ by date $j$, this gives

$$|C_{t+1}|-|C_t|\ge (t-K)+2+(K-d_{t+1}).$$

Sum these inequalities. The first terms contribute $r(r+3)/2$. Retaining the nonnegative last terms gives the stronger necessary condition

$$6|C_K|+3r(r+3)+6\sum_{j=1}^r(K-d_{K+j})\le 6|A|\le K^2.$$

The last inequality is the honeycomb area estimate in #1367. This proves the test by contradiction, including the sharper version with the sum. For the uniform bound use $|C_K|\ge1$ and $3r^2\ge K^2$.

## Lean replay

Use Lean 4.33.1 with the pinned Mathlib. Save the single Lean listings in the first two notes as SplitProof.lean and GrowthProof.lean. From the third, extract just the named modules listed below to the same directory, stripping the directory prefix.

* [jamesl34j #1281](https://github.com/jamesl34j/left-to-solve-biology/blob/dd5d52465be79d3669e3a7fb42e9aca590de0837/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-2.md)
* [jamesl34j #1373](https://github.com/jamesl34j/left-to-solve-biology/blob/0236516837293b176572cef9cfd8f6a09579eb67/notes/hexagonal-grid-firefighter-one-per-turn/jamesl34j-3.md)
* [retiredrats #1367](https://github.com/retiredrats/left-to-solve-biology/blob/9b41cefb009f79c52fa37803c4f3fb5c29852785/notes/hexagonal-grid-firefighter-one-per-turn/retiredrats-1.md)

Save the listing here as Screening.lean. Include the directory and Mathlib dependencies on LEAN_PATH. In that directory run

```bash
set -e
for mod in SplitProof Rows Edges Perimeter Chains Capacity GrowthProof Calendar Ledger Ordering Spacing Surplus Window Transfer Area Brick Schedules Legalize Equivalence Deadlines Queue Feasible Screening
do
  lean -j3 -DautoImplicit=false -DrelaxedAutoImplicit=false -DwarningAsError=true -o "$mod.olean" "$mod.lean"
done
```

I compiled each listing and checked the axiom reports below. All seven report only propext, Classical.choice and Quot.sound. This is a partial result for independent review.

```lean
import Capacity
import Feasible

/-!
One protection on the honeycomb.
A time bound for a possibly different winning schedule.
Prerequisites are the corresponding listings of retiredrats (#1367),
jamesl34j (#1281, #1373) and the model of gabriellignelli (#81).
-/
namespace Bio.hexagonal_grid_firefighter_one_per_turn.Screening
open Finset Deadlines Front

variable {s : Strategy} {m t K r : ℕ}

/-- Minimum time at most t, without a second bound on the guard count. -/
def ByDate (t : ℕ) : Prop := ∃ p : Strategy, ∃ j ≤ t, Contained (play p j)

theorem later {u : ℕ} (h : ByDate t) (le : t ≤ u) : ByDate u := by
  obtain ⟨p,j,jt,hj⟩ := h
  exact ⟨p,j,le_trans jt le,hj⟩

/-- The previously exposed boundary has already met its deadlines.
    The rest of the boundary can be put in the free earlier slots. -/
theorem screen (h : (rim (burn s t)).card ≤ t+1) : ByDate (t+1) := by
  have cap : Fits (burn s t) (t+1) := by
    intro j hj
    by_cases le : j ≤ t
    · exact necessary s le
    have eq : j = t+1 := by omega
    rw [eq,due,inside_game s le_rfl]
    exact h
  obtain ⟨p,hp⟩ := realize (origin_burn s t) cap
  refine ⟨p,t+1,le_rfl,?_⟩
  by_contra hn
  have lt := strict_growth hn
  have old : burn p t = burn s t :=
    (hp t (by omega)).trans (inside_game s le_rfl)
  have sub : burn p (t+1) ⊆ burn s t := by
    rw [hp (t+1) le_rfl]
    exact inner (origin_burn s t) _
  rw [old] at lt
  exact (Nat.not_lt_of_ge (card_le_card sub)) lt

/-- Deficit in new sites at a given turn would allow an earlier win. -/
theorem wave (no : ¬ ByDate (t+1)) (le : t+1 ≤ m) (p : Strategy) :
    (burn p t).card + (t+2) ≤ (burn p (t+1)).card + (due (burn p m) (t+1)).card := by
  have h : (rim (burn p t)).card > t+1 := lt_of_not_ge (fun a => no (screen a))
  have inc : rim (burn p t) ⊆ (burn p (t+1) \ burn p t) ∪ due (burn p m) (t+1) := by
    intro v hv
    obtain ⟨off,u,hu,he⟩ := mem_rim.mp hv
    by_cases mem : v ∈ burn p m
    · have b := (spread hu he).resolve_right (fun q =>
        disjoint_left.mp (burn_free p m) mem (walls_mono p le q))
      exact mem_union_left _ (mem_sdiff.mpr ⟨b,off⟩)
    refine mem_union_right _ ?_
    rw [due,inside_game p (by omega : t ≤ m)]
    exact mem_sdiff.mpr ⟨mem_biUnion.mpr ⟨u,hu,he⟩,mem⟩
  have a := (card_le_card inc).trans (card_union_le _ _)
  rw [card_sdiff_of_subset (burn_mono p (show t ≤ t+1 by omega))] at a
  have mono := card_le_card (burn_mono p (show t ≤ t+1 by omega))
  omega

/-- Lower bound on the whole tail if every game is still live.
    Every shortfall of due guards through that tail is counted too. -/
theorem tail (no : ¬ ByDate (K+r)) (le : K+r ≤ m)
    (bound : (rim (burn s m)).card ≤ K) :
    2*(burn s K).card + r*(r+3) +
      2*(∑ j ∈ range r, (K - (due (burn s m) (K+j+1)).card)) ≤
      2*(burn s (K+r)).card := by
  induction r with
  | zero => simp
  | succ i ih =>
    rw [← Nat.add_assoc K i] at le no ⊢
    have last := wave no le s
    have prev := ih (fun e => no (later e (by omega))) (by omega)
    have cap : (due (burn s m) (K+i+1)).card ≤ K := by
      apply le_trans _ bound
      apply card_le_card
      intro v hv
      rw [due] at hv
      obtain ⟨a,b⟩ := mem_sdiff.mp hv
      obtain ⟨u,hu,e⟩ := mem_biUnion.mp a
      exact mem_rim.mpr ⟨b,u,inner (origin_burn s m) _ hu,e⟩
    rw [sum_range_succ]
    have eq : (i+1)*(i+1+3) = i*(i+3)+2*(i+2) := by ring
    rw [eq]
    omega

/-- A feasible finite target gives a bounded-time win. The time guarantee
    permits more than K guards. -/
theorem weighted (stop : Contained (play s m))
    (bound : (rim (burn s m)).card ≤ K)
    (area : K^2 < 6*(burn s K).card + 3*r*(r+3) +
      6*(∑ j ∈ range r, (K - (due (burn s m) (K+j+1)).card))) :
    ByDate (K+r) := by
  by_contra h
  have le : K+r ≤ m := le_of_not_gt (fun lt => h ⟨s,m,lt.le,stop⟩)
  have upper := Geom.area bound
  unfold Geom.cap at upper
  have low := tail h le bound
  have sub := card_le_card (burn_mono s le)
  have eq : 3*r*(r+3) = 3*(r*(r+3)) := by ring
  rw [eq] at area
  omega

theorem deadline (stop : Contained (play s m))
    (bound : (rim (burn s m)).card ≤ K)
    (area : K^2 < 6*(burn s K).card + 3*r*(r+3)) :
    ByDate (K+r) :=
  weighted stop bound (lt_of_lt_of_le area (Nat.le_add_right _ _))

theorem plain (stop : Contained (play s m))
    (bound : (rim (burn s m)).card ≤ K)
    (sq : K^2 ≤ 3*r^2) : ByDate (K+r) := by
  have pos : 0 < (burn s K).card := card_pos.mpr ⟨_,origin_burn s K⟩
  exact deadline stop bound (by nlinarith)

theorem example766 (stop : Contained (play s m))
    (bound : (rim (burn s m)).card ≤ 766)
    (early : 54094 ≤ (burn s 765).card) : ByDate 1061 := by
  have a := card_le_card (burn_mono s (show 765 ≤ 766 by decide))
  exact deadline (r := 295) stop bound (by norm_num; omega)

#print axioms screen
#print axioms wave
#print axioms tail
#print axioms weighted
#print axioms deadline
#print axioms plain
#print axioms example766

end Bio.hexagonal_grid_firefighter_one_per_turn.Screening
```

import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Maximum-incidence deletion for negative triples of a signed complete graph.
Edge signs are indexed by unordered pairs; true is the negative sign. -/
namespace SignedTriangles
open Finset
variable {V : Type*} [DecidableEq V]

def edgeSign (negative : Finset V → Bool) (e : Finset V) : ℤ := if negative e then -1 else 1

def triangles (negative : Finset V → Bool) (s : Finset V) : Finset (Finset V) :=
  (s.powersetCard 3).filter (fun t => (∏ e ∈ t.powersetCard 2, edgeSign negative e) = -1)

def degree (negative : Finset V → Bool) (s : Finset V) (x : V) : ℕ :=
  ((triangles negative s).filter (x ∈ ·)).card

def density (negative : Finset V → Bool) (s : Finset V) : ℚ :=
  ((triangles negative s).card : ℚ) / s.card.choose 3

theorem degree_sum (negative : Finset V → Bool) (s : Finset V) :
    ∑ x ∈ s, degree negative s x = 3 * (triangles negative s).card := by
  have heq (x : V) : degree negative s x =
      ∑ t ∈ triangles negative s, if x ∈ t then 1 else 0 := by simp [degree]
  simp_rw [heq]
  rw [sum_comm]
  calc
    _ = ∑ _t ∈ triangles negative s, 3 := by
      apply sum_congr rfl
      intro t ht
      have ht' := mem_powersetCard.mp (mem_filter.mp ht).1
      simp [inter_eq_right.mpr ht'.1, ht'.2]
    _ = _ := by simp [mul_comm]

private theorem erase_partition (negative : Finset V → Bool) (s : Finset V) (x : V) :
    degree negative s x + (triangles negative (s.erase x)).card = (triangles negative s).card := by
  have heq : triangles negative (s.erase x) = (triangles negative s).filter (x ∉ ·) := by
    ext t
    simp only [triangles, mem_filter, mem_powersetCard]
    have hsub : t ⊆ s.erase x ↔ t ⊆ s ∧ x ∉ t := by
      constructor
      · intro h
        exact ⟨h.trans (erase_subset _ _),fun hx => (notMem_erase _ _) (h hx)⟩
      · rintro ⟨hs, hx⟩ y hy
        exact mem_erase.mpr ⟨fun h => hx (h ▸ hy), hs hy⟩
    rw [hsub]
    tauto
  rw [heq]
  exact Finset.card_filter_add_card_filter_not _

/-- Deleting any vertex of maximum negative-triple incidence cannot raise density. -/
theorem delete_max_density (negative : Finset V → Bool) (s : Finset V) (hk : 4 ≤ s.card)
    (x : V) (hx : x ∈ s) (hmax : ∀ y ∈ s, degree negative s y ≤ degree negative s x) :
    density negative (s.erase x) ≤ density negative s := by
  have avg : 3 * (triangles negative s).card ≤ s.card * degree negative s x := by
    rw [← degree_sum]
    simpa using (sum_le_sum hmax)
  have hs := erase_partition negative s x
  have hprev : s.card - 1 + 1 = s.card := by omega
  have comb := Nat.choose_mul_succ_eq (s.card - 1) 3
  rw [hprev] at comb
  have hcount : s.card * (triangles negative (s.erase x)).card ≤
      (triangles negative s).card * (s.card - 3) := by
    have k3 : s.card - 3 + 3 = s.card := by omega
    nlinarith only [hs, avg, k3, congrArg (s.card * ·) hs,
      congrArg ((triangles negative s).card * ·) k3]
  have hnext : (0 : ℚ) < (s.card.choose 3 : ℚ) := by
    exact_mod_cast Nat.choose_pos (by omega : 3 ≤ s.card)
  have hbefore : (0 : ℚ) < ((s.card - 1).choose 3 : ℚ) := by
    exact_mod_cast Nat.choose_pos (by omega : 3 ≤ s.card-1)
  unfold density
  rw [card_erase_of_mem hx, div_le_div_iff₀ hbefore hnext]
  have hc : (triangles negative (s.erase x)).card * s.card.choose 3 ≤
      (triangles negative s).card * (s.card-1).choose 3 := by
    apply Nat.le_of_mul_le_mul_left (c := s.card)
    calc
      _ = (s.card * (triangles negative (s.erase x)).card) * s.card.choose 3 := by ac_rfl
      _ ≤ ((triangles negative s).card * (s.card - 3)) * s.card.choose 3 :=
        Nat.mul_le_mul_right _ hcount
      _ = (triangles negative s).card * (s.card.choose 3 * (s.card - 3)) := by ac_rfl
      _ = _ := by rw [← comb]; ac_rfl
    omega
  exact_mod_cast hc

/-- A permitted vertex-addition chain, with inherited signs on every edge.
At most two vertices have no triples and form the initial cases. -/
inductive Reachable (negative : Finset V → Bool) (limit : ℚ) : Finset V → Prop where
  | base (s : Finset V) (hsmall : s.card ≤ 2) : Reachable negative limit s
  | add {s : Finset V} (x : V) (fresh : x ∉ s) (prev : Reachable negative limit s)
      (maximum : ∀ y ∈ insert x s, degree negative (insert x s) y ≤ degree negative (insert x s) x)
      (allowed : density negative (insert x s) ≤ limit) : Reachable negative limit (insert x s)

/-- Reverse deletion: every graph below the density cutoff has an admissible chain. -/
theorem reachable_of_density (negative : Finset V → Bool) (limit : ℚ) (s : Finset V)
    (allowed : density negative s ≤ limit) : Reachable negative limit s := by
  induction s using Finset.strongInduction with
  | H s ih =>
    by_cases small : s.card ≤ 2
    · exact .base s small
    have nonempty : s.Nonempty := card_pos.mp (by omega)
    obtain ⟨x,hx,hmax⟩ := s.exists_max_image (degree negative s) nonempty
    have parent : Reachable negative limit (s.erase x) := by
      by_cases k : 4 ≤ s.card
      · exact ih (s.erase x) (erase_ssubset hx) ((delete_max_density negative s k x hx hmax).trans allowed)
      · apply Reachable.base
        rw [card_erase_of_mem hx]
        omega
    have recover := insert_erase hx
    exact recover ▸ Reachable.add x (notMem_erase _ _) parent (recover.symm ▸ hmax) (recover.symm ▸ allowed)

#print axioms delete_max_density
#print axioms reachable_of_density
end SignedTriangles

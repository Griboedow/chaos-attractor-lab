import CombAttraction

/-!
Countably many genuine junctions. For every tooth position a,
removing (a,0) leaves exactly three nonempty connected components.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb

def components (X : Set Plane) := connectedComponentIn X '' X

def Trivalent (p : Plane) : Prop :=
  p ∈ D ∧ ∃ A B C : Set Plane, A ≠ B ∧ A ≠ C ∧ B ≠ C ∧ components (D \ {p}) = {A,B,C}

/-- Restricting the first coordinate to any interval preserves connectedness
when the slice is nonempty. -/
theorem slice_preconnected (U : Set ℝ) (hu : OrdConnected U) :
    IsPreconnected (D ∩ Prod.fst ⁻¹' U) := by
  let L := (I ∩ U) ×ˢ ({0} : Set ℝ)
  let V := fun p : Plane => {p.1} ×ˢ Icc 0 p.2
  have hc : IsPreconnected L :=
    (ordConnected_Icc.inter hu).isPreconnected.prod isPreconnected_singleton
  have hl : L ⊆ D ∩ Prod.fst ⁻¹' U := by
    rintro ⟨x,y⟩ ⟨⟨hx,hy⟩,he⟩
    exact ⟨⟨hx,Or.inl he⟩,hy⟩
  have stem (p : Plane) (hp : p ∈ D ∩ Prod.fst ⁻¹' U) :
      V p ⊆ D ∩ Prod.fst ⁻¹' U ∧ p ∈ V p ∧ (p.1,0) ∈ V p ∧ (p.1,0) ∈ L := by
    have h0 := (coords hp.1).2.1
    refine ⟨?_,⟨rfl,h0,le_rfl⟩,⟨rfl,le_rfl,h0⟩,⟨hp.1.1,hp.2⟩,rfl⟩
    rintro ⟨x,y⟩ ⟨hx,hy,hy'⟩
    change x = p.1 at hx
    subst x
    refine ⟨⟨hp.1.1,?_⟩,hp.2⟩
    rcases hp.1.2 with he | ⟨ha,_,hb⟩
    · exact Or.inl (le_antisymm (hy'.trans_eq he) hy)
    · exact Or.inr ⟨ha,hy,hy'.trans hb⟩
  apply isPreconnected_of_forall_pair
  intro p hp q hq
  obtain ⟨sp,mp,vp,lp⟩ := stem p hp
  obtain ⟨sq,mq,vq,lq⟩ := stem q hq
  have hv (z : Plane) : IsPreconnected (V z) := isPreconnected_singleton.prod isPreconnected_Icc
  exact ⟨L ∪ V p ∪ V q,union_subset (union_subset hl sp) sq,Or.inl (Or.inr mp),Or.inr mq,
    (hc.union _ lp vp (hv p)).union _ (Or.inl lq) vq (hv q)⟩

def west (a : ℝ) := {p : Plane | p.1 < a}
def east (a : ℝ) := {p : Plane | a < p.1}
def north (a : ℝ) := {p : Plane | p.1 ∈ Ioo (a/2) (2*a) ∧ 0 < p.2}

theorem isolated {a b : ℝ} (ha : a ∈ teeth) (hb : b ∈ teeth)
    (h : b ∈ Ioo (a/2) (2*a)) : b = a := by
  obtain ⟨i,hi⟩ := ha
  obtain ⟨j,hj⟩ := hb
  change r (i+1) = a at hi
  change r (j+1) = b at hj
  subst a b
  rcases lt_trichotomy i j with hl|he|hg
  · have h' := r_anti (show i+1+1 ≤ j+1 by omega)
    rw [r_succ (i+1)] at h'
    exact False.elim (h.1.not_ge h')
  · rw [he]
  · have h' := r_anti (show j+1+1 ≤ i+1 by omega)
    rw [r_succ (j+1)] at h'
    linarith [h.2]

theorem north_iff {a : ℝ} (ha : a ∈ teeth) {p : Plane} (hp : p ∈ D) :
    p ∈ north a ↔ p.1 = a ∧ 0 < p.2 := by
  constructor
  · rintro ⟨hm,hp'⟩
    rcases hp.2 with he | ⟨hb,_⟩
    · exact False.elim (hp'.ne' he)
    · exact ⟨isolated ha hb hm,hp'⟩
  · rintro ⟨he,hp'⟩
    have h0 := (tooth_bounds' ha).1
    exact ⟨⟨by linarith,by linarith⟩,hp'⟩

theorem single_arm {X A B : Set Plane} (oa : IsOpen A) (ob : IsOpen B)
    (h : X ⊆ A ∪ B) (sep : ∀ x ∈ X, x ∈ A → x ∉ B) (hc : IsPreconnected (X ∩ A))
    {x : Plane} (hx : x ∈ X ∩ A) : connectedComponentIn X x = X ∩ A := by
  let C := connectedComponentIn X x
  have sub : C ⊆ X := connectedComponentIn_subset _ _
  have mem : x ∈ C := mem_connectedComponentIn hx.1
  have hs : C ∩ (A ∩ B) = ∅ :=
    eq_empty_of_forall_notMem (fun y hy => sep y (sub hy.1) hy.2.1 hy.2.2)
  have hc' : IsPreconnected C := isPreconnected_connectedComponentIn
  have hl := (isPreconnected_iff_subset_of_disjoint.mp hc') A B oa ob (sub.trans h) hs
  have ha := hl.resolve_right (fun k => sep x hx.1 hx.2 (k mem))
  exact Subset.antisymm (subset_inter sub ha) (hc.subset_connectedComponentIn hx inter_subset_left)

theorem junction {a : ℝ} (ha : a ∈ teeth) : Trivalent (a,0) := by
  let X := D \ {(a,(0:ℝ))}
  let L := X ∩ west a
  let R := X ∩ east a
  let V := X ∩ north a
  obtain ⟨ha0,ha1⟩ := tooth_bounds' ha
  have hx : a ∈ I := ⟨ha0.le,by linarith⟩
  have openL : IsOpen (west a) := isOpen_lt continuous_fst continuous_const
  have openR : IsOpen (east a) := isOpen_lt continuous_const continuous_fst
  have openV : IsOpen (north a) :=
    (isOpen_Ioo.preimage continuous_fst).inter (isOpen_lt continuous_const continuous_snd)
  have lc : IsPreconnected L := by
    have he : L = D ∩ Prod.fst ⁻¹' Iio a := by
      ext p
      refine ⟨fun h => ⟨h.1.1,h.2⟩,fun h => ⟨⟨h.1,?_⟩,h.2⟩⟩
      intro hp
      exact (show p.1 < a from h.2).ne (congrArg Prod.fst (show p = (a,0) from hp))
    rw [he]
    exact slice_preconnected _ ordConnected_Iio
  have rc : IsPreconnected R := by
    have he : R = D ∩ Prod.fst ⁻¹' Ioi a := by
      ext p
      refine ⟨fun h => ⟨h.1.1,h.2⟩,fun h => ⟨⟨h.1,?_⟩,h.2⟩⟩
      intro hp
      exact (show a < p.1 from h.2).ne' (congrArg Prod.fst (show p = (a,0) from hp))
    rw [he]
    exact slice_preconnected _ ordConnected_Ioi
  have vc : IsPreconnected V := by
    have he : V = {a} ×ˢ Ioc 0 a := by
      ext p
      constructor
      · intro hp
        obtain ⟨h,h'⟩ := (north_iff ha hp.1.1).mp hp.2
        refine ⟨h,h',?_⟩
        rcases hp.1.1.2 with he | ⟨_,_,hd⟩
        · exact False.elim (h'.ne' he)
        · exact hd.trans_eq h
      · rintro ⟨(h : p.1 = a),h',h''⟩
        have hp : p ∈ D := ⟨h.symm ▸ hx,Or.inr ⟨h.symm ▸ ha,h'.le,h''.trans_eq h.symm⟩⟩
        exact ⟨⟨hp,fun e => h'.ne' (congrArg Prod.snd (show p = (a,0) from e))⟩,
          (north_iff ha hp).mpr ⟨h,h'⟩⟩
    rw [he]
    exact isPreconnected_singleton.prod isPreconnected_Ioc
  have hl : (0:Plane) ∈ L := ⟨⟨zero_mem,fun e => ha0.ne
    (congrArg Prod.fst (show (0:Plane) = (a,0) from e))⟩,ha0⟩
  have hr : ((1:ℝ),0) ∈ R := by
    have h1 : a < 1 := by linarith
    exact ⟨⟨mem_spine ⟨zero_le_one,le_rfl⟩,fun e => h1.ne'
      (congrArg Prod.fst (show ((1:ℝ),(0:ℝ)) = (a,0) from e))⟩,h1⟩
  have hv : (a,a) ∈ V := by
    have hh : (a,a) ∈ D := ⟨hx,Or.inr ⟨ha,ha0.le,le_rfl⟩⟩
    exact ⟨⟨hh,fun e => ha0.ne' (congrArg Prod.snd (show (a,a) = (a,0) from e))⟩,
      (north_iff ha hh).mpr ⟨rfl,ha0⟩⟩
  have cover : ∀ p ∈ X, p ∈ west a ∨ p ∈ east a ∨ p ∈ north a := by
    intro p hp
    rcases lt_trichotomy p.1 a with hl|he|hr
    · exact Or.inl hl
    · have hne : p.2 ≠ 0 := fun h => hp.2 (Prod.ext he h)
      exact Or.inr (Or.inr ((north_iff ha hp.1).mpr
        ⟨he,lt_of_le_of_ne (coords hp.1).2.1 hne.symm⟩))
    · exact Or.inr (Or.inl hr)
  have left {p} (hp : p ∈ L) : connectedComponentIn X p = L :=
    single_arm openL (openR.union openV) (fun x h => cover x h)
      (fun x h hx ht => ht.elim (not_lt_of_ge (le_of_lt (show x.1 < a from hx)))
        (fun hh => (show x.1 < a from hx).ne ((north_iff ha h.1).mp hh).1)) lc hp
  have right {p} (hp : p ∈ R) : connectedComponentIn X p = R :=
    single_arm openR (openL.union openV) (fun x h => (cover x h).elim
      (fun z => Or.inr (Or.inl z)) (fun z => z.imp_right Or.inr))
      (fun x h hx ht => ht.elim (not_lt_of_ge (le_of_lt (show a < x.1 from hx)))
        (fun hh => (show a < x.1 from hx).ne' ((north_iff ha h.1).mp hh).1)) rc hp
  have upper {p} (hp : p ∈ V) : connectedComponentIn X p = V :=
    single_arm openV (openL.union openR) (fun x h => (cover x h).elim
      (fun z => Or.inr (Or.inl z)) (fun z => z.elim (fun w => Or.inr (Or.inr w)) Or.inl))
      (fun x h hx ht => by
        have he := ((north_iff ha h.1).mp hx).1
        exact ht.elim (fun hh => (show x.1 < a from hh).ne he)
          (fun hh => (show a < x.1 from hh).ne' he)) vc hp
  refine ⟨mem_spine hx,L,R,V,?_,?_,?_,?_⟩
  · intro he
    have h' : (0:Plane) ∈ R := he ▸ hl
    exact ha0.not_gt h'.2
  · intro he
    have h' : (a,a) ∈ L := he.symm ▸ hv
    exact (lt_irrefl a) h'.2
  · intro he
    have h' : (a,a) ∈ R := he.symm ▸ hv
    exact (lt_irrefl a) h'.2
  · apply Subset.antisymm
    · rintro _ ⟨p,hp,rfl⟩
      rcases cover p hp with h|h|h
      · exact Or.inl (left ⟨hp,h⟩)
      · exact Or.inr (Or.inl (right ⟨hp,h⟩))
      · exact Or.inr (Or.inr (upper ⟨hp,h⟩))
    · intro Z hZ
      rcases hZ with h|h|h
      · exact ⟨_,hl.1,(left hl).trans h.symm⟩
      · exact ⟨_,hr.1,(right hr).trans h.symm⟩
      · exact ⟨_,hv.1,(upper hv).trans (show Z = V from h).symm⟩

theorem infinitely_many_junctions : {p | Trivalent p}.Infinite := by
  let f := fun n : ℕ => (r (n+1),(0:ℝ))
  have hi : Injective f := by
    intro i j h
    exact Nat.succ.inj (r_strict.injective (congrArg Prod.fst h))
  apply (infinite_range_of_injective hi).mono
  rintro _ ⟨n,rfl⟩
  exact junction (tooth_mem n)
end Comb

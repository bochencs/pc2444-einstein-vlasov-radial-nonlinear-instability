import Mathlib.MeasureTheory.Integral.DominatedConvergence
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Analysis.SpecialFunctions.Pow.Continuity

/-!
# PC-2444 · Eleven reductions for radial Einstein–Vlasov instability

The first four theorems concern the cutoff, characteristic energy, lapse and flux.
The analytic reductions cover integrated remainders, compact test families and
integration along a path. The cone theorems derive finite observable exit from
block and observation estimates for a positive-time evolution relation.
PROOF.md establishes these hypotheses for the Einstein–Vlasov flow.
-/
open Filter Topology Set
namespace PC2444

/-- A finite right derivative and the stated lower bound force k ≥ 1. -/
theorem cutoff_index {Φ : ℝ → ℝ} {k c d : ℝ}
    (hz : Φ 0 = 0) (hc : 0 < c)
    (hd : HasDerivWithinAt Φ d (Ici 0) 0)
    (hl : ∀ᶠ x in 𝓝[>] (0 : ℝ), c * x ^ k ≤ Φ x) : 1 ≤ k := by
  by_contra! hk
  have h₁ := (hasDerivWithinAt_iff_tendsto_slope' (show (0 : ℝ) ∉ Ioi 0 by simp)).mp
    hd.Ioi_of_Ici
  have h₂ := (tendsto_id.mono_left (nhdsWithin_le_nhds :
    𝓝[>] (0 : ℝ) ≤ 𝓝 0)).rpow_const_nhds_zero (sub_pos.mpr hk)
  have h := h₁.mul h₂
  have bad : c ≤ d * 0 := by
    apply ge_of_tendsto h
    filter_upwards [hl, self_mem_nhdsWithin] with x hx hpos
    have xp : 0 < x := hpos
    change c ≤ slope Φ 0 x * x ^ (1 - k)
    rw [slope_def_field, hz, sub_zero, sub_zero, Real.rpow_sub xp, Real.rpow_one,
      ← mul_div_assoc, div_mul_cancel₀ _ xp.ne']
    exact (le_div_iff₀ (Real.rpow_pos_of_pos xp k)).mpr hx
  simpa using (not_le.mpr hc) (by simpa using bad)

/-- The chain rule along a characteristic. M is the value of μ on the curve,
    V is the particle energy factor, and b is the ratio w/V. -/
theorem energy_derivative {M V : ℝ → ℝ} {t mt mr lt' a b : ℝ}
    (hm : HasDerivAt M (mt + mr * a * b) t)
    (hv : HasDerivAt V (-(lt' * b^2 + mr * a * b) * V t) t) :
    HasDerivAt (fun s => Real.exp (M s) * V s)
      (Real.exp (M t) * V t * (mt - lt' * b^2)) t := by
  convert hm.exp.mul hv using 1
  ring

/-- Exact subtraction of the two radial lapse constraints.
    K is 4πr and L is exp(2λ). -/
theorem lapse_difference {r L m m₀ P P₀ g g₀ K : ℝ}
    (hr : 0 < r) (hL : L * (1 - 2*m/r) = 1)
    (hg : (1 - 2*m/r)*g = m/r^2 + K*P)
    (hg₀ : (1 - 2*m₀/r)*g₀ = m₀/r^2 + K*P₀) :
    g - g₀ = L * ((1 + 2*r*g₀)*((m-m₀)/r^2) + K*(P-P₀)) := by
  have step : (1 - 2*m/r)*(g - g₀) =
      (1 + 2*r*g₀)*((m-m₀)/r^2) + K*(P-P₀) := by
    field_simp at hg hg₀ ⊢
    linear_combination hg - hg₀
  rw [← step, ← mul_assoc, hL, one_mul]

/-- J is the exterior integral of j. Jdot is its derivative along a curve.
    B denotes (1 + 2 r μ'₀) Δm/r². -/
theorem flux_cancellation {a b L K B dp j G Jdot lt' dg : ℝ}
    (hl : lt' = -K * a * L * j) (hg : dg = L * (B + K * dp))
    (hj : Jdot = a * dp - a * b * j + G) :
    a * b * dg + lt' * b^2 = a * b * L * B + K * L * b * (Jdot - G) := by
  rw [hl, hg, hj]
  ring

/-- Quantitative block estimate used as a hypothesis below. Here S measures
    size in the shifted energy variable, and A the unstable projection.
    The tolerances may depend on the length of the block. -/
def BlockEstimates {X : Type*} (R : X → X → Prop) (S A : X → ℝ)
    (q C : ℝ) (b : ℕ → ℝ) : Prop :=
  ∀ n : ℕ, 0 < n → ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧ ∃ K : ℝ, 1 ≤ K ∧
    ∀ x, 0 < S x → S x ≤ δ → ∃ y, R x y ∧ S y ≤ K * S x ∧
      q^n * A x ≤ A y + ε * S x ∧
      S y ≤ C * q^n * A x + (b n + ε) * S x

/-- In a sufficiently wide cone a single block at a sufficiently large fixed
    time expands the unstable amplitude and preserves the cone. -/
theorem choose_block {X : Type*} {R : X → X → Prop} {S A : X → ℝ}
    {q C L : ℝ} {b : ℕ → ℝ}
    (hq : 1 < q) (hb : Tendsto (fun n => b n / q^n) atTop (𝓝 0))
    (hL : 1 ≤ L) (hC : 4*C ≤ L) (h : BlockEstimates R S A q C b) :
    ∃ δ : ℝ, 0 < δ ∧ ∃ K : ℝ, 1 ≤ K ∧
      ∀ x, 0 < S x → S x ≤ δ → S x ≤ L * A x →
      ∃ y, R x y ∧ S y ≤ K * S x ∧ 2 * A x ≤ A y ∧ S y ≤ L * A y := by
  have hg := (tendsto_pow_atTop_atTop_of_one_lt hq).eventually (eventually_ge_atTop 4)
  have ht := hb.eventually (eventually_lt_nhds (show (0:ℝ) < 1/8 by norm_num))
  obtain ⟨n, hn, hq4, ht'⟩ := ((eventually_gt_atTop (0:ℕ)).and (hg.and ht)).exists
  have lp : 0 < L := by linarith
  have qp : 0 < q^n := by linarith
  have hn' : b n ≤ q^n/8 := by
    have := (div_lt_iff₀ qp).mp ht'
    linarith
  let ε := q^n/(8*L)
  have ep : 0 < ε := by unfold ε; positivity
  have eL : ε * L = q^n/8 := by unfold ε; field_simp
  have eq : ε ≤ q^n/8 := by nlinarith
  obtain ⟨δ,hd,K,hK,H⟩ := h n hn ε ep
  refine ⟨δ,hd,K,hK,?_⟩
  intro x hx hδ hcone
  obtain ⟨y,hr,hs,ha,hu⟩ := H x hx hδ
  have ap : 0 < A x := pos_of_mul_pos_right (hx.trans_le hcone) lp.le
  have err : ε * S x ≤ q^n/8 * A x := by
    rw [← eL, mul_assoc]
    exact mul_le_mul_of_nonneg_left hcone ep.le
  have grow : q^n/2 * A x ≤ A y := by nlinarith [mul_pos qp ap]
  refine ⟨y,hr,hs,?_,?_⟩
  · exact le_trans (mul_le_mul_of_nonneg_right (by linarith : 2 ≤ q^n/2) ap.le) grow
  · calc
      S y ≤ C * q^n * A x + (b n + ε) * S x := hu
      _ ≤ (L/4) * q^n * A x + (q^n/4) * S x := by
        exact add_le_add (mul_le_mul_of_nonneg_right
          (mul_le_mul_of_nonneg_right (by linarith) qp.le) ap.le)
          (mul_le_mul_of_nonneg_right (by linarith) hx.le)
      _ ≤ (L/4) * q^n * A x + (q^n/4) * (L * A x) := by
        exact add_le_add le_rfl (mul_le_mul_of_nonneg_left hcone (by positivity))
      _ = L * (q^n/2 * A x) := by ring
      _ ≤ L * A y := mul_le_mul_of_nonneg_left grow lp.le

/-- Finite exit in an observable D, with one common lower bound for all
    sufficiently small data in the cone. R describes positive-time steps
    within the region where the block estimates apply. -/
theorem observable_exit {X : Type*} {R : X → X → Prop} {S A D : X → ℝ}
    {q C L M F r : ℝ} {b : ℕ → ℝ}
    (hq : 1 < q) (hb : Tendsto (fun n => b n / q^n) atTop (𝓝 0))
    (hL : 1 ≤ L) (hC : 4*C ≤ L) (h : BlockEstimates R S A q C b)
    (hS : ∀ x, 0 < S x) (hM : 0 < M) (hA : ∀ x, A x ≤ M * S x)
    (hF : 0 < F) (hr : 0 < r)
    (obs : ∀ x, S x ≤ r → S x ≤ L * A x → S x ≤ F * D x) :
    ∃ δ c : ℝ, 0 < δ ∧ 0 < c ∧
      ∀ x, S x ≤ δ → S x ≤ L * A x →
        ∃ y, Relation.TransGen R x y ∧ c ≤ D y := by
  obtain ⟨d,hd,K,hK,step⟩ := choose_block hq hb hL hC h
  have kp : 0 < K := by linarith
  let δ := min d (r/K)
  have pd : 0 < δ := lt_min hd (div_pos hr kp)
  have ds : δ ≤ d := min_le_left _ _
  have dr : K * δ ≤ r := by
    rw [mul_comm]
    exact (le_div_iff₀ kp).mp (min_le_right _ _)
  refine ⟨δ,δ/F,pd,div_pos pd hF,?_⟩
  intro x hx hc
  have lp : 0 < L := by linarith
  have ax : 0 < A x := pos_of_mul_pos_right ((hS x).trans_le hc) lp.le
  by_contra nope
  have run : ∀ n : ℕ, ∃ y, Relation.ReflTransGen R x y ∧ S y ≤ δ ∧
      S y ≤ L * A y ∧ 2^n * A x ≤ A y := by
    intro n
    induction n with
    | zero => exact ⟨x,.refl,hx,hc,by simp⟩
    | succ n ih =>
      obtain ⟨y,path,sy,cy,ay⟩ := ih
      obtain ⟨z,edge,sz,az,cz⟩ := step y (hS y) (sy.trans ds) cy
      have path' : Relation.TransGen R x z :=
        Relation.TransGen.tail' path edge
      have sz' : S z ≤ r :=
        sz.trans ((mul_le_mul_of_nonneg_left sy kp.le).trans dr)
      have small : S z ≤ δ := by
        by_contra! hbig
        exact nope ⟨z,path',(div_le_iff₀ hF).mpr
          (by rw [mul_comm]; exact hbig.le.trans (obs z sz' cz))⟩
      refine ⟨z,path.tail edge,small,cz,?_⟩
      rw [pow_succ',mul_assoc]
      exact (mul_le_mul_of_nonneg_left ay (by norm_num : (0:ℝ) ≤ 2)).trans az
  have grow := (tendsto_pow_atTop_atTop_of_one_lt (show (1:ℝ) < 2 by norm_num)).atTop_mul_const ax
  obtain ⟨n,hn⟩ := (grow.eventually (eventually_gt_atTop (M * δ))).exists
  obtain ⟨y,_,sy,_,ay⟩ := run n
  exact (not_le.mpr hn) (ay.trans ((hA y).trans (mul_le_mul_of_nonneg_left sy hM.le)))


/-- The compactness upgrade used in (8). E may be the normalized error
    against a test, with a supremum taken over a fixed time interval. -/
theorem uniform_tests {Y I : Type*} [PseudoMetricSpace Y] {l : Filter I}
    {tests K : Set Y} (dense : Dense tests) (compact : IsCompact K)
    {E : I → Y → ℝ} {B : ℝ} (pos : 0 < B)
    (equicont : ∀ᶠ i in l, ∀ x y, E i x ≤ E i y + B * dist x y)
    (weak : ∀ y ∈ tests, Tendsto (fun i => E i y) l (𝓝 0))
    {ε : ℝ} (he : 0 < ε) : ∀ᶠ i in l, ∀ x ∈ K, E i x < ε := by
  let r := ε / 2 / B
  have rp : 0 < r := by unfold r; positivity
  have cover : K ⊆ ⋃ y ∈ tests, Metric.ball y r := by
    intro x _
    obtain ⟨y, hy, hd⟩ := dense.exists_dist_lt x rp
    exact mem_iUnion₂.mpr ⟨y,hy,Metric.mem_ball.mpr hd⟩
  obtain ⟨s, sub, fin, cv⟩ :=
    compact.elim_finite_subcover_image (fun _ _ => Metric.isOpen_ball) cover
  have bound : ∀ᶠ i in l, ∀ y ∈ s, E i y < ε / 2 := by
    rw [eventually_all_finite fin]
    exact fun y hy => (weak y (sub hy)).eventually (eventually_lt_nhds (half_pos he))
  filter_upwards [bound,equicont] with i hb hu
  intro x hx
  obtain ⟨y,hy,hd⟩ := mem_iUnion₂.mp (cv hx)
  have hdist : B * dist x y < ε/2 := by
    rw [mul_comm]
    exact (lt_div_iff₀ pos).mp (Metric.mem_ball.mp hd)
  linarith [hu x y, hb y hy]

/-- Passing from the projected kinetic energy to the measured distance. -/
theorem cone_observation {S A D L C η : ℝ} (sp : 0 < S)
    (hp : S ≤ L*A) (herr : 2*C*L^2*η ≤ 1)
    (energy : A^2 ≤ C*S*(D + η*S)) :
    S ≤ (2*C*L^2)*D := by
  have sq : S^2 ≤ (L*A)^2 := pow_le_pow_left₀ sp.le hp 2
  have est := mul_le_mul_of_nonneg_left energy (sq_nonneg L)
  have small := mul_le_mul_of_nonneg_right herr (sq_nonneg S)
  apply le_of_mul_le_mul_left _ sp
  nlinarith only [sq,est,small]

/-- A version with exponential rates, a vanishing error in the energy
    observation, and an explicit sequence of admissible seeds. The PDE
    hypotheses are visible in h, energy, and the size and seed estimates. -/
theorem exit_for_seeds {X : Type*} {R : X → X → Prop} {S A D : X → ℝ}
    {γ ν C L M P : ℝ} (hg : 0 < γ) (hv : ν < γ)
    (hL : 1 ≤ L) (hc : 4*C ≤ L)
    (h : BlockEstimates R S A (Real.exp γ) C (fun n => C * Real.exp ν ^ n))
    (hS : ∀ x, 0 < S x) (hM : 0 < M) (hA : ∀ x, A x ≤ M * S x)
    (hp : 0 < P)
    (energy : ∀ η : ℝ, 0 < η → ∃ r : ℝ, 0 < r ∧
      ∀ x, S x ≤ r → A x ^ 2 ≤ P * S x * (D x + η * S x))
    {seed : ℕ → X} (small : Tendsto (fun i => S (seed i)) atTop (𝓝 0))
    (cone : ∀ᶠ i in atTop, S (seed i) ≤ L * A (seed i)) :
    ∃ c : ℝ, 0 < c ∧ ∀ᶠ i in atTop,
      ∃ y, Relation.TransGen R (seed i) y ∧ c ≤ D y := by
  have eg := Real.exp_pos γ
  have less : Real.exp ν / Real.exp γ < 1 :=
    (div_lt_one eg).mpr (Real.exp_lt_exp.mpr hv)
  have dec := (tendsto_pow_atTop_nhds_zero_of_lt_one
    (div_nonneg (Real.exp_pos ν).le eg.le) less).const_mul C
  simp only [div_pow, ← mul_div_assoc, mul_zero] at dec
  have lp : 0 < L := by linarith
  have fp : 0 < 2*P*L^2 := by positivity
  obtain ⟨r,hr,obs⟩ := energy (1/(2*P*L^2)) (by positivity)
  have ob : ∀ x, S x ≤ r → S x ≤ L * A x → S x ≤ (2*P*L^2)*D x := by
    intro x hx hcone
    apply cone_observation (hS x) hcone _ (obs x hx)
    rw [mul_one_div, div_self fp.ne']
  obtain ⟨δ,c,pd,pc,ex⟩ := observable_exit (Real.one_lt_exp_iff.mpr hg)
    dec hL hc h hS hM hA fp hr ob
  refine ⟨c,pc,?_⟩
  filter_upwards [small.eventually_le_const pd,cone] with i hi ci
  exact ex _ hi ci


open MeasureTheory

/-- Integrated Taylor remainder in (4), valid even for a corner at the
    cutoff when the corresponding level set has measure zero. The label
    perturbations can vary with the point and the sequence index. -/
theorem integrated_remainder {Z : Type*} [MeasurableSpace Z]
    {μ : Measure Z} [IsFiniteMeasure μ] {F : ℝ → ℝ} {z d : Z → ℝ}
    {L : ℝ} (lp : 0 < L) (lip : ∀ x y, |F x - F y| ≤ L * |x - y|)
    (der : ∀ᵐ x ∂μ, HasDerivAt F (d x) (z x)) (db : ∀ᵐ x ∂μ, |d x| ≤ L)
    {S : ℕ → ℝ} {u : ℕ → Z → ℝ} (sp : ∀ i, 0 < S i)
    (sm : Tendsto S atTop (𝓝 0)) (ub : ∀ i x, |u i x| ≤ S i)
    (meas : ∀ i, AEStronglyMeasurable
      (fun x => |F (z x + u i x) - F (z x) - u i x * d x| / S i) μ) :
    Tendsto (fun i => ∫ x, |F (z x + u i x) - F (z x) - u i x * d x| / S i ∂μ)
      atTop (𝓝 0) := by
  let rem := fun (i : ℕ) (x : Z) => |F (z x + u i x) - F (z x) - u i x * d x| / S i
  have major : ∀ i, ∀ᵐ x ∂μ, ‖rem i x‖ ≤ 2*L := by
    intro i
    filter_upwards [db] with x dx
    have h := lip (z x + u i x) (z x)
    rw [add_sub_cancel_left] at h
    have h₁ := h.trans (mul_le_mul_of_nonneg_left (ub i x) lp.le)
    have h₂ : |u i x * d x| ≤ S i * L := by
      rw [abs_mul]
      exact mul_le_mul (ub i x) dx (abs_nonneg _) (sp i).le
    have h₃ := abs_sub (F (z x + u i x) - F (z x)) (u i x * d x)
    have si := sp i
    unfold rem
    rw [Real.norm_eq_abs,abs_of_nonneg (by positivity : 0 ≤ |_ - _| / S i)]
    apply (div_le_iff₀ si).mpr
    linarith
  have lim : ∀ᵐ x ∂μ, Tendsto (fun i => rem i x) atTop (𝓝 0) := by
    filter_upwards [der] with x dx
    have xu : Tendsto (fun i => z x + u i x) atTop (𝓝 (z x)) := by
      apply Metric.tendsto_nhds.mpr
      intro ε he
      filter_upwards [sm.eventually (eventually_lt_nhds he)] with i hi
      simpa [Real.dist_eq] using (ub i x).trans_lt hi
    apply Metric.tendsto_nhds.mpr
    intro ε he
    filter_upwards [xu.eventually (dx.isLittleO.bound (half_pos he))] with i hi
    simp only [add_sub_cancel_left,smul_eq_mul,Real.norm_eq_abs] at hi
    have h := hi.trans (mul_le_mul_of_nonneg_left (ub i x) (half_pos he).le)
    have si := sp i
    unfold rem
    rw [Real.dist_eq,sub_zero,abs_of_nonneg (by positivity : 0 ≤ |_ - _| / S i)]
    exact (div_lt_iff₀ si).mpr (h.trans_lt (mul_lt_mul_of_pos_right (half_lt_self he) si))
  simpa using tendsto_integral_of_dominated_convergence (μ := μ) (F := rem)
    (f := fun _ => (0:ℝ)) (fun _ => 2*L) meas (integrable_const _) major lim

/-- Exact integration along a path. H is the nonlocal or central source.
    Integration by parts moves the derivative from the current primitive J to P. -/
theorem path_integral {u P J H g p j : ℝ → ℝ} {T : ℝ}
    (hu : ∀ t ∈ uIcc 0 T, HasDerivAt u (H t + P t * (j t - g t)) t)
    (hP : ∀ t ∈ uIcc 0 T, HasDerivAt P (p t) t)
    (hJ : ∀ t ∈ uIcc 0 T, HasDerivAt J (j t) t)
    (hi : IntervalIntegrable (fun t => H t - P t * g t - p t * J t) volume 0 T) :
    u T - u 0 = P T * J T - P 0 * J 0 +
      ∫ t in (0:ℝ)..T, H t - P t * g t - p t * J t := by
  have deriv : ∀ t ∈ uIcc 0 T,
      HasDerivAt (fun s => u s - P s * J s) (H t - P t * g t - p t * J t) t := by
    intro t ht
    convert (hu t ht).sub ((hP t ht).mul (hJ t ht)) using 1
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt deriv hi]
  ring

#print axioms integrated_remainder
#print axioms path_integral
#print axioms uniform_tests
#print axioms cone_observation
#print axioms exit_for_seeds
#print axioms cutoff_index
#print axioms energy_derivative
#print axioms lapse_difference
#print axioms flux_cancellation
#print axioms choose_block
#print axioms observable_exit

end PC2444

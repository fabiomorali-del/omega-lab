import Mathlib
open Set
noncomputable def c1 (r : ℝ) : ℝ := Real.sqrt (1 + (-2) * (1/r))
-- teste A: unfold + fun_prop
example : ContinuousOn (fun r : ℝ => c1 r) (Set.Ioi 0) := by
  unfold c1; fun_prop
-- teste B: unfold + continuity
example : ContinuousOn (fun r : ℝ => c1 r) (Set.Ioi 0) := by
  unfold c1; continuity
noncomputable def c2 (r : ℝ) : ℝ := (-3) * (1/(r*r*r))
example : ContinuousOn (fun r : ℝ => c2 r) (Set.Ioi 0) := by
  unfold c2; fun_prop
noncomputable def c3 (b : ℝ) : ℝ := (2:ℝ) * Real.cosh b
example : ContinuousOn (fun b : ℝ => c3 b) (Set.Ioi 0) := by
  unfold c3; fun_prop
example : ContinuousOn (fun b : ℝ => c3 b) (Set.Ioi 0) := by
  unfold c3; continuity
noncomputable def c4 (r : ℝ) : ℝ := Real.exp (-(r*r)) * Real.sin (2/r)
example : ContinuousOn (fun r : ℝ => c4 r) (Set.Ioi 0) := by
  unfold c4; fun_prop

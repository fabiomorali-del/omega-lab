import Mathlib

namespace OmegaAuto

/-- Expressao candidata descoberta por regressao simbolica. -/
noncomputable def cand (r : ℝ) : ℝ := Real.sqrt ((1 : ℝ) + ((-2 : ℝ) * ((1 : ℝ) / r)))

/-- Sentinela: a definicao tem tipo, logo e bem-definida por construcao. -/
theorem cand_well_defined (r : ℝ) : ∃ y : ℝ, cand r = y := ⟨_, rfl⟩

/-- Round-trip numerico: valores em pontos amostrados, comparados em Python. -/
def probePoints : List (ℝ) := [
  (2.5 : ℝ), (5.0 : ℝ), (7.5 : ℝ), (10.0 : ℝ), (12.5 : ℝ), (15.0 : ℝ), (17.5 : ℝ), (20.0 : ℝ)
]

/-- Valor exato em ponto racional: cand(2) = 0. -/
theorem cand_at_2 : cand (2 : ℝ) = (0 : ℝ) := by
  unfold cand
  norm_num

/-- Valor exato em ponto racional: cand(8/3) = 1/2. -/
theorem cand_at_8_3 : cand (8 / 3 : ℝ) = (1 / 2 : ℝ) := by
  unfold cand
  norm_num

/-- Valor exato em ponto racional: cand(32/7) = 3/4. -/
theorem cand_at_32_7 : cand (32 / 7 : ℝ) = (3 / 4 : ℝ) := by
  unfold cand
  norm_num

/-- Continuidade em (0, oo), provada por TERMO SINTETIZADO.

    H9: o termo e construido recursivamente na arvore da expressao
    com ContinuousOn.add/mul/div/sqrt/pow/comp. Nao usa `fun_prop`,
    que falha em formas arbitrarias. -/
theorem cand_continuous : ContinuousOn (fun r : ℝ => cand r) (Set.Ioi 0) :=
  (ContinuousOn.sqrt (α := ℝ) (ContinuousOn.add (M := ℝ) (X := ℝ) continuousOn_const (α := ℝ) (β := ℝ) (ContinuousOn.div (α := ℝ) (G₀ := ℝ) continuousOn_const (α := ℝ) (β := ℝ) continuousOn_id (α := ℝ) (by intro x hx; exact ne_of_gt hx))))

end OmegaAuto

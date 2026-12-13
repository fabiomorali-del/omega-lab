import Mathlib

namespace OmegaAuto

/-- Expressao candidata descoberta por regressao simbolica. -/
noncomputable def cand (r : ℝ) : ℝ := ((-3 : ℝ) * ((1 : ℝ) / (r ^ 3)))

/-- Sentinela: a definicao tem tipo, logo e bem-definida por construcao. -/
theorem cand_well_defined (r : ℝ) : ∃ y : ℝ, cand r = y := ⟨_, rfl⟩

/-- Round-trip numerico: valores em pontos amostrados, comparados em Python. -/
def probePoints : List (ℝ) := [
  (1.0 : ℝ), (1.5714285714285714 : ℝ), (2.142857142857143 : ℝ), (2.7142857142857144 : ℝ), (3.2857142857142856 : ℝ), (3.8571428571428568 : ℝ), (4.428571428571429 : ℝ), (5.0 : ℝ)
]

/-- Continuidade em (0, oo), provada por TERMO SINTETIZADO.

    H9: o termo e construido recursivamente na arvore da expressao
    com ContinuousOn.add/mul/div/sqrt/pow/comp. Nao usa `fun_prop`,
    que falha em formas arbitrarias. -/
theorem cand_continuous : ContinuousOn (fun r : ℝ => cand r) (Set.Ioi 0) :=
  (ContinuousOn.div (α := ℝ) (G₀ := ℝ) continuousOn_const (α := ℝ) (β := ℝ) (ContinuousOn.pow (M := ℝ) (X := ℝ) continuousOn_id (α := ℝ) 3) (by intro x hx; exact pow_ne_zero 3 (ne_of_gt hx)))

end OmegaAuto

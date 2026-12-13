import Mathlib

namespace OmegaAuto

/-- Expressao candidata descoberta por regressao simbolica. -/
noncomputable def cand (beta : ℝ) : ℝ := ((2 : ℝ) * Real.cosh beta)

/-- Sentinela: a definicao tem tipo, logo e bem-definida por construcao. -/
theorem cand_well_defined (beta : ℝ) : ∃ y : ℝ, cand beta = y := ⟨_, rfl⟩

/-- Round-trip numerico: valores em pontos amostrados, comparados em Python. -/
def probePoints : List (ℝ) := [
  (0.2 : ℝ), (0.7428571428571429 : ℝ), (1.2857142857142856 : ℝ), (1.8285714285714285 : ℝ), (2.3714285714285714 : ℝ), (2.914285714285714 : ℝ), (3.4571428571428573 : ℝ), (4.0 : ℝ)
]

/-- Continuidade em (0, oo), provada por TERMO SINTETIZADO.

    H9: o termo e construido recursivamente na arvore da expressao
    com ContinuousOn.add/mul/div/sqrt/pow/comp. Nao usa `fun_prop`,
    que falha em formas arbitrarias. -/
theorem cand_continuous : ContinuousOn (fun beta : ℝ => cand beta) (Set.Ioi 0) :=
  (ContinuousOn.mul (M := ℝ) (X := ℝ) continuousOn_const (α := ℝ) (β := ℝ) (Continuous.comp_continuousOn (α := ℝ) (β := ℝ) (γ := ℝ) Real.continuous_cosh continuousOn_id (α := ℝ)))

end OmegaAuto

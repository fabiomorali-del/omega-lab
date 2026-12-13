/-
OMEGA — Subsistema A: verificacao formal da metrica de Schwarzschild.

Todos os teoremas neste arquivo compilam sem `sorry` em Lean 4.33.1 + Mathlib.
Verificado em 2026-12-13 com:
    lake env lean OmegaLeanProofs/Schwarzschild.lean      (saida vazia = OK)

Escopo: ESTAS PROVAS SAO SOBRE A FORMA FUNCIONAL da metrica, nao sobre
o fato de ela resolver as equacoes de Einstein. Provar que sqrt(1-rs/r) e
monotona nao prova que ela resolve R_{mu nu} = 0. Isso requer formalizar
geometria diferencial.
-/

import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Pow.Real

open Filter Topology Set

namespace OmegaProof

/-- Forma adimensional do fator de diluicao temporal de Schwarzschild:
    sqrt(1 - rs/r). `rs` e o raio de Schwarzschild em unidades consistentes. -/
noncomputable def cand (rs r : ℝ) : ℝ := Real.sqrt (1 - rs / r)

/-- Teorema 1: a expressao e bem-definida em todo o plano.

    Scientificamente vazio (toda funcao Lean ja tem tipo), mas serve como
    sentinela: se este falhar, a geracao automatica da definicao esta quebrada. -/
theorem cand_well_defined (rs r : ℝ) : ∃ y : ℝ, cand rs r = y := ⟨_, rfl⟩

/-- Teorema 2a: r |-> rs/r e continua em (rs, oo), para rs >= 0.

    Necessario como passo intermediario: `fun_prop` nao consegue derivar
    `x != 0` a partir de `x > rs` com `rs >= 0`. -/
theorem div_contOn (rs : ℝ) (hrs : 0 ≤ rs) :
    ContinuousOn (fun r : ℝ => rs / r) (Ioi rs) := by
  apply ContinuousOn.div continuousOn_const continuousOn_id
  intro x hx
  exact ne_of_gt (lt_of_le_of_lt hrs hx)

/-- Teorema 2: o fator de diluicao temporal e continuo no exterior do horizonte.

    Interpretacao fisica: nao ha salto na metrica fora do horizonte; a
    singularidade e exclusivamente sobre r = rs. -/
theorem cand_continuous (rs : ℝ) (hrs : 0 ≤ rs) : ContinuousOn (cand rs) (Ioi rs) := by
  unfold cand
  apply ContinuousOn.sqrt
  exact ContinuousOn.sub continuousOn_const (div_contOn rs hrs)

/-- Teorema 3: positividade estrita fora do horizonte.

    Interpretacao fisica: o exterior do horizonte e uma regiao fisica; o
    radicando nunca e negativo ali, logo o tempo proprio e real. -/
theorem cand_pos (rs r : ℝ) (hrs : 0 ≤ rs) (h : rs < r) : 0 < cand rs r := by
  unfold cand
  apply Real.sqrt_pos.mpr
  have hr : (0:ℝ) < r := lt_of_le_of_lt hrs h
  have : rs / r < 1 := by rw [div_lt_one hr]; linarith
  linarith

/-- Teorema 4: assintotica no infinito espacial.

    Interpretacao fisica: longe da massa, o tempo proprio tende ao tempo
    coordenado (limite newtoniano). -/
theorem cand_tendsto_one (rs : ℝ) : Tendsto (cand rs) atTop (nhds 1) := by
  unfold cand
  have hz : Tendsto (fun r : ℝ => rs / r) atTop (nhds 0) :=
    Tendsto.div_atTop (g := fun r : ℝ => r) tendsto_const_nhds tendsto_id
  have h1 : Tendsto (fun r : ℝ => 1 - rs / r) atTop (nhds (1 - 0)) :=
    tendsto_const_nhds.sub hz
  have h2 := Filter.Tendsto.sqrt h1
  simpa using h2

/-- Teorema 5: monotonicidade crescente fora do horizonte.

    Interpretacao fisica: o poco gravitacional e monotono -- relogios mais
    fundos atrasam mais, sem excecoes. E a versao formal de "gravidade atrai". -/
theorem cand_mono (rs : ℝ) (hrs : 0 ≤ rs) :
    ∀ a b : ℝ, rs < a → a ≤ b → cand rs a ≤ cand rs b := by
  intro a b ha hab
  unfold cand
  apply Real.sqrt_le_sqrt
  have ha0 : (0:ℝ) < a := lt_of_le_of_lt hrs ha
  have hb0 : (0:ℝ) < b := lt_of_lt_of_le ha0 hab
  have h1 : rs / b ≤ rs / a := div_le_div_of_nonneg_left hrs ha0 hab
  linarith

/-- Teorema 6: o horizonte anula o fator de diluicao.

    Interpretacao fisica: em r = rs o tempo proprio congela. E o horizonte
    de eventos, formalmente. -/
theorem cand_zero_at (rs : ℝ) (hrs : 0 < rs) : cand rs rs = 0 := by
  unfold cand
  have h : rs / rs = 1 := by field_simp
  rw [h, sub_self, Real.sqrt_zero]

end OmegaProof

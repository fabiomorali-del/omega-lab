# 04 — Pipeline Lean 4 Validado

O ponto técnico mais difícil do projeto. Este documento registra o que **funciona**, com saída real.

---

## 1. Por que `lake build` não serve

`lake build` compila o projeto. Se um teorema tem `sorry`, a compilação **passa** com um warning.
Um pipeline que classifica "compilou = provado" reporta sucesso para teoremas abandonados.

Confirmado [V]: arquivo contendo `sorry` compila com sucesso.

**Precisamos de granularidade por teorema.** É o que o REPL dá.

---

## 2. Arquitetura escolhida

```
Python (orquestrador)
    │
    ├─ sympy expression
    │
    ▼
LeanInteract (Python)
    │  LocalProject(directory="lean/")
    │
    ▼
Lean REPL (JSON stdin/stdout)  ← fork augustepoiroux/repl v1.3.19
    │
    ▼
Mathlib 4.33.1 (cache local, 8690 arquivos)
    │
    ▼
Resposta JSON: { messages: [...], sorries: [ {goal, proof_state} ], env }
```

**Por que LeanInteract e não chamar o REPL manualmente:**
- gerencia o processo do REPL e o pool de servidores;
- devolve objetos Python tipados (`Message`, `Sorry`) em vez de JSON cru para parsear;
- `LocalProject(directory=...)` reaproveita o projeto já compilado, sem rebuild por execução;
- logging/erros melhores.

**Custo:** primeira execução compila o REPL contra o Mathlib local (alguns minutos).
Execuções seguintes: segundos.

---

## 3. API exata (validada)

```python
from lean_interact import LeanREPLConfig, LeanServer, Command, LocalProject

proj = LocalProject(directory="/caminho/lean")   # auto_build=True por padrão
cfg  = LeanREPLConfig(project=proj)
srv  = LeanServer(cfg)

r = srv.run(Command(cmd="""
import Mathlib.Analysis.SpecialFunctions.Sqrt
example (x : ℝ) (h : 0 < x) : 0 < Real.sqrt x := Real.sqrt_pos.mpr h
"""))

print(r.messages)   # [Message(data='Real.sqrt_pos ...', severity='info', ...)]
print(r.sorries)    # []  → provado
print(r.env)        # 0   → id do ambiente, reutilizável
```

Para um teorema não provado:

```python
r2 = srv.run(Command(cmd="example (x : ℝ) (h : 0 < x) : 0 < Real.sqrt x := by sorry"))
print(r2.sorries)
# [Sorry(start_pos=..., goal='x : ℝ\nh : 0 < x\n⊢ 0 < √x', proof_state=0, ...)]
```

**Classificação resultante:**

| `sorries` | `messages` com `severity='error'` | Veredito |
|---|---|---|
| vazio | não | **PROVED** |
| não vazio | não | **SORRY** (declarado, não provado) |
| — | sim | **ERROR** (malformado) |

---

## 4. Armadilhas descobertas (todas custaram tempo)

### 4.1 `LeanREPLConfig.__init__` não aceita `project_dir`
É `project=`, recebendo um objeto de projeto.
```python
LeanREPLConfig(project=LocalProject(directory="..."))   # ✓
LeanREPLConfig(project_dir="...")                       # ✗ TypeError
```

### 4.2 `LocalProject.__init__` não aceita `path`
É `directory=`, keyword-only.
```python
LocalProject(directory="/x")   # ✓
LocalProject(path="/x")        # ✗ TypeError
```

### 4.3 `lean-interop` não existe
O prompt original manda instalar de `leanprover-community/lean-interop`. `git ls-remote` retorna
`Repository not found`. Use `pip install lean-interact`.

### 4.4 Mathlib precisa de tag compatível com o toolchain
`elan default leanprover/lean4:v4.33.1` → Mathlib precisa de `rev = "v4.33.1"`.
Se a versão não bater, o build de 8690 arquivos falha no fim.

```toml
# lakefile.toml
[[require]]
name = "mathlib"
git = "https://github.com/leanprover-community/mathlib4.git"
rev = "v4.33.1"
```

Verificar tag disponível:
```bash
git ls-remote --tags https://github.com/leanprover-community/mathlib4.git | grep "v4.33"
```

### 4.5 `lake exe cache get` antes de `lake build` é obrigatório na prática
Sem cache: compilar Mathlib do zero leva horas. Com cache: 3 minutos de download.
O download é ~8690 arquivos, ~550 KB/s nesta conexão → ~3 min.

### 4.6 `fun_prop` falha em `1 - rs/r` e engole o objetivo
```
error: `fun_prop` was unable to prove `ContinuousOn (fun r => √(1 - 2.998 / r)) (Set.Ioi 2.998)`
Issues:
  Failed to prove necessary assumption `∀ x ∈ Set.Ioi 2.998, x ≠ 0`
```
O `fun_prop` não deriva `x ≠ 0` de `x > 2.998`. **Não insista** — decomponha manualmente
(ver seção 5).

### 4.7 Field notation em `ContinuousOn.const_div` não existe
```lean
ContinuousOn.const_div continuousOn_id 2.998   -- ✗ Invalid field notation
```
O lema **não** tem `const_div` como field notation. Use aplicação explícita com `ContinuousOn.div`
+ prova de não-nulidade, ou nomeie as funções com `have`.

---

## 5. Templates que compilam (todos testados)

Domínio padrão: função em uma variável real `r`, domínio `(rs, ∞)`, `rs ≥ 0`.

```lean
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Pow.Real

open Filter Topology Set
namespace OmegaProof

noncomputable def cand (rs r : ℝ) : ℝ := Real.sqrt (1 - rs / r)
```

### 5.1 Bem-definida (trivial, sempre passa)

```lean
theorem cand_well_defined (rs r : ℝ) : ∃ y : ℝ, cand rs r = y := ⟨_, rfl⟩
```

Sci-entificamente vazio, mas garante que o Lean aceita a definição. Serve de sentinela:
se este falhar, a tradução sympy→Lean está quebrada.

### 5.2 Continuidade — decomposição manual

```lean
theorem div_contOn (rs : ℝ) (hrs : 0 ≤ rs) :
    ContinuousOn (fun r : ℝ => rs / r) (Ioi rs) := by
  apply ContinuousOn.div continuousOn_const continuousOn_id
  intro x hx
  exact ne_of_gt (lt_of_le_of_lt hrs hx)

theorem cand_continuous (rs : ℝ) (hrs : 0 ≤ rs) : ContinuousOn (cand rs) (Ioi rs) := by
  unfold cand
  apply ContinuousOn.sqrt
  exact ContinuousOn.sub continuousOn_const (div_contOn rs hrs)
```

### 5.3 Positividade

```lean
theorem cand_pos (rs r : ℝ) (hrs : 0 ≤ rs) (h : rs < r) : 0 < cand rs r := by
  unfold cand
  apply Real.sqrt_pos.mpr
  have hr : (0:ℝ) < r := lt_of_le_of_lt hrs h
  have : rs / r < 1 := by rw [div_lt_one hr]; linarith
  linarith
```

`div_lt_one` requer `0 < r` como instância explícita. Sem isso, `linarith` falha.

### 5.4 Assíntota

```lean
theorem cand_tendsto_one (rs : ℝ) : Tendsto (cand rs) atTop (nhds 1) := by
  unfold cand
  have hz : Tendsto (fun r : ℝ => rs / r) atTop (nhds 0) :=
    Tendsto.div_atTop (g := fun r : ℝ => r) tendsto_const_nhds tendsto_id
  have h1 : Tendsto (fun r : ℝ => 1 - rs / r) atTop (nhds (1 - 0)) :=
    tendsto_const_nhds.sub hz
  have h2 := Filter.Tendsto.sqrt h1
  simpa using h2
```

`Tendsto.sqrt` (não `Real.tendsto_sqrt`, que não existe no Mathlib 4.33.1).

### 5.5 Monotonicidade

```lean
theorem cand_mono (rs : ℝ) (hrs : 0 ≤ rs) :
    ∀ a b : ℝ, rs < a → a ≤ b → cand rs a ≤ cand rs b := by
  intro a b ha hab
  unfold cand
  apply Real.sqrt_le_sqrt
  have ha0 : (0:ℝ) < a := lt_of_le_of_lt hrs ha
  have hb0 : (0:ℝ) < b := lt_of_lt_of_le ha0 hab
  have h1 : rs / b ≤ rs / a := div_le_div_of_nonneg_left hrs ha0 hab
  linarith
```

### 5.6 Limite no horizonte

```lean
theorem cand_zero_at (rs : ℝ) (hrs : 0 < rs) : cand rs rs = 0 := by
  unfold cand
  have h : rs / rs = 1 := by field_simp
  rw [h, sub_self, Real.sqrt_zero]
```

---

## 6. Nomes de lemas confirmados no Mathlib 4.33.1

Verificados por `#check` [V]:

| Nome | Tipo |
|---|---|
| `ContinuousOn.sqrt` | `ContinuousOn f s → ContinuousOn (fun x => √(f x)) s` |
| `ContinuousOn.div` | exige prova `∀ x ∈ s, g x ≠ 0` |
| `ContinuousOn.div_const` | `ContinuousOn f s → ∀ y, ContinuousOn (fun x => f x / y) s` |
| `ContinuousOn.const_div` | **não é field notation** — usar `ContinuousOn.div` |
| `ContinuousOn.sub` | `ContinuousOn f s → ContinuousOn g s → ContinuousOn (f - g) s` |
| `Real.sqrt_pos` | `0 < √x ↔ 0 < x` |
| `Filter.Tendsto.sqrt` | pushforward do tendsto |
| `Real.continuous_sqrt` | global, não pontual. `Real.continuousAt_sqrt` **não existe** |
| `div_lt_one` | `0 < b → (a / b < 1 ↔ a < b)` |
| `Tendsto.div_atTop` | `Tendsto g l atTop → Tendsto (fun x => c / g x) l (nhds 0)` |

---

## 7. Regra de ouro: validação da tradução

Antes de confiar em qualquer "PROVED", o pipeline executa o **round-trip test**:

1. Amostrar 200 pontos aleatórios no domínio declarado.
2. Avaliar a expressão **sympy original** nesses pontos.
3. Avaliar a expressão **Lean** fazendo o Lean calcular via `#eval` (ou replicar a expressão em Python
   a partir da AST Lean que geramos, já que geramos a partir da mesma árvore).
4. Comparar com tolerância relativa 1e-9.

Se divergir → **REJEITADA_POR_TRADUCAO**, independentemente da prova.

Isso responde diretamente ao achado do paper 2610.08144: uma prova formal de uma tradução errada
é pior que nenhuma prova, porque gera confiança injustificada.

---

## 8. Custo medido [V]

| Operação | Tempo |
|---|---|
| `lake update` + `cache get` (8690 arquivos) | ~3 min |
| `lake build` inicial | ~1 min |
| Compilar REPL contra Mathlib (1ª vez) | ~2 min |
| Verificar 1 arquivo de 7 teoremas (`lake env lean`) | ~8 s |
| Verificar via REPL após warm-up | ~1–2 s |

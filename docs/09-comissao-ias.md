# 09 — Consulta à Comissão IAS (2026-12-13)

Painel: `deepseek-v4-pro-0813` (79 linhas), `gemini-3.8-flash` (133 linhas).
`flint-v1.1-free` falhou (0 linhas).

Regra aplicada: **nenhum número ou nome de lema de advisor entra no código sem ser medido.**

---

## 1. Automação de prova — convergência parcial

**Ambos concordam:** não existe tática única que feche `ContinuousOn (fun x => √(P x / Q x)) s`.
O que funciona é composição de 3 lemas + geração automática das hipóteses de sinal.

**deepseek:** `ContinuousOn.comp` + `Real.continuousOn_sqrt` + `ContinuousOn.div`.
**gemini:** `ContinuousOn.sqrt` + `ContinuousOn.div` + `continuousOn_id/const` via add/sub/mul/pow.

### Verificação [V] — deepseek errou, gemini acertou

```
error(lean.unknownIdentifier): Unknown constant `Real.continuousOn_sqrt`
@ContinuousOn.comp : ... ContinuousOn g t → ContinuousOn f s → MapsTo f s t → ContinuousOn (g ∘ f) s
Real.continuous_sqrt : Continuous fun x => √x
```

`Real.continuousOn_sqrt` **não existe** no Mathlib 4.33.1. O correto é `ContinuousOn.sqrt`
(aplicado a `f`, não a `Real.sqrt`), exatamente o que usamos desde o início.

**Achado real e útil do gemini:** `Real.sqrt` em Lean 4 é **estendida por zero** para negativos,
logo `Real.sqrt` é **globalmente contínua**. A continuidade não precisa da hipótese de
positividade do radicando — só a equivalência algébrica com a física precisa.

Isso significa: o template de continuidade está correto e **não precisa** provar `0 ≤ radicando`.
A prova de `cand_continuous` já compila sem essa hipótese. Confirmado por execução.

**Achado real e útil do deepseek:** o que não é automatizável por busca cega não é a escolha
dos lemas, é a **geração das hipóteses de sinal** a partir da fatoração de P e Q. Isso exige um
procedimento de decisão sobre raízes reais e intervalos de sinal — finito para polinômios com
coeficientes numéricos concretos, que é justamente o que o PySR produz.

→ **Decisão:** implementar `sign_analysis(poly)` usando `sympy.real_roots` para gerar
automaticamente as hipóteses de não-nulidade e sinal no domínio declarado.

---

## 2. Métrica de aceitação — convergência total

Ambos rejeitam "provados/tentados" e propõem:

| Advisor | Proposta |
|---|---|
| deepseek | M1: taxa condicionada por classe de forma. M2: excluir triviais do numerador E denominador. M3: **corpus congelado de referência** (N=500, fixo, independente da tática) |
| gemini | Expurgar triviais do denominador; `R_semantic` sobre 3 eixos críticos (C1 continuidade, C2 sinal, C3 assíntota/monotonicidade); Tiers 0–3 |

**Convergência:** triviais fora; corpus fixo; reportar por classe, nunca agregado.

→ **Decisão (ADR-9):** adotar os Tiers do gemini + o corpus congelado do deepseek.
Métrica primária: **taxa de Tier 3 sobre a fronteira de Pareto**, sobre corpus congelado
com seed fixo.

---

## 3. Round-trip — convergência no princípio, divergência no número

**Ambos:** tolerância relativa fixa é errada perto de singularidades. Usar número de
condicionamento local κ_f(x) = |x·f'(x)/f(x)|.

| | deepseek | gemini |
|---|---|---|
| pontos | 2000, densidade log nas raízes | 512 (256 log perto da singularidade, 256 uniforme) |
| aritmética | float64 | **256 bits (mpmath)** |
| tolerância | 1e-9 · max(1, κ) | max(1e-15, κ·1e-14) |
| alternativa | comparar **formas simplificadas** em vez de valores | — |

**A contribuição mais forte é do deepseek:** comparar formas simplificadas
(`sympy.simplify` vs `ring_nf` no Lean) elimina o falso negativo do cancelamento **por
construção**, porque não depende de avaliação em ponto flutuante.

→ **Decisão (ADR-6 revisado):** camada dupla.
1. `sympy.simplify(expr_sympy - expr_from_lean_ast) == 0` → aprovado sem avaliação numérica.
2. Se não simplificar a zero: avaliação numérica com **mpmath 50 dígitos**, 512 pontos
   (256 log perto das raízes de Q, 256 uniforme), tolerância `max(1e-15, κ·1e-14)`.
3. Falha em ambas → REJEITADA_POR_TRADUCAO.

Nota: usar `mpmath` a 50 dígitos em vez de 256 bits (77 dígitos) é suficiente e 5× mais rápido.
Medir antes de aceitar.

---

## 4. Subsistema B — divergência produtiva

| | deepseek | gemini |
|---|---|---|
| tamanho | 2 qubits (Liouvillian 16×16) | L=10 spins (Hilbert 1024) |
| modelo | `J σxσx + h(t)(σz₁+σz₂)`, drive `h0 cos(Ωt)` | XXZ + pulso quase-π com imperfeição ε |
| observável | `⟨σx,i(nT)⟩` estroboscópico | `M_stag(nT)` + FFT |
| critério | pares `(θ,−θ)` a 1e-8 | pico cravado em ω=π/T, τ>10³T |
| custo | ~1 ms/ponto, varredura 1e6 pontos | 4–8 s/ponto, 12–18 min total |

**Avaliação:** o modelo do gemini é **muito mais defensável** — L=10 com pulso imperfeito é
literalmente o setup do Google 2021 e do Nature 2026 (DTC 2D). O modelo de 2 qubits do deepseek
não tem fase termodinâmica: com 2 spins não há "muitos corpos", então qualquer ordem temporal
é artefato de tamanho finito.

**Mas o custo do deepseek é 1000× menor** e serve para desenvolvimento e teste do pipeline.

→ **Decisão (ADR-5 revisado):** dois estágios.
1. **Estágio rápido (2 qubits):** valida o código, o cálculo do espectro de Floquet e a
   classificação. Custo em segundos. **Não é resultado científico** — é teste unitário.
2. **Estágio real (L=10 XXZ + pulso quase-π + desordem):** o resultado que vai para o relatório.
   Custo 12–18 min. Precisa de `scipy.sparse.linalg.expm_multiply`, não de diagonalização densa
   (1024×1024 é viável, mas 500 períodos × 21 pontos de ε exige evolução, não diagonalização).

**Correção ao gemini:** ele afirma "diagonalização exata completa do operador de evolução
leva 4–8 s por ponto". Diagonalizar uma matriz 1024×1024 leva ~1 s; mas diagonalizar
`U_F = e^{-iH₂T₂}e^{-iH₁T₁}` só dá os quasi-energias — para `M_stag(nT)` é preciso evoluir
o estado 500 vezes, ou diagonalizar U_F uma vez e usar `U_F^n |ψ0⟩` (que é o barato).
Usar a segunda via.

---

## 5. A ponte — convergência total, e é dura

**deepseek:** *"na forma atual, a hipótese é fundamentalmente inútil, não falsificável
operacionalmente"*. Os dois termos não compartilham variável observável na escala desejada.

**gemini:** *"fundamentalmente inútil e fisicamente nula na forma original"*. Bekenstein-Hawking
é propriedade gravitacional de espaço-tempo com horizonte lorentziano; DTC é sistema
não-equilíbrio em espaço plano sem acoplamento gravitacional.

**Ambos convergem na reformulação:** medir **entropia de entrelaçamento / informação mútua** de
uma bipartição, e testar **lei de área** (escala com a fronteira) vs **lei de volume**
(escala com o interior).

| | deepseek | gemini |
|---|---|---|
| grandeza | `S_ent` de bipartição em dinâmica de Floquet | `I(A:B)_t` informação mútua quântica |
| "área" | número de junções k da bipartição | `L_y` da escada 2×L |
| refutação | `S_ent` cresce com volume, não satura com k | `C ∝ L_x·L_y` (volume) ou independente de L_y |
| requisito | 2–3 qubits bastam | precisa rede 2D (1D tem "área" = 1 ponto) |

**A crítica do gemini ao deepseek é correta e decisiva:** em 1D a "área" de uma fronteira é
um único ponto, então lei de área é trivialmente verdadeira e não testa nada. Para distinguir
lei de área de lei de volume é preciso **dimensão ≥ 2**.

→ **Decisão (ADR-10):** OMEGA-1 é oficialmente **reformulada**. Não afirmamos que
`S_BH` = capacidade de DTC. Afirmamos:

> **OMEGA-1'':** Em rede de spins 2D dirigida periodicamente, a informação mútua entre uma
> sub-região e o resto satura em um valor que escala com a **largura da fronteira** (`L_y`)
> e não com o **volume** (`L_x·L_y`), no regime de ordem temporal subharmônica.

Refutação: se escalar com volume, ou se for independente de `L_y`, hipótese morta.

Custo honesto: isso exige TEBD ou rede 2D pequena (L_y ∈ {2,3,4}, L_x ∈ {4,8}) com MPS.
**Não é o primeiro passo.** É o passo 5 do roadmap, e só se os passos 1–4 produzirem DTC
estável para começar.

---

## Efeito no plano

| Antes | Depois da comissão |
|---|---|
| Provar equações automaticamente | Provar + **gerar hipóteses de sinal** por análise de raízes |
| "taxa de prova" | **Tier 3 sobre corpus congelado** |
| round-trip 200 pontos, 1e-9 | **simplificação simbólica primeiro**, numérico como fallback com κ |
| DTC em Ising limpo | **2 qubits (teste) → L=10 XXZ + pulso imperfeito + desordem** |
| "S_BH = capacidade de DTC" | **lei de área do emaranhamento em rede 2D** |

Nenhuma dessas mudanças veio de opinião: todas vieram de medição (o erro do
`Real.continuousOn_sqrt`) ou de argumento físico verificável (dimensão da fronteira em 1D).

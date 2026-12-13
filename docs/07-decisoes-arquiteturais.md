# 07 — Decisões Arquiteturais (ADRs)

Cada decisão tem alternativa rejeitada e razão verificável.

---

## ADR-1 — LeanInteract + REPL, não `lake build`

**Status:** aceita

**Contexto:** precisamos saber, por teorema, se foi provado.

**Alternativas:**
- (a) `lake build` e inferir sucesso do exit code → **rejeitada**: compila com `sorry`.
- (b) Parsear warnings do stderr do `lean` → **rejeitada**: frágil, quebra com mudança de formato.
- (c) REPL via LeanInteract → **aceita**.

**Razão:** o REPL devolve `sorries: [{goal, proof_state}]` estruturado. Zero parsing de string.

**Consequência:** uma dependência Python extra e ~2 min de compilação inicial do REPL.

---

## ADR-2 — Operadores mínimos

**Status:** aceita

```python
binary_operators  = ["+", "-", "*", "/"]
unary_operators   = ["sqrt", "exp", "log", "cosh", "sin", "cos"]
```

**Rejeitado:** incluir `square` e `tanh`.

**Razão:** `square` duplica `x*x` e infla complexidade aparente; `tanh` só se justifica quando há
saturação nos dados (Ising, redes neurais). Incluir operador sem motivo aumenta o espaço de busca
combinatorialmente (o número de árvores distintas cresce exponencialmente com o número de operadores).

**Adendo do achado arXiv 2408.11065:** a frequência de operadores nas leis da física segue lei
exponencial estável. Devemos usar `complexity_of_operators` para penalizar os raros, em vez de
tratar todos como equiprováveis. **Pendente de implementação.**

---

## ADR-3 — Seleção própria sobre a fronteira de Pareto

**Status:** aceita

**Rejeitado:** `model_selection="pareto"` (não faz o que o nome sugere) e `"best"` cego.

**Razão:** o achado DDEP (arXiv 2611.38355) mostra **49% de impostores de Pareto** — equações
que parecem ótimas e generalizam mal. A seleção não pode ser puramente geométrica.

**Implementação:**
1. Ler `equations_` completo.
2. Filtrar por dimensão (se unidades disponíveis).
3. Testar cada candidata em **extrapolação** (fora do range de treino) — não só in-sample.
4. Testar derivada nas bordas contra estimativa por polinômio local (réplica do critério DDEP).
5. Só então ordenar por score.

---

## ADR-4 — Escala em dois níveis

**Status:** aceita

| Nível | Config | Custo |
|---|---|---|
| screening | `populations=8, population_size=200, niterations=20` | ~10–20 s |
| confirmação | `populations=16, population_size=1000, niterations=100` | ~min |

**Rejeitado:** a config do prompt original (`population_size=10000`, `niterations=200`) para todos
os casos. Custo estimado: horas × 5 benchmarks × 4 níveis de ruído.

**Razão:** medido [V] que screening resolve Schwarzschild e Casimir exatamente. Pagar por
confirmação em tudo é desperdício; pagar pouco em tudo arrisca falso negativo.

---

## ADR-5 — DTC exige desordem + teste de rigidez

**Status:** aceita

**Rejeitado:** Ising com drive periódico limpo (como no prompt original).

**Razão:** aquecimento genérico destrói ordem subharmônica; ausência de desordem garante
decaimento. E oscilação transiente de período dobrado é confundida com DTC se a janela for curta.

**Protocolo mínimo de aceitação de DTC:**
1. Incluir desordem $h_i^z \sim \mathcal{U}(-W, W)$ com $W$ grande o bastante para MBL.
2. Medir $C(t) = \frac1N\sum_i \langle \sigma_i^z(t)\sigma_i^z(0)\rangle$ até $t > 10^3 T$.
3. **Teste de rigidez:** variar o parâmetro de drive em $\pm 10\%$; exigir que a fase
   subharmônica persista.
4. **Controle:** rodar o mesmo sistema com $W = 0$ e mostrar que decai.
5. Classificar com base no cruzamento dos 4, não só no espectro de Floquet.

---

## ADR-6 — Verificação de fidelidade da tradução é obrigatória

**Status:** aceita

**Contexto:** arXiv 2610.08144 demonstra que verificação Lean de uma autoformalização errada é
inútil e perigosa.

**Implementação:** `round_trip_check(expr_sympy, expr_lean_py)` — amostra 200 pontos no domínio,
avalia ambas, exige concordância relativa 1e-9. Falha → `REJEITADA_POR_TRADUCAO`.

**Consequência:** alguns falsos negativos (expressões com cancelamento catastrófico podem divergir
numericamente sem estarem erradas). Aceitável: melhor rejeitar do que reportar prova de coisa errada.

---

## ADR-7 — Benchmarks divididos em calibração vs descoberta

**Status:** aceita

- **Calibração** (Schwarzschild, Casimir, Ising, oscilador, LIGO): equações conhecidas,
  servem para validar o *pipeline*, não para descobrir nada.
- **Descoberta**: dados held-out (LSR-Synth, MechBench, ou dados reais GWOSC/PDG).

**Razão:** LLM-SRBench mostrou que em equações famosas os resultados são inflados por memorização.
Reportar "redescobri Schwarzschild" como resultado científico é desonesto.

**Regra de redação:** no relatório, seção "calibração" nunca usa a palavra "descoberta".

---

## ADR-8 — Documentar tudo no GitHub, incluindo falhas

**Status:** aceita (requisito do usuário)

Toda rodada fecha com: código + JSON de resultados + doc atualizado + commit + push.

Resultado negativo entra na documentação com a mesma prioridade que positivo.
O doc 02 (auditoria do próprio prompt) é exemplo: 8 erros registrados, 3 críticos.

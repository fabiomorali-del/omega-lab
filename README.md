# Projeto OMEGA — Laboratório de Descoberta de Leis da Física

Máquina de descoberta científica com três subsistemas integrados e **verificação formal em Lean 4**.
Todo resultado é reprodutível, rastreável e versionado. Nenhuma equação é aceita porque "parece bonita".

## Subsistemas

| | Codinome | Objetivo | Estado |
|---|---|---|---|
| **A** | PROMETHEUS-LAW | Descobrir leis a partir de dados (PySR) e **provar/refutar** propriedades em Lean 4 | infraestrutura validada |
| **B** | CHRONOS-CRYSTAL | Cristais do tempo, Floquet, quebra de simetria temporal | a implementar |
| **C** | LANDAUER-DEMON | Motores de informação, demônio de Maxwell, limite de Landauer | a implementar |

## Estado atual (2026-12-13)

**Fase 0 concluída — reconhecimento e fundação:**

- [x] Levantamento do estado da arte (170+ papers arXiv, 40+ repositórios, 6 benchmarks)
- [x] Stack instalada e **testada**: PySR 2.7.3 (backend Julia OK), QuTiP 5.3.1, Lean 4.33.1 + Mathlib (cache 8690 arquivos)
- [x] **Pipeline Lean 4 validado de ponta a ponta**: 7 teoremas provados sobre a métrica de Schwarzschild,
      incluindo continuidade, positividade, assíntota, monotonicidade e limite no horizonte
- [x] **LeanInteract** verificado: verificação teorema-por-teorema com *goals* estruturados (não mais parsing de `lake build`)
- [x] Auditoria crítica do prompt original: 6 erros técnicos encontrados e corrigidos

**Fase 1 concluída — pipeline de descoberta funcionando com avaliação auditada:**

- [x] 20/20 datasets do loader validados (5 benchmarks × 4 níveis de ruído)
- [x] **Curva de recuperação medida**: 15/20 com a lei identificada (5 `EXACT` a 0% de ruído)
- [x] **H13** separa *forma* de *constante*: `rel_err` puro reprovava duas leis exatas
- [x] **H14** ruído relativo: `mode="scale"` invertia o sinal do Casimir em 109/300 pontos
- [x] **H12** limiar ancorado no ruído declarado, em vez de fator fixo de 10x
- [x] 16 heurísticas com efeito medido antes/depois ([`docs/11`](docs/11-heuristicas-e-licoes.md))
- [x] **H16** `P(x)·exp(-a x²)` por álgebra linear: QHO de 0/4 para 3/4, sem dar mais CPU ao PySR
- [ ] Schwarzschild, Ising e QHO caem em 10% de ruído — limiar de poda, não falha de família

Ver [`docs/00-INDICE.md`](docs/00-INDICE.md) para o mapa completo da documentação.

## Instalação

```bash
git clone https://github.com/fabiomorali-del/omega-lab.git
cd omega-lab
python3.12 -m venv .venv && . .venv/bin/activate
uv pip install numpy scipy sympy matplotlib numba scikit-learn networkx pysr qutip
./scripts/setup_lean.sh    # elan + Mathlib (baixa ~2 GB de cache na 1ª vez)
```

## Reproduzir a descoberta de leis

```bash
. .venv/bin/activate
python omega_data_loader.py                   # valida os 20 datasets
python omega_pysr_engine.py screening 0.0 0.01 0.05 0.10   # curva de ruído
```

O segundo comando roda 20 experimentos (5 benchmarks x 4 níveis) e grava
`results/pysr_screening.json`. Vereditos por execução: `CONSTANT_EXACT`
(lei + coeficiente), `SHAPE_ONLY` (lei descoberta, constante a calibrar),
`CONSTANT_APPROX` (mesma família, fator até 2) e `NO_MATCH`.

## Reproduzir a verificação formal

```bash
cd lean && lake build          # os 7 teoremas de Schwarzschild
```

## Regras de engenharia

1. Nenhum `TODO`, nenhum pseudocódigo.
2. Núcleo numérico em `@njit` do Numba quando há loop quente.
3. **Nenhuma física hardcoded**: toda equação descoberta passa por prova formal.
7. **Nenhum limiar mágico**: todo critério de aceitação é ancorado numa grandeza
   física mensurável (ruído declarado, variância do sinal, epsilon de máquina).
   Um fator escolhido "porque funciona" é bug esperando para aparecer.
4. Todo resultado exporta JSON com métricas quantitativas.
5. Dados vêm de simuladores numéricos ou bases públicas (GWOSC, PDG, Planck) — nunca fabricados.
6. Falha de prova (`sorry`) é resultado válido e é reportada como achado.

## Licença

MIT — ver `LICENSE`.
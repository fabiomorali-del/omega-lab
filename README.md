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

## Estado atual (2026-12-14) — eixo de leis de escala

Fase nova, independente da Fase 1: **colapso de dados e o espectro do colapso**.
Doze documentos novos (13–24) e um resultado que sobreviveu a três tentativas
de derrubada.

**Resultado central — o resíduo do colapso é uma MATRIZ, não um escalar.**
O $r$ escalar da literatura é só um funcional dela. O espectro de $M$ diz
*qual* parâmetro falhou ([`docs/20`](docs/20-espectro-do-colapso.md)):

| predição | medido | status |
|---|---|---|
| modo dominante = $(D-\langle D\rangle)[\log g]$, $D=u\,d/du$ | $\lvert\cos\rvert = 1{,}00000$ (12 casos) | exato |

**O espectro virou instrumento** ([`docs/22`](docs/22-espectro-instrumento.md)):
mede $\beta$ **por curva** e detecta duas leis numa amostra.
A amplitude do modo não é identificável (carrega $\lVert\log g\rVert^2$);
a medida certa é o **deslocamento** $\ln v_i(s) = \log g(s - \delta_i\ln T_i)$.

**Calibração do instrumento** ([`docs/24`](docs/24-curva-de-operacao.md)):
com 10 curvas e ruído 0,1%, separa $\Delta\beta = 0{,}02$.
Com ruído 0,5% e forma `poly_gauss`, precisa de $\Delta\beta \ge 0{,}30$.

**Validação contra verdade externa** ([`docs/23`](docs/23-ising-teste-real.md)):
Ising 2D por Monte Carlo. $\beta/\nu = -0{,}1265$ vs $-0{,}1250$ de Onsager
(erro 1,2%); Potts-3 $-0{,}1295 \pm 0{,}0081$ vs $-0{,}1333$ de Baxter.

### Três coisas que este projeto mediu e que derrubaram afirmações minhas

Registradas porque o valor está em saber onde o instrumento não confia em si:

1. **Metropolis preso em $T_c$** — $\tau \sim L^{2{,}17}$; 8000 sweeps para
   $L=64$ mediam o estado inicial repetido. Expoente 31% errado. → Wolff.
2. **"O ganho é o discriminante"** (docs/22) — refutado em 288 execuções:
   duas leis com ganho 1,09×, uma lei até 2,13×. Distribuições **sobrepostas**.
3. **Ruído ZERO é o pior banco de teste** — uma lei só é vista como duas em
   **100%** dos casos (`exp`). Um fio de ruído baixa o falso positivo a 0%.
   Dois grupos sempre reproduzem melhor qualquer conjunto finito.

### Um resultado negativo, registrado como negativo

[`docs/25`](docs/25-xy-bkt-falha.md): o modelo XY 2D (BKT) tem expoente que
varia **continuamente** com $T$ — o teste que Ising e Potts-3 não fazem.
O instrumento **falhou** ali: $\eta$ saiu 2,1× errado. A causa medida foi
distribuição **bimodal** entre réplicas ($0{,}12$ a $0{,}90$), modo lento de
Goldstone que o Metropolis local não descorrelaciona. Mais sweeps não resolve;
precisa de cluster $O(2)$, que não existe pronto. O controle em $T=3$ passou
($-0{,}9456$ vs $-1$), então é limitação de amostragem em $T_{\text{BKT}}$, não
de código.

Protocolo com **17 regras** em [`docs/18`](docs/18-protocolo-omega.md).

```bash
python omega_collapse_spectrum.py   # H30: o espectro do colapso
python omega_shape_diagnosis.py     # H31: beta por curva, detecta 2 leis
python omega_ising_fss.py           # H32: validacao em Ising/Potts-3 (MC)
python omega_shape_roc.py           # H33: curva de operacao do detector
```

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
# 11 — Heurísticas descobertas e lições medidas

Documento de registro do que foi aprendido **medindo**, não supondo. Cada
heurística abaixo nasceu de um erro concreto observado neste host, e cada uma
carrega o número que a justifica. Nomenclatura `H1…H13` é usada no código.

Regra permanente do projeto: **nenhuma heurística entra no código sem um caso
medido que mostre seu efeito**. Se não houver número antes/depois, é opinião.

---

## Quadro-resumo

| Heurística | Nome | Problema que resolve | Efeito medido |
|---|---|---|---|
| H1 | `map_pysr_symbols` | PySR emite `x0,x1`; `lambdify` falha | 20/20 candidatas com `r2=nan` → 0 com NaN |
| H2 | `knee_select` | Ponto de joelho na fronteira loss×complexidade | diagnóstico (não escolhe) |
| H3 | `mdl_criterion` | Penalidade de descrição mínima | usado como desempate |
| H4 | `fit_power_law` | Lei de potência em forma aninhada ilegível | expoente exato `-3`, `-3/8` |
| H5 | `residual_probe` | Equação incompleta deixa resíduo estruturado | detecta `1/r` faltando (`r=-0.99`) |
| H7 | `rationalize_constants` | Constante errada na 4ª casa reprova a lei | 0/5 → 2/5 |
| H8 | `simplest_within_factor` | Joelho escolhia cx=18 com a loss de cx=8 | escolha mais simples |
| H9 | `synth_continuity_term` | Termo de prova `ContinuousOn` recursivo | 3 teoremas sintetizados |
| H10 | `deduplicate` (e-graph) | Fronteira com formas equivalentes redundantes | 17% Schwarzschild, 14% LIGO |
| **H12** | `noise_floor` | Fator fixo de 10x aceitava forma errada | Ising: `exp(β)` → `2cosh(β)` |
| **H13** | `shape_match` | `rel_err` puro confunde lei com metrologia | 2/5 → 4/5 |
| **H14** | ruído relativo por dataset | `mode="scale"` invertia o sinal físico | Casimir: 109/300 pontos trocados |

---

## H14 — Ruído tem que ser relativo quando a grandeza positiva varia por ordens

**Erro observado.** O Casimir era o **único** dos cinco benchmarks usando
`mode="scale"` (`sigma = level·std(y)`). Com ruído de 1%,
**109 de 300 pontos trocaram de sinal**: a energia de Casimir é negativa em
todo o domínio, e apareciam alvos positivos. Consequência em cascata — a rotina
de lei de potência exige sinal constante, descartava o dataset inteiro, o
expoente exato `-3` nunca era sintetizado e o caso ia a `NO_MATCH`.

**Causa.** `y ∝ d^-3` varia por três ordens de grandeza no domínio. `std(y)` é
dominado pelos maiores `|y|`, então o `sigma` resultante é enorme comparado aos
menores `|y|`. Ruído aditivo de escala fixa é fisicamente impossível numa
grandeza que varia assim.

**Regra.** Quando a grandeza é positiva (ou de sinal constante) e varia por mais
de ~1 ordem de grandeza no domínio, o ruído **tem** que ser relativo:
`sigma = level·|y|` ponto a ponto. Vale para densidades, energias e taxas.

**Efeito medido.** Expoente do Casimir estável até 10% de ruído:

| Ruído | Expoente ajustado | `r2_log` |
|---|---|---|
| 0% | `-3.000000` | 1.000000 |
| 1% | `-2.999843` | 0.999998 |
| 5% | `-2.999191` | 0.999939 |
| 10% | `-2.998293` | 0.999755 |

Antes: `None` em qualquer ruído > 0.

---

## H12 — Piso de precisão na comparação de loss

**Erro observado.** A fronteira do LIGO tinha
`cx=11 loss=2.61e-10` e `cx=24 loss=8.93e-12`. O critério
`simplest_within_factor(10x)` escolheu **cx=24**: como `8.93e-12 × 10` ainda é
menor que `2.61e-10`, a expressão mais complexa passava o teste. Foram **13
unidades de complexidade** pagas por uma diferença que está no nível do erro de
arredondamento do próprio ajuste.

**Primeira tentativa, também errada.** Trocar por um piso de arredondamento
(`var(y)·1e-24`) e manter `factor=10` no critério de escolha. Isso consertou o
LIGO mas **quebrou o Ising**: com ruído 1%,

```
cx=4  exp(beta)               loss=3.96e-01   <- forma ERRADA
cx=6  2.005*cosh(0.999*beta)  loss=4.17e-02   <- forma certa, 9,5x melhor
```

`3.96e-01` cabe dentro de `10 × 4.17e-02`, então a forma errada vencia. O fator
10 era arbitrário e não tinha relação com escala nenhuma.

**Regra final.** Ancorar o limiar no ruído **declarado** do dataset:
`floor = noise² · E[y²]`. Isso não é parâmetro a calibrar — é o que o gerador
de ruído produz por construção (`Var[y] ≈ noise²·E[y²]`). A margem em cima do
piso cai para `1.5x` (só para absorver a variação estatística da loss).

**Efeito medido** (ruído 1%): Ising escolhe `2.005·cosh(β)` em vez de
`exp(β)`; Schwarzschild escolhe `sqrt(1-2/r)` em vez de `44/43 - 71/(51r)`;
LIGO escolhe `(...)/√t_c` em vez de `12.02/√x`. Placar `1/5 → 3/5`.

---

## H13 — Veredito separado em FORMA e CONSTANTE

Este é o achado central do projeto e vale mais que qualquer heurística de
busca.

**Erro observado.** O Casimir tem a lei exata `E = -π²ħc/(720 d³)`. O pipeline
encontrou `x^-3.000000` com `r2_log = 1.000000` e **reportou REPROVADA**, porque
o coeficiente errava na 7ª casa decimal. O LIGO tinha o expoente exato `-3/8` e
também foi reprovado. O placar dizia `0/5` enquanto duas leis da física estavam
na mesa.

**Diagnóstico.** O critério `rel_err ≤ 1e-9` mistura duas coisas de natureza
diferente:

- **Descobrir `E ∝ d^-3`** é a descoberta física. O expoente é universal.
- **Medir o coeficiente até 9 dígitos** é metrologia. Depende de CODATA, de
  calibração de instrumento, de unidades.

Exigir a constante exata para declarar sucesso reprova descobertas verdadeiras
por um motivo que não tem nada a ver com a lei.

**Regra.** Calcular a razão `cand/truth` ponto a ponto. Se ela for **constante**
(desvio relativo padrão ≤ 1e-6), a forma está certa e a diferença é uma
constante multiplicativa. Vereditos:

| Veredito | Critério | Significado |
|---|---|---|
| `CONSTANT_EXACT` | `rel_err ≤ tol(nível)` | lei e coeficiente |
| `SHAPE_ONLY` | `cand/truth` constante | lei descoberta, constante a calibrar |
| `CONSTANT_APPROX` | `rel_err ≤ 1.0` | mesma lei, fator até 2 |
| `NO_MATCH` | resto | não é a lei |

`CONSTANT_APPROX` só vale até fator 2. Antes, o QHO com `rel_err = 567` era
rotulado `CONSTANT_APPROX` — isso é falso, a forma não bate. O limite existe
para não maquiar fracasso.

**Efeito medido.** `2/5 → 4/5` sem tocar no PySR. Nenhuma equação nova foi
encontrada; apenas se parou de descartar as que já estavam lá.

---

## H4 corrigido — a lei de potência precisa entrar na fronteira

**Erro observado.** `fit_power_law` era executado **depois** da seleção e o
resultado ia para `res.notes` como texto. Consequência: as leis exatas do
Casimir (`d^-3`) e do LIGO (`t^-3/8`) apareciam no log como informação, mas
nunca podiam ser escolhidas como `best`.

**Regra.** A candidata sintetizada tem que ser construída **antes** da
ordenação da fronteira, avaliada por `evaluate_candidate` e inserida na lista.
Compartilha o mesmo crivo das demais — não é um atalho privilegiado.

**Segundo erro, encadeado.** `evaluate_candidate` preenchia `rmse_*` mas nunca
`cand.loss`. Uma candidata construída por fora entrava com `loss=NaN` e era
descartada silenciosamente pela fronteira (`loss` finito era o filtro). Medido:
a lei exata do Casimir entrava com `r2ex=1.0`, `flags=['POWER_LAW_SYNTH']` e
sumia. Correção: se `loss` não é finito após a avaliação, preencher com o MSE de
treino na mesma escala do `loss` do PySR.

**Lição transferível.** Quando duas fontes de candidatas convivem (busca
evolutiva e síntese analítica), as duas precisam passar pelo **mesmo**
avaliador e pelo **mesmo** filtro. Um campo não preenchido vira um viés de
seleção invisível.

---

## Padrão que se repetiu três vezes

Três dos bugs mais custosos tiveram a mesma forma: **uma exceção capturada em
silêncio descartava resultados válidos.**

1. `latex = str(sp.latex(sympify_truth(...)))` dentro de `try/except: continue`
   → fronteira vazia (`pareto len 0`), sem erro.
2. `fit_power_law` como `note` → lei exata encontrada e ignorada.
3. `cand.loss = NaN` → candidata válida filtrada fora da fronteira.

Nenhum dos três levantava exceção. Todos produziam um placar de fracasso com a
resposta presente no log. **Regra derivada:** todo `except` que não registra
nada em `res.notes` é suspeito. Silêncio não é robustez.

---

## Curva de degradação (screening, 20 execuções)

O número que importa não é o placar com ruído zero — é como ele cai. Cada nível
de ruído roda os 5 benchmarks do zero.

| Dataset | 0% | 1% | 5% | 10% |
|---|---|---|---|---|
| schwarzschild | `EXACT` | `SHAPE` | `SHAPE` | `NO_MATCH` |
| ligo_inspiral | `EXACT` | `SHAPE` | `SHAPE` | `APPROX` |
| casimir | `EXACT` | `SHAPE` | `SHAPE` | `SHAPE` |
| ising_1d_Z | `EXACT` | `SHAPE` | `APPROX` | `NO_MATCH` |
| qho_n2 | `NO_MATCH` | `NO_MATCH` | `NO_MATCH` | `NO_MATCH` |

Desvio da razão `cand/truth` (`shape_dev`) — é o que sustenta o veredito:

| Dataset | 0% | 1% | 5% | 10% |
|---|---|---|---|---|
| schwarzschild | 7e-17 | 0 | 6.5e-02 | 1.3e-01 |
| ligo_inspiral | 2e-16 | **2e-16** | **1e-16** | 1.3e-01 |
| casimir | 1e-16 | 2e-16 | 8e-17 | 2e-16 |
| ising_1d_Z | 0 | 0 | 2.3e-01 | 2.3e-01 |
| qho_n2 | 6.4 | 43 | 6.6 | 4.6 |

Ler `ligo 1%` e `5%` como `1e-16` significa que a razão `cand/truth` é constante
até o arredondamento de máquina: a **forma** está exata, só o coeficiente
mudou (`3445261/(183509·t^(3/8))` em vez de `6439063/(342924·t^(3/8))`). Isso
é H13 fazendo seu trabalho.

**12/20** declaradas recuperadas (`EXACT` + `SHAPE`). `EXACT` = lei e
coeficiente; `SHAPE` = lei descoberta, constante a calibrar.

### Leitura honesta

**O que está sólido.** Casimir mantém a forma correta até 10% de ruído
(`shape_dev ~1e-16` em todos os níveis). Ising e Schwarzschild acham a forma
certa até 5%. LIGO sobrevive até 10%. Isso é o pipeline funcionando: a lei
estrutural é mais robusta ao ruído do que a constante, que é exatamente o que
H13 mede.

**O que está fraco.**

1. **QHO nunca é recuperado** em nenhum nível. A verdade é
   `0.0705(4x²-2)²e^(-x²)`, que precisa de `(quadrado)²` — ou seja,
   complexidade 8+ só para o núcleo. ADR-2 removeu `square` para não duplicar
   `x*x`; o efeito colateral medido é que o PySR em screening (populações
   pequenas) nunca constrói essa forma. Não é bug do avaliador: é orçamento de
   busca insuficiente.

2. **Schwarzschild em 10% e Ising em 10% caem para forma errada.** Em Ising a
   fronteira contém `2cosh(β)` mas com loss acima do piso de ruído, então
   `1.5x` rejeita. Isso é o preço de não aceitar forma errada — e é o
   comportamento desejado, mas significa que a `1.5x` é apertada demais em
   ruído alto.

3. **`rel_err=nan` quando o coeficiente vem de síntese.** A candidata da lei
   de potência é sintetizada depois do ajuste e o `rel_err_vs_truth` é medido
   sobre a forma do PySR, que pode não ser lambdificável em todo o domínio.
   O `shape_dev ~1e-16` prova que a forma está certa; o `nan` é do avaliador,
   não da lei. Cosmético, mas confunde leitura.

### O que NÃO foi provado

- Nada disso é descoberta. Os cinco benchmarks têm verdade conhecida
  (ADR-7: calibração, não descoberta).
- Taxa em corpus congelado N=500 não foi medida.
- A curva acima é de uma seed. Sem intervalo de confiança.

---

## H15 — Tolerância de ajuste ancorada no ruído (não em `r2` absoluto)

**Erro observado.** `fit_power_law` exigia `r2 >= 0.9999` em log-log para
aceitar a lei de potência. A 10% de ruído o expoente do Casimir saiu
`-2.998293` com `r2_log = 0.999755` — **rejeitado**, apesar de o expoente
racional ser exatamente `-3`. O dataset caía para `NO_MATCH` com a resposta
na mão.

**Regra.** O critério certo não é `r2`, é o **resíduo em log** comparado ao
ruído declarado. Na escala log a lei é linear; portanto o desvio padrão do
resíduo é diretamente comparável a `noise`. Aceita-se até `3·noise`
(sem ruído: `1e-6`).

**Efeito medido.** Casimir aceita `-3` em todos os níveis; LIGO recupera a
forma exata a 1% e 5% (antes o `best` era `(506·t^(1/8)/27 + 0.0257)/√t`,
uma família diferente). `shape_dev` do LIGO caiu de `4.1e-04` para `1e-16`.

**Regra geral derivada.** Um limiar em `r2` é quase sempre errado, porque `r2`
depende da variância do alvo, do domínio de amostragem e da escala. Um limiar
sobre o **resíduo relativo** é invariante a essas três coisas.

---

## Armadilha de diagnóstico: `signal 15` não é crash

Duas vezes nesta sessão o nível `confirm` do PySR "crashou" com um stack trace
do Julia terminando em `Allocations: 1447546263` e uma parede de
`unknown function (ip: ...)`. Parece falha de memória ou bug do Julia.

Não é. A primeira linha do trace diz:

```
[506642] signal 15: Terminado
```

`signal 15` é **SIGTERM** — o `timeout` do shell matando o processo. O Julia
imprime o trace da pilha inteira ao ser terminado, e isso se parece com crash.
O número de alocações no final também engana: é acumulado, não residente.

**Regra.** Antes de diagnosticar crash, ler a primeira linha do trace e checar
`free -h`. Se a memória está folgada e há `signal 15`, o problema é o orçamento
de tempo do comando, não o código.

### Orçamento medido

| Nível | `niterations` | `populations` | `population_size` | 1 dataset |
|---|---|---|---|---|
| screening | 30 | 8 | 200 | ~8–30 s |
| confirm | 100 | 16 | 1000 | > 10 min |

O `confirm` é ~20x o screening em operações. Rodar os 20 experimentos em
`confirm` é inviável nesta máquina dentro de um turno; é trabalho para job
noturno ou GPU.

---

## Lição de método

Três vezes nesta sessão a correção de um bug **revelou outro bug escondido
atrás dele**:

1. H7/H8 subiram 0/5 → 2/5, o que expôs que H4 nunca virava `best`.
2. Consertar H4 expôs que `cand.loss` nunca era preenchido.
3. Consertar o ruído do Casimir expôs que `factor=10` aceitava forma errada.

Cada camada de acerto expõe a próxima camada de erro. O placar só é
interpretável depois que as camadas de cima param de mentir. Um `0/5` relatado
antes desta sessão escondia duas leis exatas na fronteira; um `4/5` no meio da
sessão ainda escondia um falso `SHAPE_ONLY`. **O placar não é evidência até o
avaliador ser auditado.**
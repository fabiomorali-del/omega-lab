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
| **H15** | tolerância pelo resíduo em log | `r2 ≥ 0.9999` rejeitava expoente exato | Casimir `-3` aceito até 10% |
| **H16** | `fit_poly_times_exp` | PySR nunca acha `polinômio × gaussiana` | QHO: 0/4 → 3/4 |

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

## Curva de degradação (screening, 20 execuções)

| Dataset | 0% | 1% | 5% | 10% |
|---|---|---|---|---|
| schwarzschild | `EXACT` | `SHAPE` | `SHAPE` | `NO_MATCH` |
| ligo_inspiral | `EXACT` | `SHAPE` | `SHAPE` | `APPROX` |
| casimir | `EXACT` | `SHAPE` | `SHAPE` | `SHAPE` |
| ising_1d_Z | `EXACT` | `SHAPE` | `APPROX` | `NO_MATCH` |
| qho_n2 | `EXACT` | `SHAPE` | `SHAPE` | `NO_MATCH` |

**15/20** com a lei identificada (`EXACT` + `SHAPE`). Desvio da razão
`cand/truth`, que é o que sustenta cada veredito:

| Dataset | 0% | 1% | 5% | 10% |
|---|---|---|---|---|
| schwarzschild | 7e-17 | 0 | 6.5e-02 | 1.3e-01 |
| ligo_inspiral | 2e-16 | 2e-16 | 1e-16 | 1.3e-01 |
| casimir | 1e-16 | 2e-16 | 8e-17 | 2e-16 |
| ising_1d_Z | 0 | 0 | 2.3e-01 | 2.3e-01 |
| qho_n2 | 5e-13 | 1.8e-02 | 3.4e-02 | 2.0e-01 |

**Sólido:** Casimir mantém `shape_dev ~1e-16` até 10% de ruído, e o LIGO até 5%
— a razão `cand/truth` é constante até o arredondamento de máquina, ou seja a
lei está exata e só o coeficiente se move.

**Fraco:** Schwarzschild, Ising e QHO caem em 10%. No QHO a causa é a poda por
teste F deixar passar grau alto com ruído grande. É limiar/orçamento, não falha
de família.

### O que NÃO está provado

- Nada disso é descoberta: os cinco benchmarks têm verdade conhecida
  (ADR-7 — calibração, não descoberta).
- Taxa em corpus congelado N=500 não foi medida.
- A curva é de uma seed; sem intervalo de confiança.

---

## H16 — Polinômio × gaussiana resolvido por álgebra linear

Este é o único caso em que a resposta certa **não** foi dar mais poder de busca.

**Limite medido do PySR — e o resultado contra-intuitivo.** A densidade do
oscilador harmônico é `H_n(x)²exp(-x²)` — polinômio vezes gaussiana.

| nível | iterações | populações | tempo (ruído 0%) | tempo (ruído 1%) | resultado |
|---|---|---|---|---|---|
| screening | 30 | 8 | 8 s | 10 s | `NO_MATCH` |
| confirm | 100 | 16 | **1805 s** | **1635 s** | `NO_MATCH` (pior) |

Aumentar o orçamento em ~200x (8 s → 1805 s, 57 min para os dois níveis) não só
falhou: **produziu ajuste pior**. O melhor candidato em `confirm` foi

```
-6·sin(16·sin(20x/61)/3)·sin(305·sin(187·sin(0.16x)/59)/59)/19 + 0.285
```

com `loss = 2.27e-06` — dez mil vezes menor que o do screening — e
`shape_dev = 4.60`. É o caso mais limpo de impostor de Pareto que este projeto
produziu: complexidade 22, erro relativo 113, e a loss dizendo "quase perfeito".

O diagnóstico que a loss esconde: senos aninhados ajustam qualquer oscilação
local sem representar estrutura algébrica nenhuma. Comparar com a resposta certa
(`shape_dev = 5e-13` pelo caminho H16) mostra que o problema nunca foi
orçamento de busca.

O custo é estrutural: o PySR tem que construir a fatoração por busca evolutiva,
e `x²` aparece *dentro* e *fora* do expoente ao mesmo tempo. Mais gerações dão
mais liberdade para sobreajustar por um caminho que não é o da física.

**A redução.** Para `a` fixo em `y = P(x)·exp(-a·x²)`, o modelo é **linear nos
coeficientes**:

```
y ≈ Σ_k c_k · x^k · exp(-a·x²)
```

Os `c_k` saem de mínimos quadrados (exato). Só `a` — **um** parâmetro — precisa
de busca. Busca combinatória vira busca 1D mais um solve linear.

**Resultado.** QHO passa de `NO_MATCH` em todos os níveis para
`EXACT / SHAPE / SHAPE / NO_MATCH` — em **8 segundos**, contra os 1805 s que o
PySR gastava para errar mais. A estrutura recuperada em todos os níveis
chega ao mesmo lugar:

| ruído | `a` | grau | `c₂` | `c₄` |
|---|---|---|---|---|
| 0% | 1.00000 | 4 | -1.12838 | 1.12838 |
| 1% | 0.99988 | 4 | -1.12838 | 1.12741 |
| 5% | 0.99939 | 4 | -1.12838 | 1.12351 |
| 10% | 0.99877 | 4 | -1.12847 | 1.11865 |

O valor fecha com a verdade oculta, `0.0705236979·(4x²−2)²·e^{-x²}`: expandindo,
o coeficiente de `x²e^{-x²}` é `0.0705236979·(−16) = −1.128379` e o de
`x⁴e^{-x²}` é `0.0705236979·16 = 1.128379`. Ambos aparecem nas quatro linhas.

### Quatro erros encadeados até chegar aqui

**(1) Envelope degenerado roubava outros casos.** Com `a → 0`, `exp(-a·x²) ≈ 1`
e o polinômio faz uma série de Taylor de qualquer função suave. Medido: o Ising
caiu de `EXACT` para `APPROX` porque `a = 0.00067` "ajustou" `cosh(β)`.
Portão: exigir `a·range(x²) ≥ 2` (o envelope cai ao menos `e⁻²`). Sem isso não
é gaussiana, é polinômio disfarçado.

**(2) Podar por magnitude é o critério errado.** A primeira poda descartava
termos cuja contribuição fosse menor que o ruído. Sobraram justamente os
coeficientes **ímpares** `x³` e `x¹` — porque `x³e^{-x²}` tem pico ~50x maior
que `e^{-x²}`, mas eles *cancelam*: a densidade é uma função **par**.
Contribuição grande não significa coeficiente significativo.

**(3) O critério certo é o erro padrão.** `t_k = |c_k| / SE(c_k)`, com
`SE(c_k) = sqrt(σ²·[(AᵀA)⁻¹]_kk)`. Descarta quando o intervalo 3σ contém zero.

**(4) Mas a ORDEM estava errada** — e o p-valor também. Podar e depois refinar
`a` **desfazia** a poda: o refino refitava o grau pleno e os termos voltavam com
`~3e-04`. A poda tem que ser o último passo, com refit só no subconjunto. E o
critério de aceitação não pode ser "RSS não piora": remover 2 parâmetros sobe o
RSS em 0,066%, o que é exatamente o esperado, e um limiar de `1e-6` recusava a
poda correta. Critério final: teste F da restrição,

```
F = ((RSS_restrito − RSS_pleno)/q) / (RSS_pleno/(n−p))   aceita se F < 4
```

---

## Padrão que se repetiu quatro vezes

Quatro vezes nesta sessão a correção de um bug **revelou outro bug escondido
atrás dele**:

1. H13 (forma ≠ constante) subiu 2/5 → 4/5, expondo que H4 nunca virava `best`.
2. Mover a síntese expôs que `evaluate_candidate` nunca preenchia `cand.loss`:
   a candidata entrava com `NaN` e era filtrada em silêncio.
3. Consertar o ruído do Casimir expôs que `factor=10` aceitava forma errada
   (`exp(β)` vencendo `2cosh(β)`).
4. Construir H16 expôs **quatro** camadas dentro de si: envelope degenerado,
   poda por magnitude, poda por erro padrão e, por fim, a ordem poda↔refino mais
   o critério de aceitação (teste F, não "RSS não piora").

### A lição que o `confirm` comprou por 57 minutos

Antes de otimizar o buscador, verificar se o problema é **busca** ou
**representação**. Se a família de funções tem forma fechada em parte dos
parâmetros, nenhuma quantidade de CPU compensa não explorar isso — e pior, o
buscador genérico usa a liberdade extra para sobreajustar (`loss 2.27e-06`,
`rel_err 113`). O sinal de que é representação: a loss cai enquanto a
generalização piora.

Cada camada de acerto expõe a próxima camada de erro. O placar só é
interpretável depois que as camadas de cima param de mentir. Um `0/5` relatado
antes desta sessão escondia duas leis exatas na fronteira; um `4/5` no meio da
sessão ainda escondia um falso `SHAPE_ONLY`. **O placar não é evidência até o
avaliador ser auditado.**
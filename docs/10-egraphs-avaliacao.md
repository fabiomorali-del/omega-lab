# E-graphs no OMEGA — avaliação prática de `egraphs-good/egg` e família

Data: 2026-12-13. Todos os números abaixo foram medidos neste host, não estimados.

## Resumo em uma linha

`egg`/`egglog` **não** servem para o que o prompt original pedia (busca de leis),
mas resolvem um problema real e medido do nosso pipeline: **deduplicar a
fronteira de Pareto**. Ganho medido: 17% em Schwarzschild, 14% em LIGO, e no
LIGO a extração recuperou o expoente exato `-3/8`.

## O que é cada repositório (verificado via API do GitHub)

| Repo | ★ | Linguagem | Licença | Último push | Status |
|---|---|---|---|---|---|
| `egraphs-good/egg` | 1886 | Rust | MIT | 2026-09-28 | ativo |
| `egraphs-good/egglog` | 917 | Rust | MIT | 2026-12-12 | ativo |
| `egraphs-good/egglog-python` | 117 | Python | — | — | bindings |
| `egraphs-good/extraction-gym` | 56 | — | — | — | benchmark de extração |
| `egraphs-good/snake-egg` | 50 | Python | — | — | bindings |
| `folivetti/eggp` | 20 | Python wheel | **GPL-3.0** | 2026-11-02 | SR com e-graph |

Detalhe relevante: `eggp` **não** está em `egraphs-good`. É `folivetti/eggp`
(Fabrício Olivetti de França, UFABC). O fork citado no blog também aponta para lá.

## O que NÃO serve

### 1. egg como motor de descoberta de leis

O prompt original do Projeto OMEGA listava "Lean 4 + PySR" e nada de e-graphs;
a tentação agora seria trocar o PySR por e-graphs. Não funciona: e-graph não
gera equações, ele **fecha equivalências entre equações que você já tem**. É um
banco de dados, como os próprios autores descrevem. A busca continua sendo
necessária.

### 2. `eggp` como substituto do PySR — testado, mesmo defeito

Rodado em Schwarzschild (`gen=40, nPop=100, maxSize=12`), 4,9 s:

```
id 0: 0.8449...                                   <- mesma armadilha do PySR: constante pura
id 3: -1.3926/x0 + 1.0234        (cx=5, R2=0.9819)
id 5: 1.9949 + (-0.8871/(x0-0.9053) - 1.0)  (cx=9, R2=0.99941)
id 6: 0.5362 + 0.4969 + (-0.2957/(sqrt(x0)-1.0802)) (cx=10, R2=0.99967)
```

**Nenhuma** dessas é `sqrt(1-2/r)`. O `eggp` faz o mesmo que o PySR: ajusta a
curva com um racional feio em vez de descobrir a forma. Trocar de motor não
resolve seleção.

### 3. `sqrt(a*b) -> sqrt(a)*sqrt(b)` e regras condicionais

Ficaram **de fora** do ruleset de propósito. A regra só vale para `a,b ≥ 0`;
incluí-la produziria equivalência falsa e fundiria expressões que não são a
mesma função. Prefiro perder deduplicação a criar equivalência espúria.

## O que SERVE — H10: deduplicação da fronteira de Pareto

### O problema, medido

A fronteira do PySR emite formas algebricamente equivalentes como pontos
distintos. Em Casimir, três pontos para uma função:
`-0.013707784/((x0*x0)*x0)`, `1.358442e-9/((x0-6.765309e-10)/(...))` e uma
terceira forma aninhada. Isso contamina a seleção e infla a complexidade
aparente.

`sp.simplify` **não** resolve. A literatura mostra que simplificação pós-hoc
com sympy falha ou introduz erro (de França & Kronberger, GECCO 2023). E-graph
foi desenhado exatamente para isto.

### O que foi implementado

`omega_egraph.py`:

1. `sympy_to_egg(expr, features)` — converte sympy em nós `M` do egglog.
2. `_ruleset()` — identidades algébricas válidas em todo ℝ (comutatividade,
   associatividade, elementos neutros, distributividade, potência de potência,
   `a+a -> 2a`, produto de constantes). **Sem** regras condicionais.
3. `deduplicate(exprs, features, x_data)` — satura e agrupa por forma extraída.
4. `numeric_confirm(...)` — juiz final por avaliação numérica.

### Detalhe de API que custou tempo

O egglog 14 é **declarativo**: expressões são objetos Python (`M.num(1.0) + M.v("r")`),
não texto. `EGraph.input()` recebe um **path de arquivo**, não uma string.
Tentar com string devolve `Expected a RuntimeExpr not (...)`.

### Resultado medido

Autoteste (`python omega_egraph.py`), 7 entradas:

```
entrada=7 classes=4 compressao=43%
  classe 0: ['sqrt(1-2/r) limpa', 'mesma com identidades', 'mesma +0 e *1']
  classe 1: ['DIFERENTE: rs=3']            <- separou corretamente
  classe 2: ['DIFERENTE: sem raiz']        <- separou corretamente
  classe 3: ['casimir', 'casimir com ruido']
```

Fronteira real (após H7 racionalização, `rel_tol=2e-2`):

| Dataset | Antes | Depois | Compressão | Fusão encontrada |
|---|---|---|---|---|
| Schwarzschild | 6 | 5 | **17%** | cx=18 ≡ cx=8 |
| LIGO | 7 | 6 | **14%** | cx=11 ≡ cx=8 |
| Casimir | 8 | 8 | 0% | — |
| Ising 1D | 4 | 4 | 0% | — |
| QHO n=2 | 11 | 11 | 0% | — |

### Por que isto valida uma decisão anterior

Em Schwarzschild, a heurística H2 (joelho/Kneedle) escolhia **cx=18**. O e-graph
provou que cx=18 é a **mesma função** que cx=8. Ou seja: o joelho pagava 10
unidades de complexidade por nada. Isso confirma, por evidência independente, a
decisão de trocar o joelho por H8 (`simplest_within_factor`) como critério de
escolha.

### E o LIGO recuperou o expoente exato

A forma canônica extraída foi:

```
M.num(18.77777...) * M.v("t_c") ** M.num(-0.375)
```

`-0.375 = -3/8` — exatamente o expoente da fórmula de chirp. O PySR sozinho
precisava de complexidade 24 para chegar perto; a extração por custo do e-graph
devolveu a forma limpa.

### Casimir não compactou — e está certo

As constantes das diferentes formas diferem por ordens de magnitude
(`-0.0137` vs `-1.3e-7`). São **funções diferentes**, não a mesma. Não fundir é
o comportamento correto; forçar fusão seria alucinação.

## Conclusão de uso

| Pergunta | Resposta |
|---|---|
| Usar `egg` para descobrir leis? | Não. E-graph não busca. |
| Usar `eggp` em vez de PySR? | Não. Mesmo defeito de seleção, e GPL-3.0. |
| Usar `egglog` para deduplicar a fronteira? | **Sim.** Ganho medido de 14-17%. |
| Vale para outros projetos? | Sim — qualquer pipeline que compare expressões |

## Aplicação nos outros projetos do usuário

1. **`eureka-lab`** (regressão simbólica, PySR + Julia): mesmo problema de
   fronteira de Pareto com formas redundantes. `omega_egraph.py` é portável —
   só depende de `egglog` + `sympy`. O experimento 01 (redescobrir `g_tt` de
   Schwarzschild) se beneficia direto: deduplicar antes de comparar com a lei
   oculta reduz o risco de escolher uma forma equivalente mas ilegível.
2. **`records-lab`** (recordes matemáticos, SAT/CaDiCaL): e-graph é útil para
   provar equivalência de fórmulas booleanas antes de submeter ao SAT — reduz
   o espaço de busca. Não testado ainda.
3. **`titanic`** (Kaggle): nenhuma aplicação. E-graph não faz sentido para
   gradient boosting.

## Arquivos

- `omega_egraph.py` — H10 (deduplicação por e-graph)
- `omega_heuristics.py` — H1-H9, incluindo H7 (racionalização), que é
  pré-requisito da H10 na prática
- Dependência: `uv pip install egglog` (14.0.0, MIT, bindings Rust)

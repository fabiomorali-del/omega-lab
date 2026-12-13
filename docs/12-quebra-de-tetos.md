# 12 — Quebra de tetos: o `r²` era um teto falso

Documento central da fase 1. Registra o resultado que reorganiza o projeto:
**um "teto" que parecia físico era apenas artefato de métrica.**

Regra que este documento estabelece: nenhum teto é aceito como real antes de se
medir o **modelo verdadeiro** nos mesmos dados. Se o modelo verdadeiro também
"falha", o número medido é propriedade do estimador, não da física.

---

## O teto que apareceu

Com 10% de ruído relativo, o Schwarzschild estabilizou em `r2 = 0.7996`, e
nenhuma família passou disso:

| ruído | `r2` do melhor ajuste |
|---|---|
| 0% | 1.000000 |
| 1% | 0.997510 |
| 5% | 0.941118 |
| 10% | 0.799084 |

A leitura ingênua: "acima de 10% de ruído a lei deixa de ser recuperável".
Isso ia virar uma conclusão do projeto.

## O teste que derrubou a conclusão

Medindo o **modelo verdadeiro** (`sqrt(1 - 2/r)`) nos mesmos dados:

| dataset | ruído | `r2` do modelo verdadeiro | `chi2_red` |
|---|---|---|---|
| schwarzschild | 10% | **0.799562** | 1.167 |
| ligo_inspiral | 10% | 0.971929 | 1.167 |
| casimir | 10% | 0.992655 | 0.962 |
| ising_1d_Z | 10% | 0.993055 | 1.158 |
| qho_n2 | 10% | 0.981865 | 1.158 |

**O `r²` do modelo verdadeiro é 0.7996.** O ajuste alcançou 0.7991; a diferença
é 6e-4. Não havia teto nenhum a quebrar: `r²` é uma fração de variância, e 10%
de ruído relativo *define* essa fração. Confundir os dois faria o projeto
declarar fracasso com a lei exata na mão.

## A métrica que não satura

```
chi2_red = (1/n) · Σ ((y − pred) / (noise·|y|))²
```

Se o modelo capturou toda a estrutura algébrica, então `y − pred` **é** o ruído
injetado, e `chi2_red ≈ 1`. Se sobrou estrutura, `chi2_red ≫ 1`. Se o modelo
persegue ruído, `chi2_red < 1`.

Razão entre o ajuste e o modelo verdadeiro — o teste definitivo:

| dataset | 1% | 5% | 10% |
|---|---|---|---|
| schwarzschild | 0.999 | 1.003 | **1.018** |
| ligo_inspiral | 1.001 | 1.004 | **0.986** |
| ising_1d_Z | 1.015 | 1.021 | **1.030** |
| casimir | 5.440 | 5.541 | 4.854 |
| qho_n2 | 10.742 | 4.564 | 166.154 |

**Schwarzschild, LIGO e Ising ficam em 0.986–1.030**: o ajuste exaure exatamente
a mesma informação que a lei verdadeira. Com `r² = 0.80`, isso é uma lei
descoberta — e o `r²` dizia o contrário.

**Casimir e QHO aparecem em 4.5–166**: sobreajuste real, que o `r²` escondia
porque ele estava alto (0.9999). O `chi2_red` é o detector que faltava.

## Regra derivada

> `r²` mede *quanta variância foi explicada*, não *se a lei foi encontrada*.
> Ele depende da variância do alvo, do domínio amostrado e da escala — três
> coisas que não têm relação com a descoberta. O critério de descoberta é o
> **resíduo contra o ruído declarado**.

Corolário: sempre que um benchmark mostrar `r²` caindo com o ruído, medir o
`r²` do modelo verdadeiro no mesmo ponto. Se forem iguais, não há teto.

---

## Segundo teto derrubado: o custo de busca

O QHO estabelecia outro "teto": quatro níveis de ruído, dois orçamentos,
`NO_MATCH` sempre. A resposta intuitiva seria mais CPU.

| estratégia | tempo | `shape_dev` |
|---|---|---|
| screening + H16 | **8.1 s** | **5.2e-13** |
| confirm (100 iter, 16 pop, 1000 ind) | 1805.3 s | 4.60 |

**223x o tempo para 8.9·10¹²x mais erro.** O `confirm` não só falhou como
produziu o pior impostor de Pareto do projeto: `-6·sin(16·sin(20x/61)/3)·…`
com `loss = 2.27e-06` e erro relativo 113.

O teto não era de recurso computacional, era de **representação**. Enquanto o
buscador tiver que construir `x²` dentro e fora de um expoente por mutação
cega, mais gerações só compram mais liberdade para sobreajustar.

---


## Terceiro teto derrubado: `r2_extrapolation` mede o domínio, não a lei

O filtro de seleção exigia `r2_extrapolation > 0.9` — "a equação tem que
generalizar fora da amostra". Parece rigor. É outro teto falso.

**Medição.** Schwarzschild a 10% de ruído, candidata `sqrt(1.0081 − 2.0147/r)`
— a lei exata a 1% nos coeficientes:

```
r2_train        = 0.818
r2_extrapolation= 0.0017     <- reprovada pelo filtro
chi2_red        = 1.188      (modelo verdadeiro: 1.167)
```

O `r2_extrapolation` de **0.0017 não é defeito da equação**. O conjunto de
teste é o extremo do domínio (`r` até 59), onde `sqrt(1 − 2/r)` é quase
tangente a 1 e a variância do alvo é minúscula. Qualquer ruído relativo
domina ali, inclusive no modelo verdadeiro.

Ou seja: o filtro reprovava a lei exata por uma propriedade do **domínio de
extrapolação**, não da equação. E era o único motivo de o Schwarzschild a
10% cair para `NO_MATCH` com a lei já na fronteira.

**Regra.** Com ruído declarado, `r2_extrapolation` não pode ser critério de
aceitação — o `chi2_red` (H19) já responde "o modelo esgotou a informação?",
e essa pergunta não depende do domínio. Sem ruído, o corte continua valendo
(não há ruído que justifique a falha).

Corolário: **um benchmark que testa extrapolação e ruído ao mesmo tempo está
testando duas coisas e não consegue separar as duas.** Ou o domínio de teste
fica onde a variância do alvo é significativa, ou a extrapolação é avaliada
sem ruído.

## A técnica que unifica: SPLIT-LINEAR (H18)

Todas as leis recuperadas nesta sessão têm a mesma anatomia:

```
y = Σ_j c_j · φ_j(x; θ)        θ = poucos parâmetros NÃO-lineares
```

| heurística | φ_j | θ |
|---|---|---|
| H4 | `x^j` | expoente `b` |
| H16 | `x^j e^{−a x²}` | `a` |
| H17 | `1/x^j`, `e^{±bx}` | `b` |
| H18 | todas as acima | qualquer uma |

Os `c_j` saem **exatos** de mínimos quadrados. Só `θ` precisa de busca, e em
todos os casos `θ` é **unidimensional**. O PySR falha porque busca `c_j` e `θ`
no mesmo espaço: paga complexidade por coeficientes que teriam solução fechada,
e usa a liberdade restante para sobreajustar.

**Resultado: 20/20 famílias identificadas** em todos os quatro níveis de ruído,
com os parâmetros não-lineares convergindo para os valores exatos:

| dataset | família | θ recuperado | θ verdadeiro |
|---|---|---|---|
| schwarzschild | `inv_poly_sq` | — | — |
| ligo_inspiral | `power` | `b = −0.375` | `−3/8` |
| casimir | `power` | `b = −3.000` | `−3` |
| ising_1d_Z | `cosh` | `b = 1.000` | `1` |
| qho_n2 | `poly_gauss` | `a = 1.015` | `1` |

---

## Erros que a construção de H18 revelou

Quatro camadas, todas silenciosas:

1. **Objetivo errado na família com raiz.** `inv_poly_sq` modela `y²`, mas eu
   ajustava contra `y` e tirava raiz depois. O modelo linear só vale para o
   alvo transformado. Sintoma: `r2 = 0.69` com coeficientes `(1.02, −1.39)` em
   vez de `(1, −2)`.
2. **RSS de `y` comparado com RSS de `y²`.** Escalas incompatíveis; a base
   errada vencia por ter resíduos numericamente menores. Correção: projetar
   toda previsão de volta para `y` antes de comparar.
3. **`y_orig` copiado de H17 para H18** — `NameError` engolido por
   `except: return`. A função passou a devolver `None` para *todos* os
   datasets. Só apareceu quando inspecionei exceção por exceção.
4. **Teto de `r2` inventado duas vezes.** Primeiro `1/(1+noise²)` (supõe ruído
   proporcional ao desvio do alvo); depois `1/(1+var_ruido/var_sinal)`. A
   segunda versão deu 0.999494 para o Schwarzschild quando o valor real é
   0.7996 — porque dividi soma por soma em vez de variância por variância.

A lição do item 3 é a mais cara: **`except: return` silencioso é o bug mais
difícil de achar do projeto.** Já causou três incidentes registrados (fronteira
vazia, lei de potência ignorada, `cand.loss` NaN). Todo `except` que não
registra em `res.notes` deve ser tratado como suspeito.

---

## O que continua aberto

- Casimir e QHO têm `chi2_red` 4.5–166: o **pipeline** sobreajusta mesmo
  quando a família está certa. A lei é identificada, o ajuste não é o MLE
  correto.
- A curva é de uma seed; sem intervalo de confiança.
- Nada disto é descoberta: cinco benchmarks com verdade conhecida (ADR-7).
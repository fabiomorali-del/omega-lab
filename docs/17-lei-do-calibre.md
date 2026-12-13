# 17 — A LEI DO CALIBRE: qual expoente de uma lei de escala é físico

**Status: resultado próprio, medido neste host, não encontrado na literatura
(ver docs/16 e a busca registrada no fim).**

---

## A fórmula

Para uma família de curvas que obedece a uma lei de escala

```
y = x^α · g( x / T^β )
```

o resíduo de colapso tem uma **parábola exata** em torno do verdadeiro α:

```
r(α₀ + δ) = r(α₀) + β² · σ²(ln T) · δ²
```

com **curvatura prevista e não ajustada**:

```
A = β² · σ²(ln T)          σ(ln T) = desvio-padrão de ln T entre as curvas
```

e a **largura do intervalo de α que o dado não consegue separar**:

```
L(α) = C · ε / (β · σ(ln T))        C = 1.95 ± 0.05
```

onde `ε` é o nível de ruído relativo dos dados.

**Medição:** A_medido / A_previsto = **1,0000 com CV = 0,0% em 36
configurações** (3 ruídos × 4 valores de β × 3 faixas de T, 281 pontos de
α cada). A curvatura não é ajustada — é calculada. E a lei de L fecha com
R² = 0,98, expoentes medidos (−1,121 e +1,101) contra previstos (−1 e +1).

---

## O teorema que ela carrega: α não é observável

A família tem uma simetria **exata**. Faça

```
α → α + s,     g(u) → u^(−s) g(u)
```

então

```
x^(α+s) · (x/T^β)^(−s) · g(u)
  = T^(β·s) · x^α · g(u)
  = T^(β·s) · y
```

Os dados ficam **idênticos** — medido, erro relativo 2,2e-16 — mas cada
curva ganha uma amplitude `T_i^(βs)` **constante e diferente por curva**.

Consequência:

* **Se a amplitude absoluta de cada curva é conhecida** (radiometria
  absoluta), a simetria quebra e α é identificável.
* **Se a amplitude de cada curva é desconhecida** — o caso de qualquer
  experimento em unidades arbitrárias: fluxo em contagens, densidade
  normalizada, sinal sem calibração absoluta — então `α+s` é
  **indistinguível** de `α`, para **todo** `s`.

**α não está nos dados. Está na convenção.**

Medido em Planck com 1% de ruído:

```
                                razão max/min do resíduo
amplitude FIXA (radiometria)          5.979×        → α identificável
amplitude LIVRE (caso experimental)     1,0000×      → α INOBSERVÁVEL
```

O resíduo com amplitude livre é **5,3978e-05 para α = 2,0; 2,5; 3,0; 3,5 e
4,0** — igual ao quinto dígito. Sem ruído, o mesmo: 2,103e-09 em todos.

### O que sobrevive ao calibre

**β sobrevive.** O expoente *dentro* da variável de escala é físico: com
amplitude livre, o mínimo em β continua com razão max/min de **84.835×**,
no β correto (1,00). O expoente *fora* da variável de escala é convenção.

Isso é uma regra geral e vale fora deste projeto:

> **Numa lei de escala, só o expoente que está DENTRO da variável de escala
> é uma medida. O expoente de fora mede a unidade em que você escolheu
> expressar y.**

`B_ν ∝ ν³` não é um fato sobre o espectro de Planck. É um fato sobre a
escolha de fatorar ν³. Que o argumento seja `ν/T` **é** um fato.

---

## O corolário utilizável: uma calibração resolve tudo

Se **uma única** curva (uma temperatura) for medida em unidades absolutas,
o calibre fica fixo e α passa a ser determinável para todas as outras.

```
                                 razão max/min    mínimo em α
todas as amplitudes livres           1,000×        (nenhum)
1 curva com amplitude fixa        17.334×          2,00 (verdade)
```

Este é um resultado **acionável**: compra um detector calibrado, mede uma
curva, e o expoente de todas as outras deixa de ser arbitrário.

---

## A lei de projeto experimental

```
L(α) = C · ε / (β · σ(ln T))
```

Invertendo: para determinar α com incerteza alvo `ε_α`, o experimento precisa

```
σ(ln T)  ≥  C · ε / (β · ε_α)
```

Casos concretos (ε = 1%, β = 1, ε_α = 0,01):

| o que se controla | exigência |
|---|---|
| faixa de temperatura | σ(ln T) ≥ 1,95 → T_max/T_min ≈ e^3,9 ≈ 50× |
| ruído | ε ≤ 0,5% se σ(ln T) = 1 |
| expoente β | se β = 0,1, precisa de 10× mais faixa de T |

Se β = 0, α é **exatamente** inobservável, para qualquer quantidade de
dados. Não é "difícil": é impossível.

---

## Retrospectiva: explica o que eu tinha descartado como erro

No H24 obtive α = 2,8475 e depois α = 2,91 antes de chegar em 2,9988.
Consertei métrica e otimizador e tratei os dois como bug. **Eram os dois
coisas diferentes, e nenhuma era só bug:**

* 2,8475 era métrica errada (variância dentro da faixa captura a inclinação);
* 2,91 era o otimizador preso (α e β correlacionados).

O que a lei do calibre acrescenta é diferente e mais importante: **a
precisão reportada estava errada em princípio.** `α = 2,9988` com 4
decimais sugere uma informação que os dados não carregam. A resposta honesta
para Planck com 1% de ruído, amplitude fixa, é

```
α = 3,00 ± 0,01     (faixa que o DADO não separa, não barra estatística)
```

E com amplitude livre, a resposta honesta é: **α não é determinável.**

---

## O que é nosso e o que não é

**Não é nosso:**

* medir colapso por interpolação e minimizar resíduo — Bhattacharjee & Seno
  (2001), Houdayer & Hartmann (2004), autoScale.py (2009);
* Nelder-Mead para isso — autoScale.py, 2009;
* que baixa dispersão no colapso engana — Reichardt et al., PRL 124, 084503
  (2020);
* comparar com nulo — prática padrão em surrogate data testing;
* a *ideia qualitativa* de que mais faixa de T dá mais precisão —
  D-optimalidade clássica (Box & Lucas 1959; Atkinson & Donev 1992).

**É nosso (até onde a busca alcançou):**

1. A **forma fechada exata** `A = β²·σ²(ln T)` para a curvatura do perfil de
   colapso, sem constante de ajuste. Verificada em 36 configurações com
   CV = 0,0%.
2. A identificação da **simetria de calibre** `α → α+s, g → u^(−s)g` como
   a razão pela qual α não é observável, e a demonstração de que só o
   expoente **interno** é físico.
3. A **fórmula de projeto** `L = C·ε/(β·σ(ln T))` com C = 1,95 ± 0,05,
   testada com R² = 0,98.
4. A previsão, confirmada, de que **uma única calibração absoluta** quebra a
   degenerescência (17.334× de contraste).

Nenhum desses quatro aparece nas buscas de docs/16. Não é prova de que não
existe em algum artigo que o buscador não indexou — é o registro honesto do
que foi procurado. Se alguém mostrar que já está publicado, o resultado não
muda (está medido), mas a atribuição muda, e isto será corrigido.

---

## Arquivos

| arquivo | conteúdo |
|---|---|
| `omega_scaling_law.py` | colapso por grade comum; descoberta de (α,β) por Nelder-Mead |
| `omega_scaling_blind.py` | teste cego: 12/12 expoentes sorteados recuperados |
| `omega_identifiability.py` | redundância exata; amplitude fixa vs livre |
| `omega_gauge_law.py` | versão 1 da lei de projeto (falhou; diagnóstico) |
| `omega_identifiability_law.py` | **forma fechada A = β²σ²(ln T)** e a lei de L |
| `results/identifiability_law.json` | 36 configurações, coeficientes |
| `results/gauge_law.json` | Planck, calibração, β sobrevivendo |

Rode: `python omega_identifiability_law.py` (≈40 s).

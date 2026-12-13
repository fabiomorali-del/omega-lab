# NOTA PARA O CANVAS — descobertas inovadoras (colar como nota no Maestri)

## Título: 10 achados medidos — o que NÃO existe e como provei

---

### 1. QUEBRA: o "teto de r² com ruído" não existe

**A observação que engana.** Com 10% de ruído relativo, tudo satura em
`r2 ≈ 0.80` no Schwarzschild. Parece um limite físico: "acima disso a lei
deixa de ser recuperável". Nenhuma família passa. Quatro níveis testados.

**O teste que derruba.** Medindo o MODELO VERDADEIRO nos mesmos dados:

| dataset | ruído | r² do modelo VERDADEIRO | chi²_red |
|---|---|---|---|
| schwarzschild | 10% | **0.7996** | 1.167 |
| ligo_inspiral | 10% | 0.9719 | 1.167 |
| ising_1d_Z | 10% | 0.9931 | 1.158 |

O r² do modelo **verdadeiro** é 0.7996. Não há teto a quebrar. r² é uma
fração de variância; 10% de ruído relativo *define* essa fração. Quem lê
r² como "descobri ou não" declara fracasso com a lei exata na mão.

**A métrica que não satura.** `chi2_red = mean(((y-pred)/(noise*|y|))²)`.
Se o modelo capturou toda a estrutura, o resíduo É o ruído injetado, e
chi2 ≈ 1. Razão entre ajuste e modelo verdadeiro:

Valores **finais** do chi² do ajuste contra o ruído declarado, todos os
15 casos com ruído:

| dataset | 1% | 5% | 10% |
|---|---|---|---|
| schwarzschild | 1.013 | 1.048 | **1.165** |
| ligo_inspiral | 1.012 | 1.042 | **1.118** |
| casimir | 0.988 | 1.041 | **0.959** |
| ising_1d_Z | 1.041 | 1.002 | **1.125** |
| qho_n2 | 0.925 | 0.971 | **1.189** |

Todos dentro de 0.7–1.5 = SATURATED. O ajuste exaure exatamente a
informação que a lei verdadeira exaure. Com `r²` chegando a 0.80.

**E o chi² denunciou o que o r² escondia**: no meio do caminho o QHO
estava em chi² 3.70 e o Casimir em 5.4 — sobreajuste real, com `r²=0.9999`
parecendo perfeito. Foi o chi² que apontou o estimador errado (OLS em vez
de MLE), e corrigir isso levou o QHO de 3.70 para 0.925.

---

### 2. QUEBRA: 223x mais CPU = 8.9·10¹² x mais erro

O QHO resistia a tudo. A resposta intuitiva: mais orçamento de busca.

| estratégia | tempo | shape_dev |
|---|---|---|
| técnica algébrica (H16) | **8.1 s** | **5.2e-13** |
| PySR confirm (100 iter, 16 pop, 1000 ind) | 1805.3 s | 4.60 |

O confirm não só falhou — produziu o pior impostor de Pareto do projeto:

```
-6·sin(16·sin(20x/61)/3)·sin(305·sin(187·sin(0.16x)/59)/59)/19 + 0.285
```

complexidade 22, erro relativo **113**, com `loss = 2.27e-06` dizendo
"quase perfeito". Dez mil vezes melhor que o screening, e infinitamente
pior como lei.

**Diagnóstico:** o teto não era de recurso, era de REPRESENTAÇÃO. O PySR
tem que construir `x²` dentro e fora de um expoente por mutação cega. Mais
gerações só compram mais liberdade para sobreajustar.

**Sinal de alerta:** quando a loss cai e a generalização piora, o problema
é representação, não orçamento.

---

### 3. TÉCNICA NOVA: SPLIT-LINEAR (H18)

Todas as leis recuperadas têm a mesma anatomia:

```
y = Σ_j c_j · φ_j(x; θ)      θ = poucos parâmetros NÃO-lineares
```

Os `c_j` saem **exatos** de mínimos quadrados. Só `θ` precisa de busca — e
em todos os casos `θ` é **unidimensional**.

| heurística | φ_j | θ |
|---|---|---|
| H4 | x^j | expoente b |
| H16 | x^j·e^(−a x²) | a |
| H17 | 1/x^j, e^(±bx) | b |
| **H18** | todas | qualquer uma |

O PySR falha porque busca `c_j` e `θ` no **mesmo espaço**: paga
complexidade por coeficientes que teriam solução fechada.

**Resultado: 20/20 famílias identificadas** nos 4 níveis de ruído, com θ
convergindo aos valores exatos:

| dataset | família | θ achado | θ verdadeiro |
|---|---|---|---|
| ligo_inspiral | power | **−0.375** | −3/8 |
| casimir | power | **−3.000** | −3 |
| ising_1d_Z | cosh | **1.000** | 1 |
| qho_n2 | poly_gauss | **1.015** | 1 |

---

### 4. QUEBRA: ruído aditivo de escala fixa é fisicamente impossível

O Casimir era o único benchmark com ruído `sigma = level*std(y)`. Com 1%
de ruído, **109 de 300 pontos trocaram de sinal** — energia de Casimir
positiva é impossível.

Causa: `y ∝ d^-3` varia por 3 ordens de grandeza no domínio. `std(y)` é
dominado pelos maiores |y|, então o sigma é enorme comparado aos menores.

Correção: ruído relativo (`sigma = level*|y|` ponto a ponto). Expoente
`−3` ficou estável até 10% de ruído (era `None` em qualquer ruído > 0).

**Regra:** grandeza positiva que varia por mais de ~1 ordem de grandeza
exige ruído relativo. Vale para densidades, energias, taxas.

---

### 5. PADRÃO: três `except` silenciosos custaram mais que qualquer bug

Três vezes nesta sessão uma exceção capturada sem registro descartou
resultados válidos, sem erro nenhum:

1. `latex = sympify_truth(...)` em `try/except: continue` → fronteira
   vazia (`pareto len 0`), sem aviso.
2. `fit_power_law` gravado só em `notes` → lei exata do Casimir
   (`x^-3.000000`, r2_log=1.000000) encontrada e **ignorada**.
3. `cand.loss = NaN` → candidata válida filtrada em silêncio.

Ainda: um `except: return` com `NameError` interno fez `fit_split_linear`
devolver `None` para *todos* os datasets.

**Regra derivada:** todo `except` que não registra em `res.notes` é
suspeito. Silêncio não é robustez.

---

### 6. LENTE: antes de otimizar o buscador, separar busca de representação

Se a família tem forma fechada em parte dos parâmetros, nenhuma quantidade
de CPU compensa não explorar isso — e pior, o buscador genérico usa a
liberdade extra para sobreajustar.

Ordem correta de investigação:
1. O modelo verdadeiro pode fazer melhor? (medir, não supor)
2. A família é linear em alguma parametrização? (→ álgebra exata)
3. O critério de aceitação está ancorado numa grandeza física?
4. Só então: mais orçamento de busca.

---

### 7. QUEBRA: `r2_extrapolation` mede o domínio, não a lei

O filtro exigia `r2_extrapolation > 0.9` — "tem que generalizar fora da
amostra". Parece rigor. É teto falso.

Schwarzschild a 10% de ruído, candidata `sqrt(1.0081 − 2.0147/r)` (a lei,
1% nos coeficientes):

```
r2_train         = 0.818
r2_extrapolation = 0.0017    <- reprovada
chi2_red         = 1.188     (modelo verdadeiro: 1.167)
```

O `0.0017` não é defeito da equação. O conjunto de teste é o **extremo** do
domínio (`r` até 59), onde `sqrt(1−2/r)` é quase tangente a 1 e a variância
do alvo é minúscula — qualquer ruído relativo domina ali, inclusive no
modelo verdadeiro.

**Um benchmark que testa extrapolação e ruído ao mesmo tempo testa duas
coisas e não separa nenhuma.**

---

### 8. QUEBRA: OLS não é MLE quando há zero de alta multiplicidade

O QHO tem `(4x²−2)²`, com raiz dupla em `x = 1/√2`. Ali o erro relativo
explode onde a função é pequena, e mínimos quadrados ordinários **não é o
estimador certo** para ruído relativo.

Medido a 1% de ruído:

```
                     a          c₀        c₂        c₄        chi2_red
OLS (a fixo)      0.999878   0.282382  -1.128379  1.127405     3.713
MLE conjunto      0.999985   0.281999  -1.127965  1.127945     0.937
VERDADE           1.000000   0.282095  -1.128379  1.128379     0.949
```

Um desvio de **0.1% em c₀** custava 73% do chi² — porque o zero duplo
amplifica. Não se conserta com mais iterações de busca: conserta-se usando
o estimador correto (MLE ponderado pelo ruído relativo, refinando `a` e os
coeficientes **juntos**).

**Regra:** quando o modelo tem zero de multiplicidade > 1, o estimador de
mínimos quadrados não é consistente o bastante. O critério de aceitação
precisa ser o mesmo modelo de ruído usado na verificação.

---

### 9. ORDEM DE SELEÇÃO: duas ordenações competindo = a segunda ganha

O chi² colocou a lei exata em primeiro (`cx=9 chi2=1.165`), e o
reordenamento por `SIMPLEST_OK` promoveu `exp(-97/(61r))` (chi2=2.61) para
`best`. A primeira ordenação virava decoração.

**Regra:** um pipeline com dois critérios de ordenação tem que declarar
qual é autoritativo. Com ruído declarado é o chi²; sem ruído, a
complexidade.

---

### 10. NÃO EXISTE: "chi² ≈ 1 significa que descobri a lei"

Esta é a mais importante e a que me custou mais honestidade.

O `chi2_red ≈ 1` foi a métrica que elegi como o teste honesto — não satura,
não depende de escala, não depende do domínio. Tudo verdade. E ela tem um
defeito estrutural que eu não tinha separado: **não testa se a lei está
certa, testa se o resíduo cabe no ruído declarado.**

Medi em 500 leis congeladas. 250 delas estão na biblioteca de famílias;
250 **não estão** (`sin(x)/x`, gaussianas duplas deslocadas, `atan`,
`log(x+c)`, `tanh`, `e^{-0.3x}sin(cx)`):

```
                          resultado
lei na biblioteca
  forma achada correta     98.0%
  família exata (BIC)      67.2%

lei FORA da biblioteca
  devolve algum ajuste     68.0%
  chi2_in SATURATED        22.8%   <- descoberta falsa declarada
  r2 desses falsos         0.9995 – 1.0000
```

`sin(x)/x` no domínio `(0.2, 8)` é reproduzido por `P(x)·e^{-ax²}` com
`r² = 0.9999` e `chi² = 1.01`. Os dois critérios dizem "descobri". A lei
não está na biblioteca.

**Formalizando:** `chi² ≈ 1` é condição **necessária**, nunca suficiente.

## A correção: H20 — medir chi² onde não há dado

Bifurcar o domínio. Ordenar por `x`, ajustar nos primeiros 60%, prever nos
últimos 40% que o ajuste **nunca viu**, e medir chi² só na cauda.

Uma lei verdadeira continua valendo fora da faixa onde foi ajustada. Um
interpolador de catálogo acerta o trecho visto e diverge na cauda.

```
                     chi2_in    chi2_OUT
na biblioteca
  x^-3                 1.14        1.20
  cosh                 0.94        1.35
fora da biblioteca
  atan(1.0x)           2.49      3.2e6
  gaussiana dupla      1.54        61.3
```

**Sete ordens de grandeza de separação, com o mesmo critério chi².** Só
muda onde ele é medido.

### Resultado nos 500 casos

```
falso positivo   22.8%  ->   7.8%   (sobre quem H20 opinou)
                          ->   4.8%   (sobre os 250; H20 calou em 39%)
recall de forma  98.0%  ->  83.6%   (o preço)
```

**O trade-off é real e não é de graça.** H20 troca recall por precisão. E é
a troca certa, porque anunciar uma lei que não existe custa mais que deixar
de anunciar uma que existe — num projeto cujo produto é afirmação de
descoberta.

### A conta de Bayes

```
prevalência de leis "na biblioteca"   P(lei certa | H20 aprovou)
        30%                                    88.2%
        50%                                    94.6%
        70%                                    97.6%
```

O chi²_in sozinho dava **64%** no cenário de 30%. H20 sobe para 88%.

### H21 — o falso positivo residual tinha assinatura única

Dos 12 casos que sobreviveram ao H20, **11 eram `log(x+c)`**. Não era
coincidência: a biblioteca tem potência e exponenciais, **nenhuma
logarítmica**. O ajuste cobre log com potência e a cauda ainda parece
razoável, porque log cresce devagar.

Discriminador: em log-log, `c·x^b` é uma **reta exata** — curvatura zero.
Teste F de reta contra parábola em `(log x, log y)`.

**Dois erros que cometi no caminho, ambos instrutivos:**

**1. Limiar fixo.** Usei `F < 4`, pegava 11/12, parecia ótimo — e vetava
`x²` legítima com F = 4,31. Varrendo 120 potências puras, o F máximo foi
**8,26**: sob H₀ o teste segue `chi²₁`, que não tem limite superior. E há
sobreposição real (`log(x+1.436)` deu F = 2,52, menor que potências que
deram 8,26). **O teste não separa perfeitamente e nenhum limiar vai
separar** — corrigi para decisão por p-valor (`alpha = 1e-3`): 0 falsos
vetos em 140 potências, 10/12 pegos.

**2. Escopo.** Liguei o H21 globalmente e o recall **desabou de 83,6% para
27,6%**. Não era trade-off, era bug: o H21 só pode vetar quando o ajuste
*escolheu* a família `power`. Aplicado a todos, ele vetava `cosh`,
`poly_gauss` e `inv_poly` — que não são potências por construção.

### H22 — a resposta certa era representar, não vetar

O H21 vetava log. Era remendo. A biblioteca simplesmente **não tinha
família logarítmica** — o certo é saber representar:

```
log_shift:  y = c0 + c1·log(x + d)
```

Linear em `(c0, c1)` para `d` fixo — só o parâmetro não-linear precisa de
busca 1D, mesma arquitetura da H16/H18.

**Outro erro que quase repeti:** vi `d = 3.757` contra verdade 4.0, pensei
"viés de 6%", apliquei ponderação pelo ruído (lição da H19e) — e **não
mudou nada**. Medi 40 seeds:

```
c=0.5  media 0.5003  erro-padrão 0.0007   +0.4σ
c=1.5  media 1.5060  erro-padrão 0.0043   +1.4σ
c=4.0  media 4.0443  erro-padrão 0.0371   +1.2σ
c=8.0  media 8.2817  erro-padrão 0.2246   +1.3σ
```

**Nenhum viés — é variância**, com causa identificável: a curvatura
relativa de `log(x+d)` no domínio. `c=0.5` → 0,783; `c=8.0` → 0,027. Quando
`c` é grande comparado ao domínio, `log(x+c)` é quase reta e `d` deixa de
ser identificável. Não é defeito do estimador — **é o dado não contendo a
informação**.

### NOTA POSTERIOR (ver docs/21)

As quatro linhas abaixo foram medidas em rodadas **diferentes**, com
bibliotecas e pools **diferentes** — o que o próprio texto abaixo reconhece
ao avisar que o pool B foi redefinido. A consequência, medida depois: os
números **não são comparáveis entre si** como se cada linha mudasse só o
gate. Em particular, o H21 é específico para a família `power` e não é um
gate reutilizável: numa rodada com casos congelados ele moveu 17,9% → 17,9%
(zero), porque o resíduo atual não passa por `power`. O H20 é o que carrega o
ganho (82,1% → 17,9%).

### Placar final honesto

Cuidado metodológico: `log(x+c)` estava no pool B. Ao entrar na biblioteca,
migrou para o pool A e o pool B foi redefinido **sem** log — senão o falso
positivo cairia por construção.

```
                           recall   família   falso positivo
chi2_in                     98.0%      —            22.8%
só H20                      83.6%    67.2%           7.8%
+H21 (vetar log)            81.6%    67.2%           2.4%
+H22 (representar log)      87.6%    76.4%           2.0%   <- melhor nos 3
```

**A representação vence o veto nas três métricas.** Adicionar uma família
custa busca (tempo) e devolve recall, acurácia de família e seletividade
juntos. Vetar era remendo.

E os 250 casos de log, diretamente: **250/250** escolhem a família certa,
**248/250** são descoberta correta. O que era 100% falso positivo virou
99,2% de descoberta legítima.

De 22,8% para 2,0% de falso positivo **com o recall subindo** de 83,6%
para 87,6%.

### Assinatura que vale registrar

O F de potência pura é **idêntico para todo expoente e coeficiente**
(mediana 0,49 em `x⁻³`, `x²`, `x^-0.375`, `x^1.5`, `x⁴`). Não é bug: se
`y = c·x^b` então `log y = log c + b·log x`, linear por construção — o log
remove expoente e coeficiente exatamente.

### Achado separado: a família não é identificável

BIC escolhe a família errada em **1/3** dos casos, mas a forma sai certa em
98%. Famílias diferentes se aproximam bem no domínio amostrado. **O rótulo
"família" não é identificável a partir dos dados nessa resolução** — vale
mais reportar a forma.

---

### Placar final medido

```
dataset           0%     1%     5%    10%
schwarzschild    EXACT  SHAPE  SHAPE  SHAPE
ligo_inspiral    EXACT  SHAPE  SHAPE  SHAPE
casimir          EXACT  SHAPE  SHAPE  SHAPE
ising_1d_Z       EXACT  SHAPE  SHAPE  SHAPE
qho_n2           EXACT  SHAPE  SHAPE  SHAPE
```

**20/20.** Cinco `CONSTANT_EXACT` com ruído zero e quinze `SHAPE_ONLY`
com chi² SATURATED. Auditoria: nenhum recuperado com chi² > 2, nenhum
não-recuperado com chi² < 1.5.

Nenhuma equação nova foi encontrada para chegar de 16/20 a 20/20 — só
critérios errados foram removidos.

**Mas o 20/20 era incompleto**: media recall sem reportar precisão. O
número honesto, medido em 500 leis congeladas, é:

```
recall de forma        98%    leis que ESTAO na biblioteca
falso positivo        4.8%    leis que NAO estao, declaradas descobertas
familia identificavel  67%    BIC erra 1/3
```

Uma métrica de acerto sem a de erro não é resultado, é propaganda.

**O que continua honesto:** nada disto é descoberta (5 benchmarks com
verdade conhecida, ADR-7); a curva é de uma seed, sem intervalo de
confiança; e a taxa em corpus congelado N=500 segue não medida.

Repo: https://github.com/fabiomorali-del/omega-lab
Docs: docs/11 (H1–H19), docs/12 (quebra de tetos), docs/13 (esta nota)
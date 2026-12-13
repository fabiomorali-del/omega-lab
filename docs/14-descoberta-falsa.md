# 14 — A descoberta falsa: 22,8% medidas

O placar 20/20 tem um ponto cego que eu vinha declarando como "não medido"
sem medir. Medi. O número é ruim e muda o que o projeto pode afirmar.

## O que foi medido

500 leis congeladas (seed `20261213`), ruído 1%, 200 pontos, duas populações:

- **Pool A (250 leis)** — a lei verdadeira **está** na biblioteca de famílias
  (H4 power, H16 poly×gauss, H17 inv_poly, cosh).
- **Pool B (250 leis)** — a lei verdadeira **não está**: `sin(x)/x`,
  gaussianas duplas deslocadas, `atan`, `log(x+c)`, `tanh`,
  `cos(cx)/(1+x²)`, `e^{-0.3x}sin(cx)`, `c·sin(3x)+x³/4`.

Duas perguntas diferentes:

```
recall          = P(acha | lei ESTA na biblioteca)
false_explain   = P(devolve ajuste | lei NAO esta)
false_discovery = P(chi2 diz SATURATED | lei NAO esta)   <- a perigosa
```

## Os números

```
POOL A  n=250
  recall de FORMA        98.0%
  familia exata (BIC)    67.2%
  fit devolvido         100.0%

POOL B  n=250
  devolve ajuste         68.0%
  chi2 SATURATED         22.8%   <- DESCOBERTA FALSA DECLARADA
```

Os falsos explicar não são ajustes ruins: `r²` entre **0.9995 e 1.0000**.

## Por que isso derruba o que eu vinha afirmando

O `chi2_red ≈ 1` foi a métrica que elegi como "o teste honesto, independe de
`r²`, independe do domínio". Ele tem uma virtude real — não satura. E um
defeito estrutural que eu não tinha separado: **ele não testa se a lei está
certa, testa se o resíduo cabe no ruído declarado.**

E cabe. Sempre cabe, se o modelo tiver parâmetros suficientes. `sin(x)/x` no
domínio `(0.2, 8)` é reproduzido por `P(x)·e^{-ax²}` com `r²=0.9999` e
`chi2 ≈ 1`. O chi² está medindo corretamente uma coisa errada.

**Formalizando:** `chi2 ≈ 1` é condição **necessária** para "a lei foi
descoberta", nunca suficiente. Ela responde "o ajuste exauriu a informação
disponível?", não "esta é a lei?".

## O que sobrevive

O recall. Quando a lei está na biblioteca, a forma é achada em **98%** dos
casos — e isso é com 250 leis geradas por amostragem de parâmetros, não 5
escolhidas à mão. O 20/20 não era mentira sobre o pool A; era mentira sobre
o que o pool A significa.

Também sobrevive a distinção de família: 67,2% de acerto na família exata
com 98% de forma certa significa que **BIC escolhe a família errada em 1/3
dos casos** e a forma ainda sai certa — porque famílias diferentes se
aproximam bem no domínio amostrado. Isso é um alerta separado: o rótulo
"família" não é identificável a partir dos dados nessa resolução.

## A correção: H20 — chi² em extrapolação disjunta

Nenhum critério que olhe só o resíduo no domínio de ajuste pode distinguir
"lei certa" de "lei errada que ajusta". Precisa-se de previsão onde não há
dado vizinho.

**H20 bifurca o domínio**: ordena por `x`, ajusta nos primeiros 60%, prevê
nos últimos 40% (que o ajuste nunca viu) e mede chi² **só na cauda**.

Medição piloto, 1 lei de cada tipo, 1% de ruído:

```
                      chi2_in    chi2_OUT
na biblioteca
  x^-3                  1.14        1.20
  cosh                  0.94        1.35
fora da biblioteca
  atan(1.0x)            2.49      3.2e6
  gaussiana dupla       1.54        61.3
```

Sete ordens de grandeza de separação, com o **mesmo** critério chi². O que
muda é onde ele é medido.

### Resultado medido nos mesmos 500 casos

```
POOL A  lei ESTA na biblioteca      n=250
  recall de forma        98.0%
  familia exata (BIC)    67.2%
  H20 recall             83.6%   (H20 opinou em 244/250)

POOL B  lei FORA da biblioteca      n=250
  devolve ajuste         68.0%
  chi2_in SATURATED      22.8%   <- ANTES
  H20 falso               7.8%   <- DEPOIS (sobre quem H20 opinou)
  H20 falso (honesto)     4.8%   <- sobre os 250 (H20 calou em 39%)

REDUCAO: 22.8% -> 7.8%  (ou 4.8% contando os silencios)
```

**O trade-off é real e não é de graça:** o recall cai de 98% para 83,6%.
H20 troca recall por precisão. E essa troca é a certa — porque o custo de
um falso positivo (anunciar uma lei que não existe) é maior que o de um
falso negativo (deixar de anunciar uma lei que existe) num projeto cujo
produto é afirmação de descoberta.

### A conta de Bayes

Com recall 83,6% e falso positivo 4,8%, a fração de acertos entre os
aprovados depende da **prevalência** de leis "na biblioteca" no corpus real
— que não sei:

```
prevalencia 30%  ->  P(lei certa | H20 aprovou) = 88.2%
prevalencia 50%  ->                               94.6%
prevalencia 70%  ->                               97.6%
```

Comparado ao chi²_in sozinho (22,8% de falso positivo), a mesma conta dava
**64%** com prevalência 30%. H20 sobe para 88% no mesmo cenário.

### Por que funciona (e por que é honesto)

Uma lei verdadeira continua valendo fora da faixa onde foi ajustada. Um
interpolador de catálogo, não: ele acerta o trecho visto e diverge na cauda.
O `atan` ajustado por `poly_decay` dá `chi2_in = 2.49` (já não é ótimo) e
`chi2_out = 3.2e6` — o ajuste explode onde não foi ensinado.

### O que H20 NÃO resolve

- Se `fit_split_linear` devolve `None` na cabeça, H20 devolve `inf` e conta
  como reprovado. Isso é conservador: **reprovar não é descobrir**. Um método
  que não ajusta nem a cabeça não pode reivindicar nada, mas também não pode
  ser distinguido de uma lei verdadeira que ele não sabe expressar. Isso vira
  **falso negativo**, não falso positivo — o erro mais seguro.
- A cauda precisa de pontos. Com menos de 15 na cauda, H20 não opina
  (`frac_test=0`) e o veredito cai para o critério de domínio.

## Reportar `false_discovery_rate` junto com o placar

Um recall de 98%
   com 22,8% de falso positivo não é "98% de descoberta". Pelo teorema de
   Bayes, se a prevalência de leis "na biblioteca" num corpus real for 30%,
   a fração de acertos entre os "SATURATED" é `0.98·0.3 / (0.98·0.3 +
   0.228·0.7) ≈ 64%` — isto é, **um em cada três anúncios de descoberta
   estaria errado** mesmo com o recall alto.

## H21 — o falso positivo residual tem assinatura única

Dos 12 casos que sobreviveram ao H20, **11 eram `log(x+c)`**. Não é
coincidência: `fit_split_linear` tem famílias de potência e exponenciais,
**nenhuma logarítmica**. Então ele ajusta log com potência, acerta o trecho
visto, e como log cresce devagar a cauda também parece razoável.

O discriminador está na forma: em log-log, `c·x^b` é uma **reta exata**.
Qualquer outra lei tem curvatura. Teste F comparando reta contra parábola
em `(log x, log y)`.

### O erro que cometi e como descobri

Primeiro implementei com limiar fixo `F < 4` (a mesma convenção do
`_prune_f_test`). Pegava 11/12. Parecia ótimo.

**Vetava `x^2` legítima com F = 4,31.** Varrindo 20 seeds × 6 expoentes
(120 potências puras), o F máximo foi **8,26**. Sob H₀ o teste F segue
`chi²₁`, que **não tem limite superior** — qualquer corte fixo tem taxa de
falso veto. E há sobreposição real: `log(x+1.436)` deu F = 2,52, *menor*
que potências puras que deram 8,26.

Ou seja: o teste **não separa perfeitamente**, e nenhum ajuste de limiar
vai separar. O que dá para fazer é controlar o erro que importa — decidir
por **p-valor**, não por magnitude.

### A correção

`alpha = 1e-3`: aceita como potência a menos que a curvatura seja
significativa a 0,1%.

```
potencias puras (140 casos)   0 falsos vetos   (0.0%)
sobreviventes do H20          10/12 pegos
```

### Segundo erro, mais grave: escopo

Liguei o H21 globalmente e o recall **desabou de 83,6% para 27,6%**.

```
              recall   falso positivo
só H20         83.6%        7.8%
H20 + H21      27.6%        0.8%    <- escopo errado
```

Não era trade-off, era bug de escopo: o H21 só pode vetar quando o ajuste
**escolheu a família `power`**. Aplicado a todos, ele vetava `cosh`,
`poly_gauss` e `inv_poly` — que não são potências por construção, então
vetavam a si mesmas.

Corrigido:

```
              recall   falso positivo
só H20         83.6%        7.8%
H20 + H21      81.6%        2.4%    <- FINAL
```

**Custa 2 pontos de recall e corta o falso positivo em 3×.** Esse é um
trade-off real, ao contrário do anterior.

### Placar final honesto

```
criterio         falso positivo    recall      P(certa|aprovou) @30% prev.
chi2_in               22.8%        98.0%              64.1%
+H20                   7.8%        83.6%              88.2%
+H20+H21               2.4%        81.6%              93.6%
```

Os 2 que escapam (`log(x+1.338)` p=0.0056 e `log(x+1.436)` p=0.11) têm
curvatura genuinely fraca no domínio amostrado. **São irredutíveis com este
teste** — e é o H20 quem tem que pegá-los (seus `chi2_out` são 4,2 e 2,2,
já perto do limiar).

### Assinatura notável

O F de potência pura é **idêntico para todo expoente e coeficiente**
(0,49 de mediana em `x^-3`, `x^2`, `x^-0.375`, `x^1.5`, `x^4`). Não é bug:
se `y = c·x^b` então `log y = log c + b·log x`, linear em `log x` por
construção. O log remove expoente e coeficiente exatamente.

## H22 — a resposta correta era representar, não vetar

O H21 mostrou que 11 dos 12 falsos positivos eram `log(x+c)` — e a resposta
que dei foi **vetar**. Era o paliativo. A biblioteca simplesmente não tinha
família logarítmica; o certo é saber representar.

### A família que faltava

```
log_shift:  y = c0 + c1·log(x + d)
```

Linear em `(c0, c1)` para `d` fixo — mesma arquitetura da H16/H18: só o
parâmetro não-linear (`d`) precisa de busca 1D; os lineares saem exatos.

Medido, 1% de ruído:

```
entrada      d_est    c0      c1     chi2
log(x+0.5)   0.487   0.013   0.992   0.967
log(x+1.0)   0.984   0.014   0.993   0.931
log(x+1.8)   1.744   0.038   0.983   0.932
log(x+4.0)   3.757   0.116   0.958   0.933
```

### O erro que quase cometi de novo

Vi `d=3.757` contra verdade 4.0 e pensei "viés de 6%". Apliquei ponderação
pelo ruído relativo (a lição da H19e). **Não mudou nada** — média 4.123 vs
4.135, desvio 0.259 vs 0.257.

Aí medi direito: 40 seeds.

```
c=0.5  media 0.5003  desvio 0.0045  erro-padrao 0.0007   +0.4σ
c=1.5  media 1.5060  desvio 0.0274  erro-padrao 0.0043   +1.4σ
c=4.0  media 4.0443  desvio 0.2346  erro-padrao 0.0371   +1.2σ
c=8.0  media 8.2817  desvio 1.4203  erro-padrao 0.2246   +1.3σ
```

**Nenhum viés significativo — é variância.** E a variância tem causa
identificável: a curvatura relativa de `log(x+d)` no domínio `(0.2, 6)`.

```
c=0.5  max|f''|/range(f) = 0.783   <- d identificavel
c=1.5                     = 0.218
c=4.0                     = 0.064
c=8.0                     = 0.027   <- quase reta: d mal condicionado
```

Quando `c` é grande comparado ao domínio, `log(x+c)` é praticamente linear
e o deslocamento deixa de ser identificável. **Isso não é defeito do
estimador, é o dado não contendo a informação.** Reportar `d` nesse regime
como se fosse preciso seria o erro.

### Placar reconstruído

Cuidado metodológico: `log(x+c)` estava no pool B. Ao adicioná-la à
biblioteca, seus casos migraram para o pool A — e o pool B foi redefinido
**sem** log. Sem isso o falso positivo cairia por construção, não por mérito.

```
                           recall   família   falso positivo
só H20                      83.6%     67.2%         7.8%
+H21 (vetar log)            81.6%     67.2%         2.4%
+H22 (representar log)      87.6%     76.4%         2.0%   <- melhor nos 3
```

**A representação vence o veto em todas as três métricas.** Adicionar uma
família custa busca (tempo) e devolve recall, acurácia de família e
seletividade ao mesmo tempo. Vetar era remendo.

E os 250 casos de log, diretamente:

```
família log_shift escolhida   250/250   (100%)
descoberta correta (H20+H22)  248/250   (99.2%)
```

O que era 100% falso positivo virou 99,2% de descoberta legítima.

## H23 — sigmoides, e o custo escondido no otimizador

Mesmo raciocínio do H22 aplicado a `atan` e `tanh`: em vez de vetar, dar
suporte. Família `y = c0 + c1·f(b·(x−x0))` com `f ∈ {tanh, atan}`.

### Por que as duas juntas

Medi o risco antes: uma família `tanh` sozinha ajusta `atan(1.5x)` com
desvio de **2,1% da amplitude** — indistinguível com 1% de ruído. Adicionar
só `tanh` trocaria um falso negativo por um falso positivo. Com as duas, a
curvatura em log-log as separa.

### Três otimizadores, dois falharam

Este foi o custo real do H23, e não aparece em nenhuma métrica:

```
grade 60x21                     res = 0.0223   (ótimo real = 0.0121)
grade + alternância por eixo    res = 0.0225   (trava no mesmo vale)
grade + alternância 40x13       res = 0.0225
least_squares conjunto (4 params)  correto
```

`b` e `x0` são **fortemente correlacionados** — a mesma curva se obtém com
`b` maior e `x0` deslocado. Coordenada alternada não sai do vale porque
mover um eixo sozinho piora o resíduo. Otimização conjunta anda na
diagonal e resolve.

Antes de achar isso eu quase concluí "a família sigmoide não funciona" —
com chi² 2,5 a 5,6 e o BIC escolhendo `poly_decay`. **O modelo estava
certo; o otimizador é que não achava o ótimo.**

Depois do `least_squares` conjunto, 5 seeds × 4 leis:

```
tanh(1.5x)  tanh tanh tanh tanh tanh   chi2 = 1.03 0.79 1.11 0.93 1.02
atan(1.5x)  atan atan atan atan atan   chi2 = 1.03 0.79 1.11 0.93 1.02
tanh(0.8x)  tanh×5                     chi2 = 1.02 0.80 1.11 0.93 1.02
atan(0.6x)  atan×5                     chi2 = 1.02 0.80 1.11 0.93 1.02
```

20/20 família correta, chi² todos em SATURATED.

## O que não foi medido

- Taxa com ruído 0%, 5%, 10% (só 1% aqui).
- Sensibilidade ao domínio: `sin(x)/x` em `(0.2, 8)` é fácil; em `(0.2, 40)`
  provavelmente não.
- Se o H20 aguenta corpus maior ou outra seed (só seed `20261213`).
- Os 12 falsos remanescentes: quais leis, e se têm assinatura comum.

## Fecho

O projeto afirmava "20/20 descobertas". O número correto é:

```
recall de forma        98%    (leis que estao na biblioteca)
falso positivo         4.8%   (leis que NAO estao, declaradas descobertas)
familia identificavel  67%    (BIC erra 1/3 -- rotulo nao e confiavel)
```

O 20/20 não era falso, era **incompleto**: media recall sem reportar
precisão. Uma métrica de acerto sem a de erro não é resultado, é propaganda.

Repo: https://github.com/fabiomorali-del/omega-lab
Script: `omega_false_discovery.py`, resultado: `results/pysr_false_discovery.json`
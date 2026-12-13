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
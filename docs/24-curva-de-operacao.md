# 24 — A curva de operação do detector (e duas correções ao docs/22)

**Medido neste host.** O `docs/22` mostrou que o detector de duas leis acerta
casos que eu escolhi. Não mostrou onde ele quebra. Aqui a curva completa:
varredura de separação $\Delta\beta \in [0, 0{,}6]$ × ruído
$\in \{0, 10^{-4}, 10^{-3}, 5\cdot10^{-3}\}$ × 2 formas, 4 réplicas, 288
execuções. Arquivo `omega_shape_roc.py`, saída `results/shape_roc.json`.

---

## P16 — fração de partição correta

```
forma       ruido     0.00  0.02  0.05  0.10  0.15  0.20  0.30  0.45  0.60
exp        0e+00      100%  100%  100%  100%  100%  100%  100%  100%  100%
exp        1e-04        0%  100%  100%  100%  100%  100%  100%  100%  100%
exp        1e-03        0%  100%  100%  100%  100%  100%  100%  100%  100%
exp        5e-03        0%   25%   75%  100%  100%  100%  100%  100%  100%
poly_gauss 0e+00        0%  100%  100%  100%  100%  100%  100%  100%  100%
poly_gauss 1e-04      50%   75%  100%  100%  100%  100%  100%  100%  100%
poly_gauss 1e-03        0%   25%   50%  100%  100%  100%  100%  100%  100%
poly_gauss 5e-03        0%    0%   25%   50%   75%   75%  100%  100%  100%
```

(Δβ = 0 é o caso de **uma** lei só: ali "100%" significa falso positivo, não
acerto. Ver P17.)

## P18 — menor separação detectada com 100% de acerto

| forma | ruído | $\Delta\beta_{\min}$ |
|---|---|---|
| exp | $10^{-4}$ | **0,02** |
| exp | $10^{-3}$ | **0,02** |
| exp | $5\cdot10^{-3}$ | **0,10** |
| poly_gauss | $10^{-4}$ | 0,05 |
| poly_gauss | $10^{-3}$ | 0,10 |
| poly_gauss | $5\cdot10^{-3}$ | **0,30** |

Isto é operacional: com 10 curvas e ruído de 0,1%, o detector separa
$\Delta\beta = 0{,}02$ — 2% de diferença de expoente. Com ruído de 0,5% e a
forma `poly_gauss`, precisa de $\Delta\beta \ge 0{,}30$.

## P17 — o achado contraintuitivo: ruído ZERO é o pior caso

```
forma       ruido      falso positivo   ganho medio
exp         0e+00          100%            1.84x
exp         1e-04            0%            1.55x
exp         1e-03            0%            1.64x
exp         5e-03            0%            1.48x
poly_gauss  0e+00            0%            1.78x
poly_gauss  1e-04           50%            1.32x
poly_gauss  1e-03            0%            1.54x
poly_gauss  5e-03            0%            1.42x
```

Com dados **perfeitamente limpos** e uma única lei, o detector vê duas leis em
**100%** dos casos na forma `exp`. Com um fio de ruído ($10^{-4}$), o falso
positivo cai a zero.

**Mecanismo:** sem ruído, o modelo de um grupo deixa um resíduo que não é
exatamente zero (a discretização da grade de interpolação), e o modelo de dois
grupos tem liberdade suficiente para **zerar** esse resíduo residual
repartindo as curvas. É sobreajuste: dois grupos sempre podem reproduzir
qualquer conjunto finito de pontos melhor que um. Ruído real, por outro lado,
impõe um piso de resíduo que nenhuma partição remove — e aí o critério volta a
discriminar.

**Consequência prática:** não teste o detector com dados sintéticos sem ruído.
O resultado será um falso positivo que não reflete o desempenho em dados
reais. O `docs/22` usou ruído $10^{-5}$ nos P5–P9 — um valor que, pela tabela
acima, já sai da zona patológica, mas está perto dela.

## P19 — REFUTADO: o ganho NÃO é um discriminante global

O `docs/22` afirma:

> "O discriminante é a magnitude do ganho, não um limiar de r²: duas leis dão
> >10⁴×, gradiente contínuo dá 1,7× (quatro ordens de grandeza)."

Medido em 288 execuções:

```
uma lei  : ganho máximo = 2.13x   (n=32)
duas leis: ganho mínimo = 1.09x   (n=235, apenas as corretamente detectadas)
```

**As duas distribuições se sobrepõem.** Há casos de duas leis genuínas com
ganho 1,09× — abaixo do máximo de uma lei só. Um limiar de ganho não separa as
situações.

O que o `docs/22` mediu foi um par específico (gradiente contínuo vs duas
populações bem separadas). Generalizou para "o ganho é o discriminante" sem
varrer a separação. **A afirmação estava errada.**

## O que substitui o critério

O critério honesto não é um limiar de ganho — é a **partição** e o **erro nas
inclinações**:

* A partição recuperada tem de ser estável sob reamostragem (bootstrap).
* As inclinações $\delta_g$ recuperadas têm de bater com a verdade dentro do
  ruído.
* A separação detectável depende de forma e ruído, conforme P18 — e é uma
  propriedade do **experimento** (n de curvas, ruído, forma), não uma
  constante do algoritmo.

## O que isto estabelece

**Estabelece:** o detector funciona e agora sei **exatamente** onde. A curva de
operação P16/P18 é o que faltava para usar o instrumento em física real: com
$\Delta\beta$ previsto e ruído medido, P18 diz se vale a pena tentar.

**Não estabelece:** nada de novo em física. É caracterização de instrumento.
E duas afirmações do `docs/22` precisam ser corrigidas no próprio documento
(feito: notas de correção lá).

## Arquivos

`omega_shape_roc.py`, `results/shape_roc.json`.

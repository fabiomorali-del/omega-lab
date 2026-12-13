# 21 — O A/B que eu tentei fazer era inviável (e o que sobrou dele)

Este documento registra uma tentativa de auditoria que **não fechou**, e o
resultado parcial que ela produziu. Fica registrado porque o experimento que
falhou ensina mais sobre o `docs/13` que o número que sobreviveu.

## O motivo da auditoria

O placar do `docs/13` compara quatro linhas:

```
                           recall   família   falso positivo
chi2_in                     98.0%      —            22.8%
só H20                      83.6%    67.2%           7.8%
+H21 (vetar log)            81.6%    67.2%           2.4%
+H22 (representar log)      87.6%    76.4%           2.0%
```

Essas linhas **não foram medidas nos mesmos dados**. Entre uma linha e outra
a biblioteca mudou (`log_shift` entrou no H22) e o pool B foi redefinido sem
`log` — o próprio doc avisa disso e faz certo em compensar. Mas há um
problema maior.

## O defeito que achei no meu próprio código

Enquanto auditava, um commit meu (`b85ba57`) levou junto mudanças que já
estavam na árvore: `tanh` e `atan` migraram do **pool B** para a
**biblioteca** (é o H23). Consequência: o pool B de hoje não contém mais
`atan`/`tanh`, e o pool "histórico" reconstruído contém leis que **hoje são
representáveis**.

Isso torna o A/B honesto **impossível** sem reconstruir a biblioteca
histórica inteira:

* rodar o pool histórico contra a biblioteca de hoje marca `atan`/`tanh` como
  falso positivo, quando na verdade são **acerto** — o gate não errou, a
  biblioteca melhorou;
* rodar o pool atual contra a biblioteca atual mede outra pergunta ("como
  estamos hoje"), não a comparação do doc.

Tentei as duas. A primeira deu 88,7% de "falso positivo" no `chi2_in`,
dominado por `atan` (21) + `tanh` (26) + `sin` (9) — número **sem
significado**, porque duas dessas três famílias são representáveis hoje. Foi
código rodando corretamente sobre uma pergunta mal formulada.

### Registro exato do que rodou e do que não rodou

```
$ timeout 900 python omega_frozen_ab.py
...
pool = antes  (in=250, out=115)
  chi2_in   98.0%   88.7%
  H20       82.8%   48.7%
  H20+H21   82.8%   48.7%
  falsos remanescentes por lei: {'sin': 9, 'atan': 21, 'tanh': 26}
EXIT=124
```

`EXIT=124` é o `timeout` matando o processo. **O `pool=atual` nunca rodou** —
o script gasta ~900 s só gerando e ajustando 250+250 casos no pool histórico.
Não há resultado do pool atual nessa execução, e o 88,7% acima **não deve ser
usado**: 47 dos 56 "falsos positivos" são `atan` e `tanh`, que hoje estão na
biblioteca. Está registrado aqui para que ninguém cite esse número.

O que sobreviveu veio de uma execução separada e menor (n=120/39, pool
atual), abaixo.

## O resultado que sobreviveu

Rodando os gates **sobre os mesmos casos congelados** (mesmos `x`, mesmos
`y`, mesmo ajuste, só a regra de decisão varia) no pool atual, n=120/39:

```
gate             recall   falso positivo
chi2_in           96,7%         82,1%
H20               84,2%         17,9%
H20+H21           84,2%         17,9%
falsos remanescentes por lei: {'sin': 7}
```

Duas leituras, e uma delas contradiz o doc:

1. **H20 carrega todo o trabalho.** 82,1% → 17,9% de falso positivo, ao custo
   de 12,5 pontos de recall. Isso confirma qualitativamente o `docs/13`.

2. **O H21 não fez nada** (84,2% → 84,2%, 17,9% → 17,9%). No `docs/13` o H21
   levava 7,8% → 2,4%. Aqui, zero. A explicação está nos falsos
   remanescentes: todos são `sin`, nenhum é potência — e o H21 só veta quando
   o ajuste escolheu a família `power`. **O H21 é inócuo fora da família
   `power`**, e o falso positivo residual atual não passa por lá.

Isso não invalida o `docs/13` (lá o resíduo era `log`, que o H21 pegava), mas
**generaliza mal**: o H21 não é um gate genérico, é um remédio específico para
um sintoma específico. O doc já diz isso em parte ("o H21 só pode vetar quando
o ajuste escolheu a família power") — mas o placar dá a impressão de um gate
reutilizável. Não é.

## O que ficou não medido, e por quê

* A comparação "antes vs depois" do H22/H23 no mesmo conjunto de casos.
  Inviável: exige a biblioteca histórica.
* O falso positivo do pool atual com n=250. Rodei 120 e o processo estourou
  os 900 s; o número é estável o suficiente para a conclusão acima (17,9%),
  mas não para casas decimais.
* Se o `chi2_in` de 82,1% é pior que os 22,8% do doc por mudança de poоl. É
  provável que sim — o pool atual tem `poly_cos` e `damped_osc`, que são
  oscilatórios, e nenhuma família da biblioteca faz oscilação amortecida.
  Mas **não medi** essa decomposição.

## A lição

`docs/18`, R7 está sobre espectros. Esta é outra:

**R8 — Um gate só pode ser avaliado contra um conjunto de casos congelado e
uma biblioteca congelada. Se a biblioteca muda entre as rodadas, o número
medido não é do gate, é da diferença entre as bibliotecas.** Foi por isso que
88,7% apareceu: não é falso positivo, é confusão entre "não sei representar"
e "não deveria representar".

O placar do `docs/13` merece uma nota dizendo isso. Vou adicioná-la, sem
reescrever os números históricos — eles foram medidos, só não são comparáveis
da forma como estão tabelados.

Arquivo: `omega_frozen_ab.py`, `/tmp/ab_atual.json`, `/tmp/ab.log`.
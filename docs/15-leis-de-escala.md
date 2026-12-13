# 15 — H24: descobrir leis de escala sem saber a forma da lei

Até aqui a máquina só sabia ajustar `y = f(x)` escolhendo de uma biblioteca
de 9 famílias. Isso tem um teto embutido: **só descobre o que já sabe
representar.** O H22 mostrou que o conserto é adicionar família; o H23
mostrou que o conserto tem custo (otimizador).

O H24 ataca um tipo de lei que não é `y = f(x)` de jeito nenhum: **leis de
escala.**

## O que é uma lei de escala

Muitas leis da natureza não dizem "y vale isto em x". Dizem que uma
combinação de `y` e `x` depende só de uma combinação de `x` e de um
parâmetro:

```
y / x^α  =  g( x / T^β )
```

Uma família de curvas — uma por temperatura `T` — colapsa numa **curva
mestra única** quando plotada em `(x/T^β, y/x^α)`. É o conteúdo de:

- lei de Wien (deslocamento do pico do corpo negro)
- função de Planck (espectro universal)
- Buckingham-Π (grupos adimensionais)
- grupo de renormalização (universalidade perto de pontos críticos)

Esses resultados levaram décadas de física teórica. A pergunta do H24: **os
expoentes `(α, β)` podem ser descobertos dos dados brutos, sem ninguém dizer
a forma da lei?**

## Três métricas erradas antes da certa

Esta é a parte que importa mais que o resultado.

**v1 — variância de todos os pontos por faixa de `u`.** Planck sem ruído
deveria dar colapso exato em `(3,1)`. Deu **0,655**. E o mínimo caía em
`α = 2,85` — um "resultado" plausível que parecia descoberta e era artefato.
Erro: dentro da faixa, os pontos carregam a *inclinação* da função, que é da
lei e não da discordância entre curvas.

**v2 — média por curva, depois variância entre curvas.** Caiu para 7,2e-3.
Melhor, ainda errado: cada curva amostra `u = ν/T^β` numa **malha própria**
(`ν` fixo, `T` diferente), então as médias são tomadas em `u` deslocados. O
deslocamento vezes a inclinação vira resíduo sistemático — e desloca o
mínimo para `α = 2,91`.

**v3 — interpolar cada curva na mesma grade de `log u`, depois medir a
variância ponto a ponto.**

```
Planck sem ruído:
  (α=3,   β=1)      r = 2.1e-09     <- exato, como tem de ser
  (α=2.914, β=1.017) r = 2.1e-03
  (α=2.5, β=1)      r = 8.1e-02
```

Colapso significa literalmente "as curvas ficam uma sobre a outra" — e isso
só se mede no mesmo eixo. Duas métricas erradas produziram um número que
parecia físico.

## O quarto erro: o otimizador

Com a métrica certa, a busca ainda devolvia `α = 2,8475` (erro 5,1%). Mesma
sintoma do H23: `α` e `β` são **correlacionados**, então refino em 3×3 a
partir de uma grade grossa não sai do vale.

```
grade 60x60 + refino 3x3           -> α = 2.8475  (erro 5.1%)
mesma coisa, 6 níveis de refino    -> α = 2.8475  (não melhora)
grade fina 0.005 (só diagnóstico)  -> α = 3.0000  (exato)
Nelder-Mead com grade como semente -> α = 2.9988  (erro 0.04%)
```

**É o segundo caso do mesmo bug nesta sessão** (o primeiro foi `tanh`/`x0`
no H23). Parâmetros correlacionados exigem método que ande na diagonal —
Nelder-Mead, não coordenada alternada.

## Resultado — leis reais

| lei | α descoberto | β descoberto | teoria | erro |
|---|---|---|---|---|
| Planck `B_ν` | 2,9988 | 1,0002 | (3, 1) | 0,04% / 0,02% |
| Planck `B_λ` | −5,0025 | −0,9995 | (−5, −1) | 0,05% / 0,05% |

Duas leis de escala independentes, descobertas sem que o algoritmo recebesse
a forma. Constante de Wien medida no pico do espectro: **5,7827e10 Hz/K**
contra 5,8789e10 — erro 1,6%, que é a resolução da malha de 400 pontos.

## Controles negativos (sem eles nada disso vale)

Um ajuste sempre acha algum `(α,β)` que melhora. O que dá direito de falar
é a comparação com dados que **sabidamente não têm lei de escala**:

```
                                          colapso    separação
Planck (tem lei)                          5.4e-05
ruído lognormal (não tem)                 4.3e-01       7900x
potência com expoente aleatório por T     7.5e+00     140000x
```

O segundo controle é o mais importante: parece lei de potência, mas o
expoente muda com `T`, então não existe escala comum. Um método que só
olhasse `r²` diria "lei de potência encontrada".

## Teste cego: expoentes sorteados

Recuperar Planck prova que o método funciona numa lei **conhecida**. O teste
que importa: sintetizar famílias com `α`, `β` sorteados e função mestra
arbitrária (nunca dita ao algoritmo), e ver se ele recupera.

```
12 trials, α ∈ (−3, 4), β ∈ (−2, 2), 3 formas de curva mestra
12/12 com erro ≤ 0.05 em ambos os expoentes
erro mediano: α = 0,0004   β = 0,0000
erro máximo:  α = 0,0011   β = 0,0062   (em 1% de ruído)
```

> **CORREÇÃO POSTERIOR — ler docs/16 antes deste.**
> A busca na literatura (docs/16) mostrou que este método **não é novo**:
> Bhattacharjee & Seno (J. Phys. A, 2001) já prescreviam interpolação com
> resíduo, autoScale.py (2009) já usava Nelder-Mead, e Reichardt et al.
> (PRL 2020) já mostraram que medir o colapso no espaço re-escalado engana —
> que é exatamente o que este documento faz.
> O H24 fica registrado como instrumento reimplementado e validado, não como
> descoberta. O que sobreviveu como resultado próprio está em **docs/17**
> (a lei do calibre).

## O que isto prova — e o que não prova

**Prova:** o método descobre estrutura de escala em famílias de curvas
arbitrárias, sem conhecer a forma da lei, com precisão de 0,1%.

**Não prova:** que a estrutura descoberta corresponda a uma lei **da
natureza**. Para isso faltam dados reais de um sistema onde a lei é
desconhecida. Todos os testes aqui usam dados sintéticos com verdade
conhecida (ADR-7). **Nenhuma lei nova da física foi descoberta.** O que
existe agora é um instrumento que, alimentado com dados reais de um sistema
onde a escala é desconhecida, tem chance de encontrar algo — e um protocolo
de controle que impede o instrumento de mentir.

E é exatamente o que faltava: até o H23, a máquina só sabia dizer "achei".
Agora ela sabe dizer **"isto tem estrutura de escala e eis os expoentes"** —
o que é a forma matemática que Wien e Planck tiveram antes de ter a teoria.

Arquivos: `omega_scaling_law.py`, `omega_scaling_blind.py`,
`results/scaling_law.json`, `results/scaling_blind_test.json`.
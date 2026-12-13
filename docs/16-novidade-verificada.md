# 16 — Verificação de novidade: o que aqui já existe e o que é nosso

Regra do projeto: **a cada descoberta, procurar na literatura antes de
chamar de nova.** Este documento é o resultado dessa busca para o H24, e ele
muda a conclusão do H24 para baixo. Isso é bom: é melhor descobrir agora.

## 1. "Descobrir expoentes de colapso de dados sem conhecer a lei" — JÁ EXISTE

Não é nosso. É um problema clássico resolvido, e resolvido várias vezes:

| trabalho | o que faz |
|---|---|
| **Bhattacharjee & Seno**, *A measure of data collapse for scaling*, J. Phys. A 34, 6375 (2001) | Define $P_b$: para cada conjunto de dados, interpola os OUTROS conjuntos na região de sobreposição e mede o resíduo. Minimiza $P_b$ sobre os expoentes. Barra de erro pela largura do mínimo. |
| **Houdayer & Hartmann**, PRB 70, 014418 (2004) | Mede a distância à curva mestra **em unidades de erro padrão** ($S \approx 1$ = bom colapso). É o padrão de fato hoje. |
| **autoScale.py** (Sorge, arXiv:0910.5403) | Implementação automática; otimiza por **Nelder-Mead**. |
| **Reichardt, Pallarès, Sales-Pardo & Guimerà**, PRL 124, 084503 (2020) | Cientista de máquina bayesiano: acha a forma analítica da curva mestra, **desfaz a escala** e mede o erro nos dados ORIGINAIS. |
| **arXiv:2112.09847** (2021) | Função de custo + automação; $\nu = 2.609(7)$. |
| **arXiv:2406.03896** (2024) | Colapso e expoentes via redes neurais. |
| **arXiv:2601.22751** (2026) | Expoentes via redes Müntz-Szász informadas por física. |
| **arXiv:2602.14928** (2026) | *Prometheus*: descoberta não supervisionada de transições de fase, expoentes por colapso, Ising 3D e sistemas quânticos. |
| **Cheng, Zhang & He**, *AI Buckingham*, arXiv:2611.33961 (nov/2026) | Agente com LLM: análise dimensional autônoma, $\Pi$ grupos, regimes, colapso. Dez sistemas físicos. |

**Consequência direta:** o H24, como está escrito no `docs/15`, é uma
**reimplementação** de método conhecido, não uma descoberta. Eu cheguei a
"interpolar numa grade comum de $\log u$" com esforço próprio, mas
Bhattacharjee-Seno já prescrevia interpolação em 2001. Usar Nelder-Mead
também não é nosso: o `autoScale.py` faz isso desde 2009.

O valor que sobra é real mas modesto: um **instrumento validado e
reprodutível dentro desta máquina**, com controles negativos e teste cego.
Isso é engenharia útil, não física nova. Está registrado como tal.

**Ação:** o `docs/15` recebe uma nota apontando para cá. Nada nele é apagado
— a trilha de erros (três métricas erradas, o otimizador travado) é
justamente o que tem valor didático e é verificável.

## 2. "Baixa dispersão no colapso não garante bom colapso" — JÁ EXISTE

Reichardt et al. (PRL 2020) demonstraram exatamente isto, no dataset de
Nikuradse: colapsos propostos nos anos 2000 pareciam melhores que o de
Prandtl (1933) e **não eram** — comprimiam a região de transição até a
separação sumir. A conclusão deles: o erro deve ser medido nos dados
**originais não re-escalados**, não na curva colapsada.

Isso é uma **falha do meu H24**: eu reporto o resíduo na curva colapsada.
Meu "7900× de separação" é medido no espaço que Reichardt mostrou ser
enganoso.

## 3. O que a busca NÃO encontrou (candidato a nosso)

Duas coisas que eu não achei descritas em lugar nenhum, e que o H24 já
produz como subproduto:

### 3a. Calibração por nulo do resíduo de colapso (o "piso de ruído")

O H24 mede, nos próprios dados, um **piso de resíduo** acima do qual nada
pode ser provado:

```
Planck sem ruído                     r = 2.1e-09     <- piso real ~0
Planck com 1% de ruído               r = 5.4e-05     <- piso inflado pelo ruído
ruído lognormal (não é escala)       r = 4.3e-01     <- sem colapso
potência com expoente ~ aleatório    r = 7.5e+00     <- sem colapso
```

E no teste cego todos os 12 resíduos caem em $(4.4$–$6.4)\times10^{-5}$ —
o mesmo piso. Ou seja: **o resíduo tem um piso característico, e o valor
absoluto dele não significa nada sem calibrar contra o ruído da medição.**
A literatura usa $S \approx 1$ em unidades de erro padrão (Houdayer-
Hartmann), o que é uma normalização do mesmo tipo — mas a prática comum de
reportar "resíduo pequeno" como evidência não carrega esse piso explícito.

Honestamente: isto é **provavelmente uma reformulação** do critério de
Houdayer-Hartmann, não um método novo. Não vou chamar de novo sem que
alguém tenha tentado o teste oposto.

### 3b. O teste oposto: o colapso é único? (degenerescência)

Nenhum dos trabalhos acima faz o que eu fiz no H25 sem saber que era novo:
**inverter**. Em vez de "dado o expoente, quão bom é o colapso", perguntar
**"qual a família de expoentes que colapsa igualmente bem"** — e com isso
saber se o expoente é identificável.

Motivo de ser necessário: a família $y = x^\alpha g(x/T^\beta)$ tem uma
**invariação de calibre**

```
alpha -> alpha + s,   beta -> beta,   g(u) -> u^s g(u)
```

que deixa os dados **exatamente** iguais. Se $g(u) \approx u^{s_0}$ na faixa
observada (o que acontece com qualquer cauda de lei de potência), então
$\alpha + s$ é indistinguível de $\alpha$ para $s$ pequeno. O número que sai
do otimizador é **um ponto de uma variedade**, e reportá-lo com 4 decimais
é uma precisão que não existe.

Isso é a mesma classe de problema que ambiguidade de identificabilidade em
leis de escala neurais (arXiv:2611.13534: "scaling-law identifiability
ambiguity"; multicomponente mal-condicionado, Gautschi 1962), mas aplicada
a colapso de dados. Não encontrei a versão de colapso.

**Status:** candidato genuíno, e o experimento H25 é o teste. Se falhar,
falhou — e aí 3a e 3b caem junto.

## 4. Onde ficamos, sem enfeite

- O H24 **não é descoberta nova**. É instrumento conhecido, reimplementado e
  validado aqui.
- O H24 como publicado está **tecnicamente incompleto**: mede o colapso no
  espaço re-escalado, que Reichardt et al. mostraram enganoso.
- O caminho que resta com chance real de novidade é o **H25**: mostrar que
  o expoente de colapso é não-identificável numa família de leis que
  parecem lei de potência, e substituir "o expoente é $\alpha$" por "o
  expoente está em $[\alpha_-, \alpha_+]$". Isso explica retrospectivamente
  o $\alpha = 2.85$ e o $\alpha = 2.91$ que eu obtive e descartei como erro:
  eles não eram só erro de métrica/otimizador — eram o fundo da
  degenerescência aparecendo.

## 5. Referências

1. S. M. Bhattacharjee, F. Seno. *A measure of data collapse for scaling.*
   J. Phys. A: Math. Gen. **34**, 6375 (2001). DOI 10.1088/0305-4470/34/33/302.
2. J. Houdayer, A. K. Hartmann. *Low-temperature behavior of two-dimensional
   Gaussian Ising spin glasses.* Phys. Rev. B **70**, 014418 (2004).
3. O. Melchert, A. K. Hartmann. *autoScale.py* — arXiv:0910.5403.
4. I. Reichardt, J. Pallarès, M. Sales-Pardo, R. Guimerà. *Bayesian Machine
   Scientist to Compare Data Collapses for the Nikuradse Dataset.*
   Phys. Rev. Lett. **124**, 084503 (2020).
5. *Scaling collapse of longitudinal conductance near the integer quantum
   Hall transition.* arXiv:2112.09847.
6. *Data-driven discovery of self-similarity using neural networks.*
   arXiv:2406.03896 (2024).
7. *Discovering Scaling Exponents with Physics-Informed Müntz-Szász
   Networks.* arXiv:2601.22751 (2026).
8. *From Classical to Quantum: Extending Prometheus...* arXiv:2602.14928 (2026).
9. A. Cheng, L. Zhang, G. He. *AI Buckingham: Agentic Discovery of
   Dimensionless Scaling Laws Across Physical Regimes.* arXiv:2611.33961
   (2026).
10. *Beyond the Log-Linear Frontier: Pre-Asymptotic Analysis of
    Finite-Budget Neural Scaling Laws.* arXiv:2611.13534 (2026).
11. S.-M. Udrescu, M. Tegmark. *AI Feynman.* Sci. Adv. **6**, eaay2631 (2020).

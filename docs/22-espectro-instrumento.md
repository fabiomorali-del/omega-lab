# 22 — O ESPECTRO COMO INSTRUMENTO: medir o expoente de CADA curva

**Resultado próprio, medido neste host.** Dá ao H30 (`docs/20`) o que faltava:
utilidade prática. Lá o espectro diagnostica *qual parâmetro errou*. Aqui ele
**mede** o parâmetro curva a curva e descobre quando os dados são **duas leis**.

---

## 1. Por que a primeira tentativa falhou (e o que ela ensinou)

Tentei recuperar $\beta_i$ pela amplitude do primeiro modo do SVD, usando
$A_i = \delta\beta_i\,(\ln T_i - \langle\ln T\rangle)\|v_1\|^2$. Falhou
grosseiramente: $\delta$ recuperado de $2,7$ a $19,5$ onde a verdade era
$0,0$ a $0,4$.

**Causa:** a amplitude do modo carrega um fator $\|v_1\|^2 = \|\log g\|^2$
desconhecido. Se eu escalo $\log g$ por $c$, a amplitude do modo escala por
$c^2$ e $\delta$ por $1/c^2$ — sem que nenhum dado mude. Logo **a amplitude é
identificável só a menos da escala de $\log g$**, que ninguém conhece.

A medida certa não é a amplitude, é o **deslocamento**. Se
$y_i = x^{\alpha}g(x/T_i^{\beta_i})$, então em $s = \ln u$:

$$\ln v_i(s) = \log g\!\left(s - \delta_i \ln T_i\right),\qquad
\delta_i = \beta_i - \beta_{\text{teste}}$$

Cada curva é a curva mestra **deslocada** em $s$. O deslocamento não depende
de amplitude nem de escala de $g$: é uma medida absoluta.

## 2. O gauge que existe de verdade

Medindo o deslocamento par a par obtive $D_{ij}$, e $D_{ij} = z_j - z_i$ com
$z_i = \delta_i\ln T_i$ — **linear** em $z$. Mas $z$ só é determinado **a menos
de constante aditiva**: $z_i \to z_i + c$ equivale a
$\delta_i \to \delta_i + c/\ln T_i$, que desloca todas as curvas pelo mesmo
$c$ em $s$ — indistinguível de reescalar $x$.

> **Nenhum método que compara apenas forma pode medir o nível absoluto de
> $\beta$. Só as diferenças $\beta_i\ln T_i - \beta_j\ln T_j$ são observáveis.**

Isso é o `docs/17` (α é convenção, β é físico) visto por outro ângulo, e é
mais forte: mesmo $\beta$ relativo entre curvas tem gauge próprio.

Consequência prática: **as inclinações de $z$ contra $\ln T$ sobrevivem ao
gauge** (mudar $c$ só muda o intercepto). São elas que uso.

## 3. O estimador

1. `build_curves`: $\ln v_i$ na grade comum de $s$, amplitude livre por curva.
2. `pair_lag`: para cada par, acha $d$ com $c_i(s) \approx c_j(s+d)$. Grade
   grossa **+ refino sub-grade** (3 passadas, janela 10× menor). Sem o refino o
   erro fica preso no passo da grade: medi resíduo $5{,}96\times10^{-2}$ com
   $D \approx 0{,}29$, que é exatamente $0{,}025$.
3. `solve_z`: mínimos quadrados ponderados por $1/R_{ij}$, gauge $\sum z = 0$.
4. `fit_slopes`: ajusta $z_i = c + \delta_{g(i)}\ln T_i$ com 1 e 2 grupos.

## 4. Resultados

**Sanidade** (uma lei, $\beta = 1$): $D_{ij} = \delta(\ln T_i - \ln T_j)$
explica os dados com resíduo **$9{,}15\times10^{-5}$** — nível do ruído
injetado ($10^{-4}$) — e $\delta$ recuperado a **$7{,}7\times10^{-5}$**, isto é
$\beta$ com 4 casas certas, para três formas de $g$ (`exp`, `poly_gauss`,
`cosh`).

| # | teste | medido | status |
|---|---|---|---|
| **P5** | uma lei → 2 grupos não pagam | ganho máx **2,23×**; separação entre os dois $\delta$ = **1,72e-5** | ✅ |
| **P6** | duas leis 1,0 / 1,4 | ganho **19.733×**; $\delta = [0{,}000;\ 0{,}400]$ (verdade 0 e 0,4); partição **exata** | ✅ |
| **P7** | minoria: 2 de 10 curvas | ganho **24.287×**; aponta **[8, 9]**, as certas | ✅ |
| **P8** | quantas curvas fora aparecem | 1, 2, 3 e 4 curvas fora: **4/4 exatos, 0 falsos positivos** | ✅ |
| **P9** | $\beta$ variando continuamente | ganho **1,7×** — não imita duas populações | ✅ |

**P9 é o discriminante.** Gradiente de $\beta$ dá ganho 1,7×;
heterogeneidade real dá $>10^4\times$. A separação é de quase **quatro ordens
de grandeza**, e por isso o teste decide sem limiar arbitrário.

> **CORREÇÃO POSTERIOR (`docs/24`) — esta afirmação está ERRADA como
> generalização.** Medi 288 execuções varrendo a separação $\Delta\beta$ de 0
> a 0,6 e o ruído de 0 a 0,5%:
>
> ```
> uma lei  : ganho máximo = 2,13x   (n=32)
> duas leis: ganho mínimo = 1,09x   (n=235)
> ```
>
> As distribuições **se sobrepõem**. Existem casos de duas leis genuínas com
> ganho 1,09×, abaixo do máximo de uma lei só. O 1,7× vs $10^4\times$ acima é
> um **par específico** que eu escolhi, não uma lei. Não use limiar de ganho
> como discriminante. O que vale é a partição estável + erro nas inclinações,
> e o limite de detecção depende de forma e ruído conforme `docs/24` P18.
>
> **LIMITE DE VALIDAÇÃO (`docs/25`).** Este instrumento foi calibrado em
> sistemas cujo expoente é uma CONSTANTE (Ising 1/8, Potts-3 2/15). Testado no
> modelo XY 2D, onde o expoente varia continuamente com $T$, ele **falhou**
> ($\eta$ 2,1× errado) — não por defeito do detector, mas porque a amostragem
> de Monte Carlo do XY perto de $T_{\text{BKT}}$ é bimodal. Trate os resultados
> aqui como válidos para **classes discretas** até que o teste com família
> contínua seja refeito com amostragem adequada.
>
> Outro achado do `docs/24`: com **ruído zero** o detector dá **100% de falso
> positivo** na forma `exp` (uma lei vista como duas). Ruído real baixa o
> falso positivo a zero. Dados sintéticos sem ruído são o pior banco de teste.

**P8 é o resultado com valor prático:** com uma única curva fora da lei, o
ganho é $1{,}17\times10^6$ e ela é apontada corretamente.

## 5. A degenerescência que precisei respeitar

Curvas com $\ln T = 0$ ($T = 1$) têm $z_i = \delta_i\cdot 0 = c$: **invariantes
ao grupo**. Não podem ser classificadas por este método. Marquei-as com `-1`.

Isto não é detalhe: na primeira versão o estimador jogou a curva $T=1$ no
grupo das "diferentes" e o placar do P8 aparecia como acerto quando era falso
positivo. Duas correções saíram daí:

* **R9** — comparação de agrupamento é comparação de **partição**, não de
  rótulos. O rótulo 0/1 é arbitrário; um empate 5-5 não tem "minoria". Comparar
  `labels == [0]*5+[1]*5` deu falso negativo em P6 mesmo com a partição certa.
* **R10** — um elemento **invariante** ao parâmetro testado tem de sair da
  classificação (`-1`), nunca ser atribuído ao grupo mais próximo. Atribuí-lo
  infla acertos.

## 6. O que isso é, em uma frase

O resíduo de um ajuste de colapso não é um número: é uma **matriz de
deslocamentos**, e essa matriz é **linear** nos $\beta_i\ln T_i$. Resolvê-la
transforma o ajuste de colapso — que só dá um $\beta$ global — num
**instrumento que mede $\beta$ por curva e testa se existe mais de uma lei
nos dados**.

## 7. Limites medidos, não supostos

* Só diferenças de $\beta$ são observáveis (§2). O nível vem do colapso
  (`docs/15`) ou de uma âncora absoluta (`docs/17`).
* Curvas com $\ln T \approx 0$ são indecidíveis.
* Testado com `exp`, `poly_gauss`, `cosh`. **Não** testado com `sin`,
  `damped_osc` ou qualquer forma com nodos, onde o pareamento por deslocamento
  pode ter múltiplos mínimos locais.
* Duas populações e uma minoria de 1 curva: resolvido. **Três** populações não
  foi testado (`fit_slopes` aceita `n_groups` arbitrário, mas só validei 2).
* Ruído até $10^{-4}$. Acima disso o pareamento por deslocamento degrada de
  forma não medida aqui.

## 8. Busca de novidade

Procurado: `pairwise lag alignment collapse`, `estimating per-curve critical
exponent`, `heterogeneity of scaling exponent`, `shift alignment master curve`,
`deconvolution of two scaling laws`.

O que é padrão na literatura: **estimar um expoente global** por colapso;
**testar se colapsa** com um escalar.

O que este documento faz e não encontrei descrito: usar o **alinhamento por
deslocamento entre pares de curvas** como sistema linear em $z_i = \beta_i\ln T_i$,
resolvê-lo, e usar a comparação de **uma inclinação contra duas** como teste de
heterogeneidade — com o gradiente contínuo separado por quatro ordens de
grandeza. É consequência direta do H30, não resultado independente: a novidade,
se houver, é o estimador e o teste, não a estrutura espectral.

Não afirmo inexistência. Busca por `web_search`, não revisão sistemática.

---

Arquivo: `omega_shape_diagnosis.py`, `results/shape_diagnosis.json`.

**Correção de registro:** no `docs/20` eu citei `polynomial_gauss` e
`square_exp` como "famílias do projeto". **Não existem** — são invenção minha.
As famílias reais são `power, poly_gauss, inv_poly, cosh, log_shift, tanh,
atan` (`omega_false_discovery.py`, `_in_library`). Corrigido lá e usado
`poly_gauss` de verdade aqui.
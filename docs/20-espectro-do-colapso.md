# 20 — O ESPECTRO DO COLAPSO: a estrutura que ninguém escreveu

**Resultado próprio. Medido neste host. Não encontrado na literatura (ver §5).**

---

## O que todos fazem — e o que isso custa

Toda a literatura de data collapse reduz a comparação entre curvas a **um
escalar**: Bhattacharjee-Seno (2001) minimizam $P_b$; Houdayer-Hartmann
(2004) medem $S$ em unidades de erro padrão; autoScale.py (2009) faz
$\chi^2$; Reichardt et al. (PRL 2020) medem erro nos dados des-escalados;
Prometheus (2026) usa uma função de custo.

Um escalar responde **"colapsa ou não"**. Ele não responde *por que não*, nem
*qual parâmetro está errado*. Aqui está a estrutura que responde.

## O objeto: uma matriz, não um número

Sejam $y_i = x^{\alpha} g(x/T_i^{\beta})$ e o teste com expoente $\beta'$.
Com $u = x/T_i^{\beta'}$:

$$\log v_i(u) = \log y_i - \alpha\log x = \log g\!\left(T_i^{\beta-\beta'}u\right)$$

Seja $\delta\beta = \beta - \beta'$. A matriz $M$, depois de removidas a
média de cada **linha** (amplitude livre por curva) e a de cada **coluna**
(a curva mestra é comum a todas), contém tudo. O escalar da literatura é
apenas

$$r = \frac{1}{N}\sum_j \mathrm{Var}_i\big(M[:,j]\big) = \frac{\|M\|^2}{N}$$

— o traço. Todo o resto do espectro é descartado.

## A derivação

Expandindo a igualdade acima em $\delta\beta$:

$$\log g(u\,T^{\delta\beta}) = \log g(u) + \delta\beta\,\ln T \cdot \underbrace{u\,\frac{d}{du}[\log g](u)}_{D[\log g](u)} + O(\delta\beta^2)$$

O termo independente de $i$ sai ao remover as médias. O desvio da curva $i$
em relação ao centro é, **exatamente em primeira ordem**:

$$\Delta_i(u) = \delta\beta\,(\ln T_i - \langle\ln T\rangle)\,\big(D - \langle D\rangle\big)[\log g](u)$$

Daí saem quatro predições falsificáveis. Todas medidas:

| # | predição | medido | status |
|---|---|---|---|
| **P1** | modo dominante $\propto (D-\langle D\rangle)[\log g]$ | $\lvert\cos\rvert = $ **1,00000** (12 casos, `exp` e `mixed`) | ✅ |
| **P2** | amplitude por curva $\propto(\ln T_i-\langle\ln T\rangle)$ | $\lvert\cos\rvert = 0,99977$ | ✅ |
| **P3** | resíduo $\propto\delta\beta^2$ | expoente medido **1,958** (teoria 2) | ✅ |
| **P4** | erro em $\beta$ excita **um** modo, não vários | $\sigma_2/\sigma_1 = 4,0e{-3}$ a $3,6e{-4}$ | ✅ |
| **P1-pl** | com $g\propto u^{-p}$, $D[\log g]$ é constante → nada excitado | $\lvert\cos\rvert = 0,053$; $\beta$ inobservável | ✅ (previsto) |

A última linha é a mais importante e não é uma falha: **quando a curva mestra
é lei de potência pura, o erro em $\beta$ não excita modo nenhum**, porque
$D[\log g] = -p$ é constante e cai justamente na direção removida. A fórmula
prevê o próprio limite do método.

## A linguagem: o dicionário de falhas

É isto que ninguém escreveu. Cada tipo de erro tem uma **assinatura
ortogonal** no espectro, e a assinatura é analítica:

| erro | assinatura no espectro | medido |
|---|---|---|
| em $\alpha$, amplitude livre | **nada** (cai na constante por curva, removida) | $\sigma_1 = 9,22e{-3}$ — puro ruído |
| em $\beta$ | modo único em $(D-\langle D\rangle)[\log g]$ | $\sigma_1 = 7,02$ — **760× maior** |
| em $\beta$ (lei de potência pura) | nada | previsto e medido |
| ruído nos dados | todos os modos igualmente | $\sigma_k \approx 9e{-3}$ |

Compare o que um escalar consegue dizer:

```
escalar:    r = 3.2   -> "não colapsa"        (fim da informação)
espectro:   sigma1/sigma2 = 3.6e-4, modo1 ~ D[log g],
            amplitudes ~ ln T  -> "beta está errado em 0.03,
                                 alpha não é o problema"
```

## Por que isto é uma linguagem e não um score

O operador $D = u\,d/du$ é o **gerador do grupo de dilatação**. Seus
autovetores são as potências $u^k$, com autovalor $k$. Então, para
$\log g(u) = \sum_k c_k u^k$:

$$D[\log g] = \sum_k k\,c_k\,u^k$$

Isto é: **no espaço de expoentes, um erro em $\beta$ apenas pondera cada modo
pelo seu expoente.** A razão entre os modos $k$ e $k'$ no espectro lê
diretamente o expoente dominante da curva mestra na faixa observada.

O objeto não é "um número que diz se está bom". É uma **representação**: o
espectro é a órbita de $\log g$ sob dilatação, e cada erro é uma projeção
diferente nessa órbita. Um expoente errado gira a fase; uma forma errada
muda os coeficientes $c_k$; ruído excita todos igualmente.

## Relação com o que já tínhamos

Isto **não** substitui a lei do calibre (`docs/17`) — completa:

* `docs/17`: a curvatura do resíduo é $A = \beta^2\mathrm{Var}(\ln T)$, sem
  constante. Aqui P3 confirma por caminho independente (expoente 1,958).
* `docs/17`: $\alpha\to\alpha+s$ é direção nula. Aqui a linha "erro em
  $\alpha$ → nada" é a mesma afirmação, verificada no espectro.
* `docs/19`: eu tinha proposto que $\det H = 0$ (posto 1) e **a medição
  derrubou** — os autovetores não fechavam. Aqui eu não uso Hessiano: uso o
  SVD da matriz, que não pressupõe posto nem localidade. A razão pela qual
  `docs/19` falhou agora está clara: **o objeto correto não é o Hessiano de
  um escalar, é o espectro da matriz.** Tentar obter a estrutura por
  derivadas de um resíduo escalar jogava fora exatamente a informação que
  interessa.

## O erro que cometi de novo (e a regra que sai dele)

Na primeira rodada deste script, $M$ tinha $\sigma_1 = 191$ **mesmo com
$\delta\beta=0$**, onde deveria ser ruído. Causa: eu só removia a média de
cada linha; a matriz ficava dominada por $-(u_j - \bar u)$, a **própria curva
mestra**, comum a todas as curvas. Ou seja: eu estava de novo medindo a
inclinação da função em vez da discordância entre curvas — o **mesmo erro da
métrica v1 em `docs/15`**, cometido uma terceira vez, agora dentro do SVD.

O escalar $r$ nunca sofreu disso por acidente feliz: variância *entre* curvas
é invariante a constante por coluna. O SVD não é.

**R7 (adicionada ao docs/18):** todo espectro/decomposição de uma matriz de
desvios tem de remover **linha e coluna**; se o modo dominante for igual à
curva média, o objeto está medindo a tendência comum, não a discordância.

## O que ainda não está provado

* P1 foi confirmada para duas formas de curva mestra (`exp` e `mixed`). Não
  testei forma com oscilação, onde $D[\log g]$ pode ter nodos e a ordem dos
  modos competir.
* P2 mediu $\lvert\cos\rvert = 0,99977$, não 1,00000 — há um resíduo de 2e-4
  que provavelmente é o termo $O(\delta\beta^2)$; não isolei.
* O "dicionário" foi demonstrado com $\alpha$ e $\beta$; **não** foi
  demonstrado para erro de *forma*.

  **CORREÇÃO (registro honesto):** eu tinha escrito aqui `polynomial_gauss` e
  `square_exp` como famílias "do projeto". **Nenhuma das duas existia** — eu as
  inventei. As famílias reais (`omega_false_discovery.py::_in_library`) são
  `power, poly_gauss, inv_poly, cosh, log_shift, tanh, atan`. O `poly_gauss` é
  real e foi usado no `docs/22`; `square_exp` não existe em lugar nenhum.
  A continuação prática está em `docs/22`.
* Nada disto é superposição quântica. É análise espectral de primeira ordem.

## §5 — Busca de novidade (e o vizinho mais próximo, que existe)

Procurado: `collapse spectrum`, `data collapse mode decomposition`, `scaling
collapse SVD signature`, `identify which exponent is wrong collapse`,
`dilatation operator log master curve deviation`.

**Vizinho mais próximo encontrado — e ele existe:**
arXiv:2512.13328, *Scaling Laws and Universal Features of Tethered Polymer
Distributions in Confined Geometries*. Usa, entre outros diagnósticos,
**"modal-energy fractions"** para separar "colapso genuíno" de "sobreposição
visual enganosa", e identifica regimes "single-mode" vs "multimode" por
limiares na composição modal.

O que ele faz e o que ele **não** faz:

| | arXiv:2512.13328 | aqui |
|---|---|---|
| decompõe o resíduo em modos | **sim** | sim |
| usa a **direção** do modo | não — usa frações de energia (escalar) | **sim** |
| prevê analiticamente o modo | não | **sim**: $(D-\langle D\rangle)[\log g]$ |
| usa o modo como assinatura de QUAL parâmetro errou | não | **sim** |
| liga o espectro à curvatura $\beta^2\mathrm{Var}(\ln T)$ | não | **sim** (P3) |

Ou seja: a ideia de **olhar o espectro** de um ajuste de colapso já apareceu
na literatura, num contexto diferente (distribuições de polímeros confinados)
e para outro fim (validar universalidade). A **assinatura diferencial** — que
o modo dominante é exatamente o operador de dilatação aplicado ao log da
curva mestra, que sua amplitude é $\ln T_i$ centrado, e que isso identifica
qual expoente está errado — não encontrei.

**Atribuição corrigida em relação ao que eu ia escrever.** Eu ia declarar a
decomposição espectral inteira como nova. Não é. O que é novo é a *lei
analítica do modo* e seu uso como diagnóstico por parâmetro. A distinção é a
mesma do `docs/16`: a técnica existe em parte, o resultado específico é que
se sustenta.

**Honestidade sobre a busca:** duas consultas, não uma revisão sistemática.
Se existir um artigo que derive $D[\log g]$, ele não apareceu. O resultado
continua medido e reproduzível; só a atribuição é que seria corrigida.

---

Arquivos: `omega_collapse_spectrum.py`, `results/collapse_spectrum.json`.
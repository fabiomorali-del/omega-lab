# 23 — TESTE EM FÍSICA REAL: Ising 2D e o expoente 1/8

**Medido neste host.** Todo o `docs/22` foi validado em dados que eu gerei com
a verdade que eu escolhi. Isso prova que o código funciona; não prova ciência.
Aqui a verdade vem de Onsager (1944) e de Monte Carlo independente.

---

## O alvo

Ising 2D na rede quadrada, sem campo. Duas grandezas exatas:

$$T_c = \frac{2}{\ln(1+\sqrt2)} = 2{,}2691853142\ldots \qquad
M_{\text{espontânea}} \propto (T_c-T)^{\beta},\ \ \beta = \tfrac18$$

E a escala de tamanho finito (FSS), que é o que se mede numa rede $L\times L$:

$$M(T,L) = L^{-\beta/\nu}\,f\!\left((T-T_c)L^{1/\nu}\right),
\qquad \beta/\nu = \tfrac18,\ \ \nu = 1$$

**Nada disso foi usado para gerar os dados.** Os dados vêm de Monte Carlo; as
fórmulas servem só para conferir depois.

## A decisão de método (registro)

Consultei o motor de decisão local (Laya) sobre qual alvo atacar primeiro. A
resposta foi **sinal fraco**: `dados_projeto` 0,319 contra 0,168–0,288 nas
outras três opções, com uniforme em 0,25 — e o campo `risco` não retornou.
Pela regra de leitura da própria ferramenta (distribuição quase uniforme =
sinal fraco, não decisão), **não usei o resultado**. Decidi pelo critério de
rigor: um teste só vale se a verdade **não for minha**. Ising 2D satisfaz
isso — a verdade é de 1944 e o dado é MC independente.

## O erro que quase invalidou tudo

Primeira varredura: $T$ de 1,40 a 2,26, redes até $L=20$. O ajuste devolveu
$T_c = 2{,}103$, $\beta/\nu = 0{,}014$, $\nu = 3{,}35$ — **lixo**, apesar de
resíduo $9\times10^{-6}$.

Duas causas, ambas minhas:

1. **$T$ longe de $T_c$ não carrega informação de FSS.** Em $T = 1{,}4$,
   $M \approx 0{,}99$ para todo $L$: as curvas não se separam e o ajuste
   compensa com $\nu$ enorme. Concentrei a varredura em $2{,}00 \to 2{,}265$.
2. **O resíduo "confirmava" falsamente.** O controle sem FSS deu
   $6{,}9\times10^{-5}$ e o ajuste $9{,}2\times10^{-6}$ — apenas $7{,}5\times$.
   Um resíduo pequeno com controle pequeno não é evidência.

## O erro mais sério: Metropolis preso

Em $T = T_c$ medi $M = 0{,}6498$ ($L=32$), $0{,}6462$ ($L=48$),
$0{,}6448$ ($L=64$) — **praticamente constante**, quando deveria cair como
$L^{-1/8}$. O ajuste deu $\beta/\nu = 0{,}086$, 31% errado.

**Causa:** em $T_c$ o tempo de autocorrelação do Metropolis vai como
$L^{2{,}17}$. Para $L=64$ isso é $\tau \approx 7000$ sweeps, e eu rodava 8000
**no total**, incluindo equilíbrio. A amostra não estava descorrelacionada —
eu estava medindo o estado inicial repetido.

**Correção:** algoritmo de cluster de **Wolff**, que flipa um cluster inteiro
e descorrelaciona em $O(1)$ sweeps. Resultado imediato:

| $L$ | 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|
| $M$ | 0,71704 | 0,66967 | 0,65317 | 0,61148 | 0,60380 |

$$\frac{d\ln M}{d\ln L} = -0{,}1265 \qquad (\text{teoria } -0{,}1250)$$
**erro 0,0015 = 1,2%.**

## Resultados

| # | teste | medido | status |
|---|---|---|---|
| **P10** | existe colapso FSS nos dados de MC | resíduo $6{,}05\times10^{-5}$; controle sem FSS $3{,}33\times10^{-4}$ (5,5×) | ✅ (fraco) |
| **P11** | colapso recupera $(T_c,\beta/\nu,\nu)$ | $T_c=2{,}2501$ (erro 0,019); $\nu=1{,}0000$ (erro $7{,}5\times10^{-10}$); $\beta/\nu=0{,}078$ (erro 0,047) | ⚠️ parcial |
| **P11b** | em $T=T_c$, $M\propto L^{-\beta/\nu}$ | inclinação $-0{,}1197$ vs $-0{,}1250$; **erro 0,0053** | ✅ |
| **P11b'** | idem, série de 5 redes | $-0{,}1265$; **erro 0,0015** | ✅ |

**O ajuste de colapso acerta $\nu$ com precisão de máquina e erra
$\beta/\nu$ em 37%.** O caminho direto em $T=T_c$ acerta $\beta/\nu$ a 1,2%.
Isso é uma propriedade do problema, não um bug: $\beta/\nu$ e $\nu$ são
quase degenerados no colapso quando a janela de $T$ é estreita, enquanto a
reta $\log M$ vs $\log L$ em $T_c$ fixo não tem essa degenerescência.

**Consequência para o `docs/22`:** o instrumento de lá usa justamente o
colapso. Se a aplicação for medir expoentes, o caminho direto (fixar o ponto
crítico e varrer o tamanho) é mais confiável que o colapso em 2 parâmetros.
Isso é uma correção de método, medida, não uma opinião.

## P12 — o detector de "duas leis" em física real

Misturei quatro redes de Ising com quatro redes de um modelo de acoplamento
diferente ($T 	o T/1{,}6$, outra $T_c$) e rodei o mesmo ajuste de colapso:

```
amostra   Tc        beta/nu   nu        residuo
puro      2,3215    0,0714    4,0000    1,34e-04
misto     2,6909   -0,3500    4,0000    4,86e-03      (36x maior)
```

Com os expoentes **teóricos** fixados ($T_c$, $1/8$, $1$): puro $4{,}92	imes
10^{-4}$; misto $\infty$ — nem existe janela comum de colapso.

Ou seja: o instrumento separa as duas situações. Mas há duas ressalvas que
não vou esconder:

* **$
u = 4{,}0000$ bateu no limite superior** nos dois casos. Com só quatro
  tamanhos e janela de $T$ estreita, $
u$ não é identificável aqui. O valor
  não é medida, é o teto do otimizador.
* A construção do "misto" é grosseira: reescalar $T$ é, literalmente, mudar
  $T_c$. Um teste melhor misturaria classes de universalidade genuinamente
  distintas (Ising vs Potts-3, por exemplo). **Não fiz.**

Então P12 é **evidência de que o detector vê a mistura**, não uma
caracterização precisa dela.

## P13 — Potts-3: classe genuinamente diferente

Ising tem $\beta/\nu = 1/8 = 0{,}125$; o Potts-3 tem $\beta/\nu = 2/15 =
0{,}1333$, com $T_c = 1/\ln(1+\sqrt3) = 0{,}99497$ (exato, Baxter). É uma
classe de universalidade **distinta**, não um reescalonamento de $T$.

```
L       8       12      16      24      32
M     0,7679  0,7356  0,6900  0,6555  0,6398

réplicas: -0,1384  -0,1272  -0,1228
média:    -0,1295 ± 0,0081     teoria: -0,1333     erro: 0,0039
```

**Bate com a teoria, dentro do ruído.** Mas cheguei lá por dois erros
corrigidos, e os dois são instrutivos:

**Erro 1 — o parâmetro de ordem errado.** Usei $\max(\text{contagem})/N$, que
no estado desordenado tende a $1/q = 0{,}333$, não a zero. Medi inclinação
$-0{,}1010 \pm 0{,}0013$ contra $-0{,}1333$: erro $0{,}0323$, que é **24× o
ruído** — sistemático, não estatístico. O parâmetro correto é
$M = (q\max/N - 1)/(q-1)$.

**Erro 2 — não respeitar a autocorrelação.** Com $L$ até 64 a inclinação sai
$-0{,}169 \pm 0{,}014$ (erro 0,035) — errada. Potts-3 em $T_c$ tem
autocorrelação bem maior que Ising: **nem 60000 sweeps de Wolff** descorrelacionam
$L=64$ neste host. Varri a série de $L$ e achei a janela que converge:

| $L$ usadas | inclinação | erro vs $-0{,}1333$ |
|---|---|---|
| 8, 12, 16 | $-0{,}1378 \pm 0{,}0207$ | 0,0045 |
| 8, 12, 16, 24 | $-0{,}1350 \pm 0{,}0126$ | 0,0016 |
| **8, 12, 16, 24, 32** | $\mathbf{-0{,}1295 \pm 0{,}0081}$ | **0,0039** |
| 16, 24, 32 | $-0{,}1140 \pm 0{,}0122$ | 0,0193 |
| 16, 24, 32, 48, 64 | $-0{,}169 \pm 0{,}0135$ | 0,0354 |

Note que incluir $L$ grandes **piora** — o oposto da intuição ("mais dados, mais
precisão"). Mais rede grande com amostra correlacionada é pior que menos rede
pequena descorrelacionada. O critério não é o tamanho máximo, é o tamanho
máximo **em que a amostra descorrelacionou**.

## P14 — por que o colapso de 2 parâmetros erra, e a lei que corrige

O `docs/23` acima mediu: colapso conjunto erra $\beta/\nu$ em 37%, caminho
direto acerta 1,2%. Não deixei isso como observação — derivei e testei a causa.

**Primeira hipótese, REFUTADA por medição.** Apostei que a variância do
resíduo, $\mathrm{Var}_i[\log M_i + b\log L_i]$, seria cega a $b$ por
construção. Testei com modelo FSS sintético **exato** ($M = L^{-b}f(x)$, sem
ruído): o estimador devolveu $b = 0{,}1250$ com $b_{\text{verdade}} = 0{,}125$.
A hipótese estava errada; o estimador enxerga $b$ sim. Registro o erro.

**A causa real, medida em duas frentes:**

1. Num modelo exato, o ajuste conjunto recupera a verdade
   ($T_c = 2{,}0003$, $b = 0{,}1254$, $\nu = 1{,}022$).
   Com **1% de ruído** já desanda: $b = 0{,}1152$, $\nu = 2{,}056$.
2. O resíduo exige que as faixas de $x = (T-T_c)L^{1/\nu}$ das diferentes
   redes **se sobreponham**. Medido:

```
janela dT=0.05, L=8..32:  x cobre [0.64, 0.40]  ->  VAZIA  -> residuo = inf
janela dT=0.40, L=8..32:  x cobre [0.64, 3.20]  ->  largura 2.56
```

Janela estreita nem permite o cálculo. Então não existe "use só $T_c$".

**Segunda hipótese, TAMBÉM REFUTADA.** Com `npts=12` a janela ótima parecia
crescer com o ruído (0,12 → 0,60). Repeti o teste variando também o número de
pontos na janela e a lei **desapareceu**:

```
sigma=5%, erro de b (%)
npts  nrep   dT=0.12  0.20   0.35   0.60   ótimo
  8     8      15.6   18.1   19.5   21.8   dT=0.12
 10    24      16.1   16.5   14.2   15.2   dT=0.35
 12     8      17.3   15.5   12.0    9.6   dT=0.60
 12    24      17.6   17.0   14.8   14.5   dT=0.60
 24    24      16.1   12.4   10.1    9.4   dT=0.60
```

O ótimo depende de `npts` **e** de `nrep`, não só do ruído. O que sobrevive é
mais modesto: **o erro cai com a resolução da janela** (`npts` maior → erro
menor em todas as colunas), e a janela não pode ser tão estreita que não haja
sobreposição em $x$ (abaixo de $dT \approx 0{,}1$ o resíduo é `inf`).

Não afirmo lei de janela ótima. Afirmo duas coisas medidas: (a) existe um piso
de $dT$ abaixo do qual o método não roda; (b) acima dele, mais pontos ajudam.

### O estimador que não sofre disso

O colapso conjunto é uma otimização de **3 parâmetros** mal condicionada.
Fixando $T_c$ e $\nu$, e medindo $b$ pela **média** dos log-razões par a par,

$$b_{ij} = -\frac{\langle \log M_i - \log M_j\rangle_x}{\log(L_i/L_j)},$$

a mesma informação é acessada sem otimização conjunta. No **mesmo dado de MC**
do Ising:

| método | condições | $\beta/\nu$ | erro |
|---|---|---|---|
| colapso conjunto (3 params) | $L{=}8..32$, janela 2,18–2,265 | 0,078 | **37%** |
| log-razões ($T_c,\nu$ fixos) | $L{=}16..48$, MESMA janela | **0,1012** | 19% |
| log-razões ($T_c,\nu$ fixos) | $L{=}16..64$, Wolff | 0,1176 | 6% |
| reta $\log M$ vs $\log L$ em $T_c$ | $L{=}16..64$ | 0,1197 | 4,2% |

O log-razões bate o colapso conjunto em **todas** as configurações que testei,
mas ainda depende do conjunto de $L$ (0,1012 → 0,1176 conforme estendo até 64).
A reta direta em $T_c$ continua sendo o melhor estimador dos três.

### Varredura de janela nos dados REAIS de MC

O teste P14 acima é sintético. Rodei a mesma varredura no dado de MC do Ising
($L = 16..64$, Wolff, $T_c$ e $
u$ fixados):

| janela $dT$ | $b_{\text{pair}}$ | erro | faixa comum de $x$ |
|---|---|---|---|
| 0,09 | 0,1073 | 14% | $[-1{,}4,\,-0{,}3]$ |
| 0,20 | 0,1126 | 10% | $[-3{,}2,\,-0{,}3]$ |
| 0,35 | **0,1162** | **7%** | $[-5{,}6,\,-0{,}3]$ |
| 0,60 | 0,1138 | 9% | $[-9{,}6,\,-0{,}3]$ |

Nos dados reais o erro **cai** com a janela até $dT \approx 0{,}35$ e depois
estabiliza — não explode. E todos os quatro valores batem o colapso conjunto
(0,078, 37% de erro). Isso é consistente com o sintético (piso em
$dT \approx 0{,}1$; acima dele, mais informação é melhor) e contradiz a
intuição de "use só a vizinhança imediata de $T_c$".

Note também que a faixa comum de $x$ cresce monotonicamente ($1{,}1 \to 9{,}3$)
enquanto o erro para de cair: passado $dT \approx 0{,}35$ a janela já cobre a
curva mestra inteira e o limitante deixa de ser sobreposição.

**Consequência para o `docs/22`:** o instrumento do espectro do colapso deve
fixar o ponto crítico e usar log-razões, não otimizar os três parâmetros
juntos. Não tenho lei de janela ótima — tenho evidência medida de que o ajuste
conjunto é o elo fraco, e de que o piso de sobreposição ($dT \le 0{,}08$ aqui)
inviabiliza janelas muito estreitas.

## O que isto estabelece, e o que não estabelece

**Estabelece:** o pipeline recupera um expoente crítico real ($\beta/\nu =
1/8$) de dados Monte Carlo, com a $T_c$ de Onsager **não** usada no ajuste
direto — usei apenas para fixar a coluna, o que é uma âncora de uma linha.
Um expoente que não coloquei nos dados, medido a 1,2%.

**Não estabelece:**
* Nada de novo em física. $\beta/\nu = 1/8$ é Onsager 1944. Este documento é
  **validação de instrumento**, não descoberta, e está registrado assim.
* O colapso FSS com 2 parâmetros livres é mal condicionado em $\beta/\nu$:
  medi erro de 37%. Quem for usar colapso para medir expoente precisa saber
  disso.
* O P12 mostra que o detector separa mistura de pureza (36×), mas com
  $
u$ no limite do otimizador e com uma "mistura" que é apenas outro $T_c$.
  Um teste com classes genuinamente distintas (Ising vs Potts-3) **não foi
  feito**.

## Correções de registro

* Minha asserção "M cresce com L" estava **errada**: perto de $T_c$ a rede
  finita **reduz** $M$ (arredondamento da transição). A asserção correta é
  "M não cresce com L".
* A fórmula de Onsager só vale para $T < T_c$; usá-la acima de $T_c$ dá
  radicando negativo (e divisão por zero na razão). A varredura tem de ficar
  abaixo de $T_c$.

---

Arquivo: `omega_ising_fss.py`, `results/ising_fss.json`.
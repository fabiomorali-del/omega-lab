# 25 — XY 2D / BKT: o teste que o instrumento NÃO passou

**Medido neste host.** Este é um documento de resultado **negativo**, e vale
mais do que os positivos por isso: mostra onde o instrumento do `docs/22` falha
e por quê.

---

## Por que este teste importa mais que os anteriores

H30–H33 foram validados em sistemas cujo expoente é uma **constante**
($1/8$ do Ising, $2/15$ do Potts-3). Nesses casos, "heterogeneidade" só pode
significar **mistura de classes**. Um instrumento feito para detectar leis
diferentes nunca foi testado onde a lei **varia continuamente**.

O modelo XY 2D é exatamente isso. Por Mermin–Wagner, não há magnetização
espontânea; abaixo de $T_{\text{BKT}}$ a ordem é quase de longo alcance, com

$$M(L) \sim L^{-\eta(T)/2}, \qquad \eta(T) = \frac{T}{2\pi J}\ (J=1)$$

O expoente **varre continuamente** com $T$. $T_{\text{BKT}} = 0{,}8929$
(valor numérico aceito; usado só para comparar, nunca nos ajustes).

## O que deu certo: o controle

Na fase desordenada ($T = 3$, longe de tudo), $M \sim 1/\sqrt N = L^{-1}$:

```
M(T=3) = 0.1615  0.1046  0.0842  0.0578  0.0410  0.0298
slope  = -0.9456     esperado -1.0000     erro 0.0544
```

Metropolis checkerboard amostra corretamente a fase trivial. O motor está OK.

## O que falhou — e o diagnóstico

```
  L= 32  M = 0.8456  0.8528  0.8076  0.7200  0.6783
  L= 48  M = 0.8959  0.8148  0.4407  0.7214  0.5975
  T =      0.30    0.45    0.60    0.75    0.85
```

$M$ **não** decresce monotonicamente com $L$ em $T = 0{,}30$ e $T = 0{,}75$:
$M(48) = 0{,}8959 > M(32) = 0{,}8456$. Isso é fisicamente impossível com
Mermin–Wagner.

**Meu primeiro diagnóstico estava errado.** Achei que fosse o passo de
proposta $\delta$. Medi:

```
delta=0.5,  900 sweeps -> M = 0.7535, 0.3609, 0.3832   (caótico)
delta=1.2,  900 sweeps -> M = 0.8578, 0.8571, 0.8597   (estável)
delta=2.5,  900 sweeps -> M = 0.8284, 0.6838, 0.7096   (caótico)
```

Parecia conclusivo. Troquei o default e **os números não mudaram** — porque o
$\delta$ não era a causa. A instabilidade voltou igual.

**O diagnóstico correto:** com 8 réplicas em $L=32$, $T=0{,}30$:

```
M = 0.4675, 0.1157, 0.7429, 0.8866, 0.6080, 0.6998, 0.6914, 0.8987
média 0.6388   desvio 0.2536   faixa [0.1157, 0.8987]
```

Distribuição **bimodal**, não ruído gaussiano: cada réplica cai num setor
diferente. Com 3000 sweeps: `0.9048, 0.0937, 0.9062, 0.8993, 0.9031` — o
mesmo. **Mais sweeps não resolve.**

Isto é o modo lento de Goldstone e os vórtices: em $T \lesssim T_{\text{BKT}}$
o tempo de autocorrelação do Metropolis local cresce rápido com $L$ e o
sistema não visita as configurações relevantes. É a **mesma classe de erro** do
`docs/23` (Metropolis preso em $T_c$ do Ising), mas aqui o remédio — cluster de
Wolff — não existe pronto para $O(2)$.

## O resultado numérico, reportado como falha

```
T      eta_lit   slope_med   -eta/2    erro
0.30    0.0477    -0.0426    -0.0239   0.0187
0.45    0.0716    -0.0556    -0.0358   0.0198
0.60    0.0955    -0.2948    -0.0477   0.2471
0.75    0.1194    -0.0866    -0.0597   0.0269
0.85    0.1353    -0.1417    -0.0676   0.0741

média do erro = 0.0773    pior = 0.2471
```

Eixo $\eta$ recuperado vs $T$: o ajuste dá $\eta = 0{,}340\,T + 0{,}048$,
quando a teoria pede $\eta = 0{,}159\,T$. **O coeficiente sai 2,1× errado.**

Não vou "consertar" isso escolhendo janelas até achar um número bonito — foi
exatamente o erro que o `docs/24` documentou. O resultado é: **com Metropolis
local e este orçamento de sweeps, o expoente de BKT não é mensurável aqui.**

## O que fica estabelecido

1. **O instrumento tem um pré-requisito que os testes anteriores não
   exerciam:** amostragem descorrelacionada do observável. Em Ising/Potts-3
   isso foi obtido com Wolff; em $O(2)$ perto de $T_{\text{BKT}}$, não.
2. **Violação de monotonicidade em $L$ é um detector de amostragem ruim** —
   mais útil que olhar o resíduo do ajuste, e foi o que pegou o problema.
   Vira a regra R17.
3. **"Mais sweeps" não é remédio para modo lento.** O teste com 3000 sweeps
   deu o mesmo padrão bimodal que 900. O remédio é mudar o algoritmo de
   amostragem, não o orçamento.

## O que NÃO fica estabelecido

* Nada sobre $\eta(T)$ do XY. Não medi.
* Nada sobre a capacidade do detector de distinguir "variação contínua" de
  "mistura discreta" — que era a pergunta P21 e continua **aberta**.
* Não é evidência contra o instrumento: os sistemas onde ele foi calibrado
  (classes discretas) continuam válidos. É evidência de que ele **não foi
  calibrado para famílias contínuas**, e que testar isso exige melhor
  amostragem do que a que tenho.

## Próximo passo real, se for retomar

Cluster de Wolff para $O(2)$ (embedding de Wolff com reflexão em espelho) ou
algoritmo de Swendsen–Wang com ângulo contínuo. Sem isso, qualquer número de
$\eta$ deste modelo é ruído de amostragem vestido de física.

---

Arquivo: `omega_xy_bkt.py`, `results/xy_bkt.json`.

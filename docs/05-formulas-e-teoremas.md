# 05 — Fórmulas e Teoremas

Registro de toda fórmula que entra no projeto, com status de verificação e interpretação física.

Legenda: **[P]** provado em Lean 4 neste projeto · **[E]** verificado experimentalmente por execução
numérica · **[L]** apenas da literatura.

---

## 1. Métrica de Schwarzschild — dilatação temporal

$$g_{tt} = 1 - \frac{r_s}{r}, \qquad r_s = \frac{2GM}{c^2}$$

Forma adimensional usada: $\displaystyle f(r) = \sqrt{1 - \frac{r_s}{r}}$, com $r_s \approx 2{,}998$ km
para $M = M_\odot$ ($r_s = 2{,}953$ m × ... na verdade $r_s^\odot = 2{,}953$ km; usar valor exato como racional).

### Teoremas [P] — arquivo `lean/OmegaLeanProofs/Schwarzschild.lean`

| Teorema | Enunciado | Método |
|---|---|---|
| `cand_well_defined` | $\forall r_s, r:\ \exists y,\ f(r_s,r) = y$ | `⟨_, rfl⟩` |
| `div_contOn` | $r \mapsto r_s/r$ é contínua em $(r_s,\infty)$ | `ContinuousOn.div` + não-nulidade |
| `cand_continuous` | $f$ é contínua em $(r_s, \infty)$ | `ContinuousOn.sqrt` + `sub` |
| `cand_pos` | $r_s < r \Rightarrow f(r_s,r) > 0$ | `Real.sqrt_pos.mpr` + `div_lt_one` |
| `cand_tendsto_one` | $\lim_{r\to\infty} f(r_s,r) = 1$ | `Tendsto.div_atTop` + `Tendsto.sqrt` |
| `cand_mono` | $r_s < a \le b \Rightarrow f(a) \le f(b)$ | `Real.sqrt_le_sqrt` + `div_le_div_of_nonneg_left` |
| `cand_zero_at` | $f(r_s,r_s) = 0$ | `field_simp` + `Real.sqrt_zero` |

**Interpretação física:**
- `cand_zero_at` = o horizonte de eventos: tempo próprio congela. Verificado formalmente.
- `cand_tendsto_one` = longe da massa, tempo próprio → tempo coordenado. Recupera o limite newtoniano.
- `cand_mono` = o poço gravitacional é monotônico: relógios mais fundos atrasam mais. Sem exceções.
- `cand_pos` = exterior do horizonte é uma região física (nenhuma raiz de número negativo).
- `cand_continuous` = não há salto na métrica fora do horizonte; a singularidade é só no horizonte.

**Observação importante:** todos esses teoremas são sobre a **forma funcional** da métrica, não sobre
a solução das equações de Einstein. Provar que $\sqrt{1-r_s/r}$ é monótona não prova que ela resolve
$R_{\mu\nu}=0$. Isso requer formalizar geometria diferencial — trabalho em aberto na Physlib.

---

## 2. Onda gravitacional — frequência no regime de inspiral

Forma correta (quase-circular, quadrupolo dominante):

$$f_{GW}(t) = \frac{1}{\pi}\left(\frac{5}{256}\right)^{3/8}\left(\frac{G\mathcal{M}}{c^3}\right)^{-5/8} t_c^{-3/8}$$

onde $t_c$ é o tempo até a coalescência e a **chirp mass** é

$$\mathcal{M} = \frac{(m_1 m_2)^{3/5}}{(m_1+m_2)^{1/5}}$$

Equivalente, em termos do tempo de coalescência restante:

$$\dot f_{GW} = \frac{96}{5}\pi^{8/3}\left(\frac{G\mathcal{M}}{c^3}\right)^{5/3} f_{GW}^{11/3}$$

**Status:** [L]. A forma do prompt original estava errada (usava $M$ total e expoente de $G/c^3$
incorreto) — ver doc 02, erro 4.

**Nota sobre descobribilidade:** a equação é uma lei de potência em $t_c$ e $\mathcal{M}$ com expoente
$3/8$ e $-5/8$. Regressão simbólica recupera expoentes racionais mal, porque `**` com expoente livre
gera explosão combinatória. Abordagem correta: buscar em espaço log-log, onde vira linear —
$\log f = a\log t_c + b\log\mathcal{M} + c$, e depois provar que $a = -3/8$ exatamente com Lean.

---

## 3. Casimir (pressão e energia por área)

$$\frac{E}{A} = -\frac{\pi^2 \hbar c}{720\, d^3}$$

**Verificado numericamente [E]:** PySR recuperou $-0{,}013707784 / d^3$ de 300 pontos ruidosos em 8,3 s
(loss 5,0e-15). Com $d$ em unidades arbitrárias, a constante ajustada absorve $\pi^2\hbar c/720$.
O **expoente $-3$** é o conteúdo físico e foi recuperado exatamente.

**Status Lean:** pendente. A propriedade interessante é a **negatividade** ($E/A < 0$, atração) e a
divergência em $d \to 0^+$. Ambas são prováveis com os templates do doc 04, adaptados a sinal negativo.

---

## 4. Ising 1D — função de partição

$$Z = \left(2\cosh(\beta J)\right)^N$$

Energia livre por sítio:

$$f = -\frac{1}{\beta N}\log Z = -\frac{1}{\beta}\log\left(2\cosh(\beta J)\right)$$

**Status:** [L]. Estratégia de descoberta: com $N$ fixo, $Z(\beta) = (2\cosh(\beta J))^N$ é
$\exp(N \log(2\cosh \beta J))$ — PySR precisa de `cosh`, `log`, `exp` simultaneamente e tende a
encontrar formas equivalentes de alta complexidade. Melhor: fixar $N=1$ e descobrir $Z = 2\cosh(\beta J)$,
depois provar em Lean que $Z^N$ preserva as propriedades.

---

## 5. Oscilador harmônico quântico

$$\psi_n(x) = \frac{1}{\sqrt{2^n n!}}\left(\frac{m\omega}{\pi\hbar}\right)^{1/4} H_n\!\left(\sqrt{\tfrac{m\omega}{\hbar}}\,x\right) e^{-\frac{m\omega x^2}{2\hbar}}$$

**Status:** [L]. **Problema sério para regressão simbólica:** $n$ é inteiro, não variável contínua.
PySR trata $n$ como feature contínua e vai interpolar valores não-inteiros de $H_n$, que não existem.
O benchmark como escrito é **mal-posto**.

**Correção:** fixar $n$ (ex.: $n=2$) e descobrir $\psi_2(x)$ como função só de $x$. Aí é um problema
legítimo de SR. Fazer um benchmark por $n$.

---

## 6. Termodinâmica de informação

### Landauer
$$W_{\min} = k_B T \ln 2 \quad \text{por bit apagado}$$

### Segunda lei generalizada com feedback
$$W_{\text{ext}} \le \Delta F + k_B T\, I(X;\hat X)$$

onde $I$ é a informação mútua entre o estado real $X$ e a medição $\hat X$.

**Status:** [L]. Correção crítica ao prompt original, que reportava $I = 1{,}002$ bits para
1 bit binário (impossível) e $\eta = 0{,}997$ (sintoma de estimador circular). Ver doc 02, erro 5.

### Entropia de Bekenstein-Hawking
$$S_{BH} = \frac{k_B A}{4\ell_P^2}, \qquad \ell_P = \sqrt{\frac{\hbar G}{c^3}}$$

### Temperatura de Hawking
$$T_H = \frac{\hbar c^3}{8\pi G M k_B}$$

**Relação com Landauer** (Reeb-Wolf, arXiv 2608.12810): o custo mínimo de apagar 1 bit na
temperatura de Hawking é
$$E_{\text{erase}} = k_B T_H \ln 2 = \frac{\hbar c^3 \ln 2}{8\pi G M}$$

Para um buraco negro solar: $T_H \approx 6{,}17\times10^{-8}$ K →
$E \approx 5{,}9\times10^{-31}$ J. Isso é **mensurável apenas em princípio**; nenhum experimento
atual chega perto. Registrar como fronteira, não como resultado.

---

## 7. Espectro de Floquet

Operador de evolução de um período:
$$\hat U_F = \mathcal{T}\exp\left(-i\int_0^T \hat H(t)\,dt\right)$$

Autovalores $\lambda_k = e^{-i\varepsilon_k T}$; as **quasi-energias** $\varepsilon_k$ definem a
estrutura de bandas temporais.

**Critério de DTC:** dois quasi-energias separadas por exatamente $\pi/T$ (mod $2\pi/T$), com
estados correspondentes macroscopicamente distintos e protegidos por simetria.

Verificado [V] que QuTiP calcula isso (`floquet_modes` → 4 quasi-energias para 2 spins), mas a
detecção automática de "paridade $\pi$" precisa de tolerância numérica e cuidado com
$2\pi$-aliasing. Implementação pendente.

---

## 8. Trabalho em aberto

| Fórmula | O que falta |
|---|---|
| LIGO | Reescrever em log-log e formalizar o expoente |
| Casimir | Provar negatividade e divergência em $d\to0^+$ |
| Ising | Descobrir $Z=2\cosh(\beta J)$ e provar manutenção sob $Z^N$ |
| Floquet | Detecção robusta de paridade $\pi$ com tolerância |
| Buckingham Pi | Integrar a formalização de 2509.13142 ao pipeline |
| Schwarzschild 3D | Formalizar que resolve $R_{\mu\nu}=0$ (requer geometria diferencial) |

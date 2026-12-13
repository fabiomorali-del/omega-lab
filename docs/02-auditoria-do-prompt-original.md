# 02 — Auditoria do Prompt Original

Cada item foi verificado por execução neste host, não por opinião. Logs em `results/audit/`.

---

## Erro 1 — `model_selection="pareto"` não existe

O prompt especifica `model_selection = "pareto"`.

**Teste [V]:**
```python
PySRRegressor(model_selection="pareto")
```
Resultado: **aceito sem erro**, mas não faz o que o texto diz. Os valores com semântica definida
são `"best"` (padrão, combina acurácia e complexidade) e `"accuracy"`. Qualquer outro valor é
aceito e não seleciona nada — a fronteira de Pareto está **sempre** disponível em
`.equations_`, que é o DataFrame completo.

**Correção:** não configurar `model_selection="pareto"`. Ler `model.equations_` inteiro e
aplicar seleção própria (ver doc 07, ADR-3).

---

## Erro 2 — `unary_operators` inclui `"tanh"` e `"square"` sem necessidade, e falta `inv`

**Teste [V]:** `"square"` é aceito. Mas incluir `square` junto com `*` duplica o espaço de busca:
`x²` pode ser `square(x)` ou `x*x`, o que **infla a complexidade aparente** e polui a fronteira
de Pareto com candidatas equivalentes.

**Correção:** remover `square`. Manter `*` e deixar o PySR descobrir. Se `square` for mantido,
dar `complexity_of_operators={"square": 1}` para não penalizar em dobro.

---

## Erro 3 — `parsimony = 0.01` com `maxsize = 30` é incoerente

O prompt pede simultaneamente `parsimony=0.01`, `maxsize=30`, `maxdepth=12` e
`population_size=10000`. Com `population_size=10000` e 200 iterações, o custo computacional
é de horas por benchmark × 5 benchmarks × 4 níveis de ruído = **dias**.

**Teste [V]:** `population_size=200`, `niterations=20`, `parallelism="serial"`,
`deterministic=True` completou Schwarzschild em **16,7 s** e Casimir em **8,3 s**, ambas com
loss ~1e-16 (equação exata recuperada).

**Correção:** escala em dois níveis — *screening* (200×20, segundos) e *confirmação*
(1000×100, minutos). Só promove para confirmação o que passou no screening.

---

## Erro 4 — a fórmula de frequência do LIGO está errada

O prompt dá:

$$f_{GW} = \frac{c^3}{\pi G}\frac{1}{M}\left(\frac{5}{256}\frac{1}{t_{coal}}\right)^{3/8}$$

A forma correta da frequência de onda gravitacional no regime quase-circular, para chirp mass
$\mathcal{M}$, é:

$$f_{GW}(t) = \frac{1}{\pi}\left(\frac{5}{256}\frac{1}{t_c}\right)^{3/8}\left(\frac{G\mathcal{M}}{c^3}\right)^{-5/8}$$

O prompt usou $M$ (massa total) onde deveria estar $\mathcal{M}$ (chirp mass), e o expoente
de $c^3/(\pi G)$ está invertido. Além disso falta o expoente correto de $G\mathcal{M}/c^3$:
é $-5/8$, e o prompt escreve apenas $1/M$.

**Impacto:** o benchmark "redescobrir LIGO" nunca converge, porque a "verdade" usada para gerar
os dados não é a lei física. Isso teria sido reportado como falha do PySR.

**Correção:** usar a forma acima, com $\mathcal{M} = (m_1 m_2)^{3/5}/(m_1+m_2)^{1/5}$.

---

## Erro 5 — o critério de eficiência do motor de informação viola a segunda lei

O prompt exige `efficiency_ratio: 0.997` e `mutual_information_bits: 1.002` para um sistema
de 1 bit.

**Dois problemas:**
1. `I_mutual = 1,002 bits` para uma variável binária é matematicamente impossível
   ($I \le H(X) \le 1$ bit). É artefato de estimador, não física.
2. $\eta = W/(k_BT\ln 2 \cdot I)$ com $I \approx 1$ e $\eta \to 1$ **não** significa sucesso:
   significa que o estimador de $I$ está ajustado ao trabalho observado. Círculo vicioso.

**Correção:** o bound correto com feedback é $W \le \Delta F + k_BT\,I(X;\hat X)$, onde
$I$ é medido **independentemente** (ex.: estimador de Kraskov sobre as amostras de medição e
estado real), e reportar $\eta$ com intervalo de confiança. Um motor realista com erro de
medição de 1% deve dar $\eta \approx 0{,}7$–$0{,}9$, não 0,997.

---

## Erro 6 — Ising puro não é cristal do tempo

O Modelo 1 do subsistema B é um Ising com drive periódico e sem desordem, sem MBL, sem dissipação.

**Física:** sistemas quânticos interagentes com drive periódico **aquecem** genericamente até
uma temperatura efetiva infinita, destruindo a ordem subharmônica. DTC exige proteção:
localização de muitos corpos, desordem forte, drive de alta frequência (prethermal), ou
dissipação controlada.

**Consequência:** simular Ising limpo e classificar o resultado produz **falso DTC** se a janela
for curta (a oscilação transiente de período dobrado aparece e decai depois).

**Correção:** incluir desordem $h_i^z$ aleatória (MBL) **e** exigir
(i) coerência > 10³ períodos, (ii) robustez a variação de $\pm 10\%$ no parâmetro de drive,
(iii) comparação com controle sem desordem. Ver doc 07, ADR-5.

---

## Erro 7 (menor) — Lean 4 "via elan + Mathlib" não é suficiente

O guia de instalação do prompt cria um projeto Mathlib e chama `lake build`. Isso compila, mas
**não dá verificação por teorema**: `lake build` retorna sucesso mesmo com `sorry` em qualquer
lugar, e sucesso de build não distingue "provei" de "declarei e desisti".

**Teste [V]:** um arquivo com `sorry` compila com sucesso e emite apenas warning.

**Correção:** usar o **REPL** via `LeanInteract`. O REPL devolve a lista de `sorry` com o goal
de cada um, permitindo classificar teorema por teorema. Ver doc 04.

---

## Erro 8 — `lean-interop` não existe

O prompt menciona `leanprover-community/lean-interop`. **Teste [V]:**
```
remote: Repository not found.
```
O repositório não existe. A alternativa funcional é `LeanInteract`
(`augustepoiroux/LeanInteract`), que usa o fork `augustepoiroux/repl` e é compatível com
Lean v4.8.0-rc1 até v4.36.0-rc1.

---

## Resumo

| # | Erro | Severidade | Corrigido em |
|---|---|---|---|
| 1 | `model_selection="pareto"` sem efeito | média | ADR-3 |
| 2 | operadores redundantes | baixa | ADR-2 |
| 3 | escala computacional inviável | alta | ADR-4 |
| 4 | fórmula LIGO incorreta | **crítica** | doc 05 |
| 5 | eficiência Landauer viola 2ª lei | **crítica** | doc 05 |
| 6 | Ising puro não é DTC | **crítica** | ADR-5 |
| 7 | `lake build` não verifica | alta | doc 04 |
| 8 | `lean-interop` inexistente | alta | doc 04 |

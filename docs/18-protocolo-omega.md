# 18 — Protocolo OMEGA: como não se enganar ao descobrir uma lei

Esta é a parte que sobrevive a qualquer resultado específico. É a resposta
operacional à pergunta "como saber se o que eu achei é real?". Foi montada
errando, nesta sessão, e cada regra tem o preço anotado.

## As 16 regras (R1–R16; o número de regras cresce com o que se mede)

### R1 — Todo resultado tem um CONTROLE NEGATIVO ou não é resultado

Construa dados que **sabidamente não têm** a estrutura que você procura e
rode o mesmo pipeline. Se ele "encontra" lá, o achado é propriedade do
estimador.

Preço pago: no H24 o controle de potência com expoente aleatório deu
resíduo 7,5 contra 5,4e-05 do Planck — **140.000×**. Sem esse número, o
"5,4e-05" não significa nada.

### R2 — Meça o modelo VERDADEIRO nos mesmos dados e com o mesmo estimador

Se o modelo verdadeiro também "falha", o teto é do estimador, não da física.

Preço pago: o resíduo de Planck sem ruído em (α=3, β=1) deveria ser **zero
exato**. Deu 0,655. Isso não era limite da física — era a métrica medindo a
inclinação da função em vez da discordância entre curvas. Sem esse teste eu
teria publicado α = 2,85 como descoberta.

### R3 — Verifique a IDENTIFICABILIDADE antes da precisão

Antes de reportar um número com casas decimais, meça a faixa de valores que
o dado **não consegue separar**. Se a faixa for maior que os decimais
reportados, os decimais são ficção.

Preço pago: `α = 2,9988` (4 decimais) com largura de identificabilidade
0,012 significa que só o segundo decimal é real. E pior, o terceiro achado
do projeto mostra que **α nem é observável** sem calibração absoluta.

### R4 — Procure a literatura ANTES de chamar de novo

A cada resultado, buscar. O que se descobre quase sempre já existe em
algum lugar, e é melhor saber.

Preço pago: o H24 é reimplementação de Bhattacharjee-Seno (2001) +
autoScale.py (2009). O docs/15 foi escrito antes da busca; o docs/16
corrige. Nada foi apagado — a correção é o registro.

### R5 — Pergunte qual é o CALIBRE antes de perguntar qual é o número

Toda lei de escala tem simetrias que trocam expoentes sem mudar os dados.
Encontre-as, e separe o que é físico do que é convenção. Um expoente que
muda sob uma simetria dos dados não é uma medida.

Preço pago: `α → α+s, g → u^(−s)g` deixa os dados idênticos (2,2e-16). α é
convenção; β é físico.

### R6 — A conclusão tem de ser RECALCULADA a partir da tabela impressa

Não escrever a frase final do script a partir do que se esperava. Se a
conclusão não for derivável por código dos números impressos acima dela, o
script está mentindo — e nada falha, o que a torna a falha mais perigosa de
todas.

Preço pago: no `omega_superposition.py` eu escrevi *"resíduos iguais ao 4º
dígito"* imediatamente abaixo de uma tabela que mostrava `9,06e-07` e
`5,23e+00`. A conclusão estava no texto, não nos números. Corrigido em
`docs/19`, e a sentença foi substituída por código que calcula a razão e a
imprime.

Regra operacional: toda afirmação numérica no fim de um script vem de
`print()` calculado sobre as variáveis, nunca de string literal.

### R7 — Num SVD, centre por COLUNA antes de chamar o resultado de "modo de erro"

A curva mestra $g(u)$ e **comum a todas as curvas**. Se você remove só a média
de cada linha (amplitude livre por curva), o SVD ainda vê a forma de $g(u)$ e a
reporta como se fosse o modo de erro.

Medido, três vezes: $\sigma_1 = 191$ com $\deltaeta = 0$ — um modo gigante
que não vinha de erro nenhum. O escalar $r = \mathrm{Var}_i(M[:,j])$ já era
imune (variância entre curvas não vê constante por coluna); o **espectro não
era**.

Correção: remover a média de cada coluna depois de remover a de cada linha.

```python
M = M - M.mean(axis=1, keepdims=True)   # amplitude livre por curva
M = M - M.mean(axis=0, keepdims=True)   # curva mestra comum  <-- faltava
```

Sintoma de que faltou: modo dominante com amplitude grande e $\delta = 0$.

### R8 — Avalie um gate só com casos E biblioteca congelados

Se a biblioteca de famílias muda entre duas rodadas, o número medido não é
do gate: é da diferença entre as bibliotecas. "Falso positivo" e "ainda não
sei representar" são coisas distintas, e olhar a mesma tabela confunde as
duas.

Preço pago: um A/B do falso positivo deu 88,7% de "falso positivo" no pool
histórico, dos quais 47 de 56 eram `tanh`/`atan` — famílias que hoje **estão**
na biblioteca. O número estava medindo a evolução da biblioteca, não o gate.
Registrado em `docs/21`.

### R9 — Compare partições, não rótulos

Rotular grupos como 0/1 é arbitrário, e um empate (5-5) não tem minoria.
Comparar `labels == [0]*5+[1]*5` dá **falso negativo** mesmo quando a partição
está exatamente certa. Compare a partição: existe bijeção entre os rótulos
estimados e os verdadeiros?

Preço pago: P6 apareceu como "NAO confirmada" com a partição correta, só
porque o estimador rotulou o grupo oposto como 0.

### R10 — Elemento invariante ao parâmetro testado sai da classificação

Se $\ln T_i = 0$, então $z_i = \beta_i \ln T_i = c$: a curva é **invariante**
ao valor de $\beta_i$ e não pode ser classificada. Atribuí-la ao "grupo mais
próximo" infla o placar: medi um falso positivo disfarçado de acerto em P8
porque a curva $T=1$ caía sempre no grupo das diferentes.

Marque tais casos como indecidíveis (`-1`) e exclua-os do numerador **e** do
denominador.

### R11 — Antes de medir um expoente, verifique a descorrelação

Monte Carlo em ponto crítico tem tempo de autocorrelação $	au \sim L^{z}$ com
$z pprox 2{,}17$. Para $L=64$ isso dá $	au pprox 7000$ sweeps. Rodar
8000 sweeps **no total** (equilíbrio incluso) e chamar de amostra é medir o
estado inicial repetido.

Sintoma que denunciou, medido: $M = 0{,}6498$ ($L{=}32$), $0{,}6462$
($L{=}48$), $0{,}6448$ ($L{=}64$) — quase constante, quando devia cair como
$L^{-1/8}$. O expoente saiu 31% errado. Com Wolff: $-0{,}1265$ contra
$-0{,}1250$ teórico (1,2%).

Regra: se o observável quase não muda entre os maiores tamanhos, suspeite de
amostragem correlacionada antes de suspeitar da física.

### R12 — Um controle só vale se for FORTE

Resíduo pequeno não é evidência se o controle também é pequeno. Medi resíduo
$9{,}2	imes10^{-6}$ com controle $6{,}9	imes10^{-5}$: fator 7,5×, e o ajuste
estava **errado** ($T_c=2{,}10$, $
u=3{,}35$).

O controle tem de vir de um modelo que **não pode** explicar os dados. Se ele
explica quase tão bem quanto o modelo testado, o teste não separa nada — e o
número absoluto do resíduo é irrelevante.

### R13 — Mais rede grande pode PIORAR a medida

Incluir $L = 48, 64$ no Potts-3 levou a inclinação de $-0{,}1295$ (erro
0,0039) para $-0{,}169$ (erro 0,035) — 9× pior. Motivo: em $T_c$ a
autocorrelação cresce com $L$ e os tamanhos grandes ficam com amostra
correlacionada, enquanto os pequenos descorrelacionam.

O critério da janela de tamanhos não é "o maior que o host aguenta", é "o
maior em que a amostra ainda descorrelacionou". Varra a série de $L$ e olhe
a convergência do expoente; descarte o topo da série se ele não estabiliza.

### R14 — Antes de ajustar um colapso, verifique a SOBREPOSIÇÃO

O resíduo de colapso exige que as faixas da variável de escala
$x = (T-T_c)L^{1/\nu}$ das diferentes redes se cruzem. Se não se cruzam, o
resíduo é `inf` — e `nan`/`inf` disfarçado de "ajuste ruim" esconde um erro de
desenho, não de modelo.

Medido: com $L = 8..32$ e janela de $T$ de meia-largura $dT \le 0{,}08$ em
torno de $T_c$, **20 de 20 réplicas deram `inf`**. Em $dT = 0{,}12$ a mesma
configuração funciona e dá erro de 2–4%.

Checagem de uma linha, antes de qualquer ajuste:

```
lo = max_T(L_min) ... hi = min_T(L_max)   # faixa comum de x
se hi <= lo: a janela não permite colapso — alargue dT ou reduza L_max
```

### R15 — Nunca teste um detector com dados sintéticos sem ruído

Medido: com $\Deltaeta = 0$ (uma lei só) e ruído **zero**, o detector de duas
leis reporta duas leis em **100%** dos casos (forma `exp`). Com um fio de ruído
($10^{-4}$) o falso positivo cai a **0%**.

Mecanismo: sem ruído, o modelo de um grupo deixa resíduo de discretização e o
de dois grupos tem liberdade para zerar esse resíduo repartindo as curvas.
Dois grupos sempre podem reproduzir melhor qualquer conjunto finito. O ruído
real impõe um piso que nenhuma partição remove, e é esse piso que faz o
critério discriminar.

Corolário: desempenho medido em dados sem ruído **não prediz** desempenho em
dados reais — pode ser o oposto.

### R16 — Um par de casos não é uma lei de discriminação

O `docs/22` afirmou "o ganho é o discriminante" a partir de UM par (gradiente
1,7× vs duas populações $10^4	imes$). Varrendo $\Deltaeta$ e ruído em 288
execuções, as distribuições **se sobrepõem**: duas leis com ganho 1,09×,
uma lei com ganho até 2,13×.

Antes de chamar um número de discriminante, varra a família inteira de casos
e mostre as duas distribuições lado a lado.

### R17 — Monotonicidade violada é detector de amostragem, antes de ser física

Se um observável que **tem** de ser monôtono num parâmetro (M decresce com L
sem magnetização espontânea; M decresce com T) não é, a hipótese de trabalho é
**amostragem**, não descoberta.

Medido no XY 2D (`docs/25`): $M(48) = 0{,}8959 > M(32) = 0{,}8456$ em
$T = 0{,}30$, o que Mermin–Wagner proíbe. A causa era distribuição **bimodal**
entre réplicas (8 sementes: $0{,}1157$ a $0{,}8987$), não ruído.

Três coisas que este caso ensinou:

* **Antes de reportar o ajuste, imprima as réplicas.** Um desvio entre
  sementes da ordem do próprio sinal significa que a média não é uma medida.
* **"Mais sweeps" não cura modo lento.** 900 e 3000 sweeps deram o mesmo
  padrão bimodal. O remédio é mudar o algoritmo (cluster), não o orçamento.
* **Uma correção que não muda os números não era a correção.** Troquei o passo
  de proposta convencido de ter achado a causa; os valores saíram idênticos.

## O teste de aceitação em seis perguntas

Antes de escrever "descobrimos":

1. **Controle negativo**: rodei o pipeline em dados que não têm a estrutura?
   O que ele achou lá?
2. **Modelo verdadeiro**: rodei o verdadeiro nos mesmos dados, com o mesmo
   estimador? Deu o número certo?
3. **Calibre**: existe transformação que troca o parâmetro sem mudar os
   dados? Qual é o parâmetro invariante?
4. **Identificabilidade**: qual a faixa que o dado não separa? É menor que
   os decimais que vou reportar?
5. **Literatura**: procurei? O que achei? O que sobrou de nosso?
6. **A conclusão é derivável?**: recalcule a frase final por código a partir
   da tabela. Se não fechar, a frase está errada — não os números.

Se qualquer resposta for desconfortável, o resultado não está pronto. Se
todas forem, ele ainda pode estar errado — mas o erro não será por
negligência.

## Anti-padrões observados nesta sessão

| anti-padrão | sintoma | conserto |
|---|---|---|
| **métrica que mede a função, não a discordância** | resíduo não vai a zero no caso exato | interpolar na mesma grade antes de comparar |
| **grade grossa + refino coordenado** | erro residual de 5% que não melhora com mais níveis | método que anda na diagonal (Nelder-Mead) |
| **medida saturada pela própria janela** | valor constante (0,7071) em todos os casos | usar limiar relativo ao próprio mínimo |
| **convenção confundida com lei** | expoente com 4 decimais que não é observável | achar a simetria de calibre primeiro |
| **"melhorou o ajuste" como evidência** | qualquer modelo complexo melhora o ajuste | comparar com nulo da mesma complexidade |

O último é o mais perigoso e o mais comum. A defesa é sempre a mesma:
**gerar dados onde a resposta é conhecida e ver se a máquina mente.**
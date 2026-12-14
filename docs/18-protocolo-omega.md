# 18 — Protocolo OMEGA: como não se enganar ao descobrir uma lei

Esta é a parte que sobrevive a qualquer resultado específico. É a resposta
operacional à pergunta "como saber se o que eu achei é real?". Foi montada
errando, nesta sessão, e cada regra tem o preço anotado.

## As cinco regras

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
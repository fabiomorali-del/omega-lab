# 06 — Hipótese OMEGA-1: o que é testável e o que é folclore

A hipótese original, verbatim:

> *"A entropia de Bekenstein-Hawking de um buraco negro pode ser interpretada como a capacidade
> máxima de armazenamento de informação em um cristal do tempo quântico, com o limite de Landauer
> como ponte entre a termodinâmica clássica e a mecânica quântica."*

---

## 1. Avaliação honesta

Essa frase conecta três constantes que aparecem em três contextos diferentes:

| Objeto | Contexto | Aparece como |
|---|---|---|
| $S_{BH} = k_B A/4\ell_P^2$ | gravidade semiclássica | limite superior de entropia de uma região |
| $k_B T\ln2$ | termodinâmica de informação | custo de apagar um bit |
| DTC | matéria quântica fora do equilíbrio | fase com ordem temporal |

Não existe paper, argumento dimensional nem mecanismo proposto ligando o terceiro ao primeiro.
"Ambos têm entropia" não é uma ponte. É homonímia.

**Diagnóstico:** a hipótese, como escrita, não é falsificável. Nenhum experimento ou simulação
pode dizer "não". Portanto não é ciência ainda — é um programa de pesquisa.

---

## 2. O que é verdade e verificável hoje

### 2.1 Landauer ↔ gravidade: existe, e é publicado

**Reeb-Wolf para buracos negros com cabelo** (arXiv 2608.12810):
o custo de apagar 1 bit na temperatura de Hawking é $E = k_B T_H \ln 2$. Para métricas deformadas,
os autores derivam $r_H$, $T_H$, $S_{BH}$ e o custo de Landauer normalizado como função do
parâmetro de decoupling. Resultado: cabelo gravitacional **reduz** $T_H$ e reduz o custo mínimo
de apagar.

**Landauer em universo FRW** (arXiv 2611.18879): combinam Landauer com termodinâmica do horizonte
aparente. Para expansão não-phantom, o calor mínimo para apagar 1 bit **decresce** enquanto o
conteúdo informacional do horizonte **cresce**.

→ Esses dois são a ponte real entre termodinâmica de informação e gravidade.
Nenhum deles envolve cristais do tempo.

### 2.2 Cristais do tempo ↔ informação: existe, e é mais concreto

- **Memória de fase em DTC dissipativo de Rydberg** (arXiv 2611.35416): a fase temporal sobrevive
  a interrupção da excitação em escala de microssegundos. Isso é **armazenamento de informação
  em ordem temporal**, medido.
- **Correção de erro local prolonga memória de tempo-cristal** (arXiv 2610.18124).
- **Dephasing-powered autonomous quantum engine with time-crystalline work cycles**
  (arXiv 2611.30747): um DTC dissipativo **alimenta** um motor quântico. Sem drive externo.

→ Aqui está a conexão DTC → motor de informação, que é o que o subsistema C do OMEGA realmente
pode simular e que **tem respaldo na literatura de 2026**.

### 2.3 A ponte que falta

Ninguém ligou a **capacidade de armazenamento de um DTC** com a **área de um horizonte**.
Isso porque são grandezas de naturezas diferentes: uma é bits por sítio × tempo de coerência,
a outra é bits por área de Planck. Compará-las exige uma analogia de horizonte (sistema com
horizonte acústico/óptico análogo), não um buraco negro real.

---

## 3. Reformulação testável (OMEGA-1')

Substituir a hipótese por uma que pode dar "não":

> **OMEGA-1':** Em um sistema com horizonte análogo (fluxo transônico, condensado com horizonte
> acústico), a capacidade de armazenamento coerente de informação de uma fase com ordem temporal
> subharmônica é limitada por uma quantidade que escala com a área do horizonte na mesma
> proporção que a entropia de Bekenstein-Hawking escala com a área.

Essa versão **pode ser falsificada**: se a capacidade escalar com o volume, ou com o comprimento,
ou não escalar de forma alguma, a hipótese morre para essa classe de sistemas.

### Como testar (concreto)

1. **Definir capacidade** $C_{\text{DTC}}$: informação mútua entre a configuração inicial e o
   estado em $t$, maximizada sobre $t$, vezes o número de sítios. Unidade: bits.
2. **Construir família de horizontes análogos** parametrizada por "área" $A$ (ex.: tamanho da
   região ergoregion em um fluxo).
3. **Medir** $C_{\text{DTC}}(A)$ em simulação.
4. **Testar** se $C_{\text{DTC}} \propto A$ e, se sim, se o coeficiente tem relação com $1/4$
   em unidades naturais.
5. **Reportar o expoente com intervalo de confiança.** Se for 3/2 (volume), hipótese refutada.

### O que esse teste NÃO prova

Mesmo se $C_{\text{DTC}} \propto A$ com coeficiente $1/4$: isso mostra uma **analogia**, não que
gravidade é informação. Mostra que a mesma geometria aparece nas duas teorias — o que já é
interessante e publicável, mas não é "QM e gravidade são a mesma coisa".

Registrar esta distinção explicitamente no relatório. É o tipo de honestidade que separa
ciência de marketing.

---

## 4. Ordem de execução recomendada

| Passo | O que | Dependência | Valor |
|---|---|---|---|
| 1 | Implementar subsistema C com Landauer correto e $I$ estimado independentemente | nenhuma | alto — fecha erro 5 |
| 2 | Implementar subsistema B com desordem + rigidez (ADR-5) | nenhuma | alto |
| 3 | Conectar B→C: usar DTC como recurso de memória para motor | 1, 2 | **alto — replicação de 2611.30747** |
| 4 | Definir e medir $C_{\text{DTC}}$ | 2 | médio |
| 5 | Horizonte análogo e teste de escala | 4 | especulativo |

Passo 3 é o ponto onde o OMEGA pode produzir algo novo: replicar e depois **estender** o resultado
do motor com ciclos trabalho time-cristalinos. Isso é ciência incremental legítima, ao contrário
de "provar a ponte QM-gravidade".

---

## 5. Formulações que devem ser evitadas

Frases que já apareceram em rascunhos e foram rejeitadas:

- ~~"A entropia de Bekenstein-Hawking é a capacidade máxima de armazenamento de um DTC"~~ —
  não há razão para igualdade, e as unidades não batem sem conversão arbitrária.
- ~~"O limite de Landauer é a ponte entre termodinâmica clássica e MQ"~~ — Landauer é
  termodinâmica estatística clássica com informação de Shannon. A ponte com MQ é a
  termodinâmica quântica de sistemas abertos, que é outra teoria (Lindblad, Davies).
- ~~"Cristais do tempo não gastam energia"~~ — falso. Consomem energia do drive; o que não
  fazem é dissipar energia líquida em regime estacionário. A ordem vem do drive.

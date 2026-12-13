# 08 — Evidência: fichas dos papers críticos

Só entra aqui paper que muda uma decisão do projeto. Cada ficha: o que diz, o que muda, o que não prova.

---

## Sr-1 · LLM-SRBench — arXiv 2504.10415 (ICML 2025 Oral)

**Achado:** 239 problemas desenhados contra memorização. Melhor sistema: **31,5%** de acurácia
simbólica. Curva de erro cai abruptamente em problemas Feynman clássicos — assinatura de memorização.

**Muda:** benchmarks famosos não medem descoberta. Criar separação calibração/descoberta (ADR-7).

**Não prova:** que LLMs são inúteis — só que os benchmarks anteriores inflavam.

---

## Sr-2 · DDEP — arXiv 2611.38355

**Achado:** reranker pós-hoc testado em 100 runs SRBench, **sem ganho agregado** sobre PySR.
**49 de 100** equações selecionadas por Pareto são impostoras.

**Muda:** ADR-3. Seleção precisa de teste de extrapolação e derivada de borda, não só Pareto.

**Não prova:** que Pareto é inútil — prova que é insuficiente sozinho.

---

## Sr-3 · Unidades — arXiv 2303.03192 e 2312.03612

**2303.03192** (Udrescu/DeLaFuente et al. linhas): SR guiada por restrições de unidades.
**2312.03612** (Φ-SO): análise dimensional **por construção** — só gera candidatas dimensionalmente válidas.

**Muda:** PySR tem suporte nativo (`X_units`/`y_units`) [V]. Ativar por padrão em todos os benchmarks
com unidades conhecidas.

**Limitação:** penalidade aditiva ≠ restrição por construção. Φ-SO é mais forte, mas exige RL próprio.

---

## Sr-4 · Análise dimensional em Lean — arXiv 2509.13142

**Achado:** formalização completa em Lean 4. Dimensões como mapeamento base→expoentes formando
**grupo abeliano**. Teorema de Buckingham Pi implementado. Exemplo do potencial de Lennard-Jones
com prova de consistência dimensional e da lei de força.

**Muda:** é o caminho para "consistência dimensional **provada**" em vez de "checada por penalidade".
Integrar ao pipeline Lean.

**Não prova:** que é prático para expressões grandes — o paper demonstra em Lennard-Jones, que é simples.

---

## Sr-5 · Padrão exponencial de operadores — arXiv 2408.11065

**Achado:** frequência de operadores nas equações da física segue lei **exponencial** no rank,
com expoente estável em 3 corpora. Não é Zipf.

**Muda:** usar como prior. `complexity_of_operators` diferenciado em vez de uniforme. **Pendente.**

**Não prova:** causalidade — pode refletir hábitos dos físicos, não estrutura da natureza.
Os próprios autores levantam as duas hipóteses.

---

## Fo-1 · Lean vs tradução errada — arXiv 2610.08144

**Achado (crítico):** "Lean verification of AI autoformalisation does not guarantee correct
natural language". Se a tradução NL→Lean está errada, a prova é formalmente válida e
cientificamente falsa.

**Muda:** ADR-6. Round-trip numérico obrigatório antes de aceitar qualquer prova.

**Não prova:** que autoformalização é impossível — prova que precisa de validação da tradução.

---

## Fo-2 · LeanPhysBench — arXiv 2510.26094

**Achado:** 200 problemas de física universitária em Lean 4. Melhores: DeepSeek-Prover-V2-7B **16%**,
Claude-Sonnet-4 **35%**. PhysLib melhora performance em **11,75%**.

**Muda:** expectativa calibrada. Formalizar física é muito mais difícil que matemática.
Não prometer "prova automática" de nada não-trivial. Usar PhysLib.

**Não prova:** que humanos não conseguem — os problemas são de nível universitário,
e a barreira é de engenharia de prova, não de física.

---

## Fo-3 · Physlib

**Estado:** 961★, Lean v4.35.0, Apache 2.0. Sublibs: PhyslibAlpha (revisão leve, para contribuições
em escala), QuantumInfo (teoria da informação quântica). Sítio: physlib.io.

**Muda:** destino natural das nossas provas de física. Contribuir de volta em vez de manter
biblioteca privada.

**Atenção:** Physlib está em v4.35.0; nosso projeto em v4.33.1. Migrar exige revalidar tudo.

---

## Tc-1 · Discrete time liquids — arXiv 2610.30266

**Achado:** nova forma de ordem espaço-temporal com coerência temporal de **curto alcance**.

**Muda:** "DTC vs trivial" é dicotomia falsa. Classificador precisa de mais categorias
(incluindo `TIME_LIQUID`). ADR-5.

---

## Tc-2 · Dynamical freezing — arXiv 2611.17333

**Achado:** drive anti-unitário periódico estabiliza DTC por congelamento dinâmico. Magnetização
vira operador conservado emergente; quasi-energias em pares exatos. **Cadeia infinita, sem
decaimento detectável.**

**Muda:** este é o mecanismo mais robusto de 2026. Melhor ponto de partida para o subsistema B
do que MBL com desordem.

---

## Tc-3 · Memória de fase em DTC dissipativo — arXiv 2611.35416

**Achado:** fase temporal de DTC de Rydberg (temperatura ambiente) sobrevive a interrupção da
excitação em escala de microssegundos.

**Muda:** é **armazenamento de informação em ordem temporal**, medido experimentalmente.
Base concreta para o link B→C.

---

## Tc-4 · Motor quântico com ciclos trabalho time-cristalinos — arXiv 2611.30747

**Achado:** dephasing local (normalmente ruído) **alimenta** um motor quântico. Sem drive periódico
externo, o sistema se auto-organiza em ciclo trabalho time-cristalino que entrega potência
sustentada e reprodutível via ressonador LC.

**Muda:** é o alvo do passo 3 do doc 06 — a integração B→C que tem respaldo na literatura.

**Não prova:** que o motor bate o limite de Landauer; trata de potência, não de eficiência de
apagamento.

---

## La-1 · Mpemba quântico em apagamento — arXiv 2608.16254

**Achado:** estados iniciais quânticos fora do equilíbrio reduzem o custo finito-no-tempo de
apagamento. Bound modificado: excesso de dissipação escala **quadraticamente** com a projeção
no modo de relaxação mais lento do Liouvillian. Condição suficiente de Mpemba-Landauer provada.

**Muda:** o motor do subsistema C deve testar estados iniciais não-térmicos. É uma alavanca
gratuita de eficiência.

**Não prova:** que viola Landauer — prova que se aproxima do limite mais rápido.

---

## La-2 · Transdução completa de informação em energia livre — arXiv 2612.04599

**Achado:** motor de Szilard que transduz **100%** da informação adquirida em energia livre
gravitacional armazenada, com **custo de trabalho direto zero**. Conta gota browniana
superamortecida em armadilha harmônica $d$-dimensional.

**Muda:** é o desenho de referência para o subsistema C. Melhor que o demônio de Maxwell
genérico do prompt.

**Não prova:** implementação física — é design teórico.

---

## La-3 · Landauer e horizonte em FRW — arXiv 2611.18879

**Achado:** calor mínimo para apagar 1 bit **decresce** com a expansão (não-phantom) enquanto
o conteúdo informacional do horizonte **cresce**.

**Muda:** é a ponte informação-gravidade que **existe** (ver doc 06 §2.1).

---

## La-4 · Reeb-Wolf para buracos negros com cabelo — arXiv 2608.12810

**Achado:** custo de Landauer normalizado como função do parâmetro de decoupling, comprimento
de cabelo e carga efetiva. Cabelo reduz $T_H$ e o custo mínimo de apagar.

**Muda:** referência para qualquer afirmação do OMEGA sobre Landauer perto de horizonte.

---

## Mec-1 · MechBench — arXiv 2609.35515

**Achado:** separa **lei fenomenal** de **mecanismo**. Sondas de mecanismo testam consequências
internas não inferíveis da lei. Variantes "não-familiares" construídas para reduzir memorização.

**Muda:** critério de sucesso do subsistema A. Recuperar a equação não basta; tem que recuperar
o mecanismo. **Isto é mais duro e mais honesto.**

---

## Mec-2 · Sobolev Novelty — arXiv 2609.32597

**Achado:** mede se um **termo individual** adiciona estrutura nova, via assinatura de Sobolev
(valores + derivadas exatas).

**Muda:** filtro de complexidade. Em vez de penalizar complexidade total, penalizar termos
que não contribuem. **Pendente de implementação.**

---

## Mec-3 · SCOPE / ClosureBench — arXiv 2610.18938

**Achado:** conjectura-guiada, múltiplos agentes perseguem conjecturas concorrentes e trocam
evidência; consolidação em relatório ligando modelos, conclusões e evidência.

**Muda:** arquitetura do orquestrador. Um agente que só refina expressões não chega a mecanismo.
**Pendente.**

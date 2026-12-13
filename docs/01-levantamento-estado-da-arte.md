# 01 — Levantamento do Estado da Arte

Varredura realizada em 2026-12-13. Fontes: arXiv API (170+ abstracts lidos), arXiv search (74 resultados
com abstract completo), GitHub (40+ repositórios), documentação oficial (PySR, QuTiP, LeanInteract, Physlib).
Dados brutos em `docs/arxiv/` e `docs/src/`.

Legenda: **[V]** = validado neste host por execução · **[L]** = leitura apenas.

---

## 1. Regressão simbólica — o que existe

### 1.1 Os motores

| Projeto | Stars | Estado | O que importa para o OMEGA |
|---|---|---|---|
| **PySR** 2.7.3 | 4336 | ativo, 2026-12 | Nosso motor. Backend Julia `SymbolicRegression.jl` (823★). **Suporta unidades físicas nativamente** [V] |
| **Operon / pyoperon** | 85 (py) | ativo | GP em C++ com NSGA-II. Ganhador do GECCO'22. Alternativa se PySR travar em alta dimensão |
| **PySINDy** 2.x | 1936 | ativo | Identificação esparsa de EDO/EDP. Complementar: PySR acha `f(x)`, SINDy acha `dx/dt = f(x)` |
| **gplearn** | 1903 | parado em API de 2018 | Baseline histórico. Não usar em produção |
| **SISSO** | 384 | ativo | Compressed sensing + SR. Forte em materiais |
| **PSE / PSRN** | — | Nature Comput. Sci. 2025 | Enumeração simbólica paralela em GPU. Rápido em espaços pequenos |
| **AI Feynman 2.0** | — | NeurIPS 2020 | Decomposição por modularidade de grafo. Ainda o melhor em equações Feynman |
| **Φ-SO** | — | ICLR 2023 | Otimização simbólica **fisicamente restrita por construção**: só gera candidatas dimensionalmente válidas |

### 1.2 O problema que todos admitem: memorização

**LLM-SRBench** (arXiv 2504.10415, ICML 2025 Oral) construiu 239 problemas desenhados para
não serem memorizáveis por LLM. Resultado: **o melhor sistema atinge 31,5% de acurácia simbólica.**
Os autores mostram que em problemas Feynman clássicos a curva de erro cai abruptamente —
assinatura de memorização, não de descoberta.

**Consequência para o OMEGA:** usar os 5 benchmarks do prompt original (Schwarzschild, LIGO, oscilador
harmônico, Casimir, Ising) como *calibração* é legítimo, mas **não é evidência de descoberta**. São
equações que qualquer LLM já viu. Precisamos de benchmarks held-out: LSR-Synth, MechBench, SysBio-SR.

### 1.3 O problema dos "impostores de Pareto"

**arXiv 2611.38355 (DDEP)** — resultado desconfortável e diretamente relevante:
testaram um reranker pós-hoc em 100 runs de SRBench e **não houve ganho agregado sobre o PySR**
(60% dos runs com R²_out > 0,5 em ambos). Pior: **49 de 100 equações selecionadas pela fronteira
de Pareto são "impostoras"** — parecem ótimas pelos critérios convencionais mas representam mal os dados.

Isso valida a regra 3 do prompt original: *nenhuma equação é aceita porque parece bonita*.
A fronteira de Pareto sozinha não basta.

### 1.4 Novidade estrutural e mecanismo

- **Sobolev Novelty** (2609.32597): mede se *um termo individual* adiciona estrutura nova, usando
  assinatura de Sobolev (valores + derivadas exatas). Ataca o problema de termos redundantes.
- **MechBench** (2609.35515): separa *lei fenomenal* (o que se observa) de *mecanismo* (o que gera).
  Sondas de mecanismo testam consequências internas que não são inferíveis só da lei.
- **SCOPE / ClosureBench** (2610.18938): conjectura-guiada. Múltiplos agentes perseguem conjecturas
  concorrentes e trocam evidência. Sai de "refinar expressões" para "testar conjecturas".

### 1.5 Unidades e dimensionalidade — o ponto crítico

Três linhas convergentes:

1. **PySR nativo** [V]: `fit(X, y, X_units=["kg", ...], y_units="kg * m / s^2")`, sintaxe
   DynamicQuantities.jl. Candidatas com dimensão errada recebem penalidade aditiva no loss.
   `dimensionless_constants_only=True` restringe constantes ajustadas. Marcador `[⋅]` = constante de
   unidade livre. **Testado neste host: aceita sem erro.**
2. **Φ-SO** (2312.03612): análise dimensional por construção, não por penalidade.
3. **Lean 4** (2509.13142): formalização completa da análise dimensional — dimensões como grupo
   abeliano, teorema de Buckingham Pi, exemplo Lennard-Jones com prova de consistência.
   → **É este o caminho para "consistência dimensional provada", não apenas checada.**

### 1.6 Padrão estatístico das leis da física

**arXiv 2408.11065**: a frequência de operadores nas equações da física segue **lei exponencial**
no rank (não Zipf). O expoente é estável em três corpora independentes. Os autores sugerem
explicitamente que isso é input para symbolic regression — um prior sobre quais operadores usar.
**Ação:** usar essa distribuição para enviesar a escolha de operadores no PySR em vez de tratar
todos como equiprováveis.

---

## 2. Verificação formal — o que existe

### 2.1 Infraestrutura

| Ferramenta | Estado | Uso |
|---|---|---|
| **Lean 4** v4.33.1 + Mathlib | instalado [V] | Provador. Cache de 8690 arquivos baixado |
| **LeanInteract** | instalado [V] | Interface Python → Lean REPL. Verificação **teorema por teorema** |
| **repl** (leanprover-community) | 244★ | Protocolo JSON stdin/stdout. `lake exe repl` |
| **Physlib** | 961★ | Biblioteca de física em Lean 4. `physlib.io`, Lean v4.35.0. Sublibs: PhyslibAlpha, QuantumInfo |
| **SciLean** | 558★ | Computação científica em Lean 4 |
| **Lean4Physics / LeanPhysBench** | arXiv 2510.26094 | 200 problemas de física universitária formalizados |

### 2.2 A notícia dura sobre dificuldade

**LeanPhysBench**: 200 problemas de física de nível universitário. Melhores resultados:
**DeepSeek-Prover-V2-7B = 16%**, **Claude-Sonnet-4 = 35%**.
Traduzir física para Lean é *muito* mais difícil que matemática. A própria PhysLib melhora
a performance em 11,75% — ou seja, ter a biblioteca importa.

### 2.3 A armadilha central — e ela é séria

**arXiv 2610.08144 — "Navier–Stokes lost in translation: Why Lean verification of AI
autoformalisation does not guarantee correct natural language"**

O ponto: se a tradução de linguagem natural → Lean estiver errada, **a prova é formalmente
válida e cientificamente falsa**. O verificador não sabe o que você *quis* dizer.

**Isso se aplica diretamente ao OMEGA**, na conversão PySR/sympy → Lean. Se `sqrt(1-rs/r)`
for traduzido como `sqrt(1-rs)*r` ou se o domínio for declarado errado, Lean prova um
teorema sobre a coisa errada e o pipeline reporta "VERIFICADA".

**Mitigação obrigatória (implementada neste projeto):**
1. *Round-trip test*: avaliar a expressão Lean numericamente em pontos de teste e comparar com
   a expressão sympy original. Se divergir → REJEITADA por erro de tradução, não por matemática.
2. Checagem de que a contagem de nós da AST e o conjunto de variáveis livres coincidem.
3. Declarar o domínio explicitamente e testar pontos dentro **e** fora dele.

Achado colateral relevante: **FormalScience** (2604.23002) faz autoformalização de ciência com
human-in-the-loop; **MerLean** (2602.16554) faz agente de autoformalização em quântica.

### 2.4 Formalização de física — o que já está feito

- **Análise dimensional** (2509.13142): grupo abeliano de dimensões, Buckingham Pi, Lennard-Jones.
- **Notação de índices tensoriais** (2411.07667): primeira implementação verificada em Lean 4,
  via teoria de categorias. Útil para RG.
- **Gravidade clássica** em Lean: projeto em andamento (iphysresearch).

---

## 3. Cristais do tempo

### 3.1 Status experimental (2026): consolidado

| Observação | Onde |
|---|---|
| DTC 2D com acoplamento Heisenberg anisotrópico | Nat. Commun. s41467-025-67787-1 |
| DTC 2D limpo em computador quântico digital | npj Quantum Inf. s41534-026-01193-3 |
| Múltiplos cristais do tempo em sistema driven-dissipative | Nat. Commun. s41467-025-64488-7 |
| Time rondeau crystal | Nat. Phys. s41567-025-03028-y |
| Cristal do tempo contínuo de estado sólido com relógio embutido | arXiv 2401.06246 |
| Cristal do tempo dissipativo de Rydberg com **memória de fase** | arXiv 2611.35416 |
| Space-glass time crystal | arXiv 2612.07639 |

### 3.2 Resultados teóricos que mudam o desenho

- **Discrete time liquids** (2610.30266): nova fase — coerência temporal de curto alcance.
  Ou seja: "DTC vs trivial" é uma dicotomia falsa. Há um espectro.
- **Dynamical freezing + drive anti-unitário** (2611.17333): magnetização vira operador conservado
  emergente; quasi-energias em pares exatos travam a resposta subharmônica. **Cadeia infinita sem
  decaimento detectável** — isso é muito mais forte que o DTC usual.
- **Ruído de medição limitado estabiliza DTC** (2611.12400): medição fraca contínua pode estabilizar
  a ordem. Contraintuitivo e útil.
- **Correção de erro local prolonga memória** (2610.18124): relevante para o subsistema C.
- **Não-markovianidade** (2611.21332): reservatório com tempo de correlação finito deixa imprint
  exato na dinâmica estroboscópica → witness experimental.

### 3.3 O que o prompt original erra aqui

O Modelo 1 do prompt ("Ising + pulso π periódico") descreve um sistema que **genericamente
aquece** e perde a ordem. DTC real precisa de uma das seguintes proteções:
localização de muitos corpos (MBL), desordem, drive de frequência alta, ou dissipação.
Listar um Ising limpo e esperar período dobrado estável vai produzir um falso negativo e,
pior, um `DTC_STABLE` falso se a janela de simulação for curta.

**Critério correto de aceitação:** tempo de coerência ≫ 10³ períodos **e** verificação de que a
resposta sobrevive a perturbação no parâmetro de drive (rigidez), não apenas oscilação transitória.

---

## 4. Motores de informação

| Resultado | Referência | Relevância |
|---|---|---|
| Landauer em regime de muitos corpos quânticos | Nat. Phys. s41567-025-02930-9 | Prova experimental recente |
| Vórtice supercondutor chega a 1 ordem de grandeza do limite | arXiv 2610.37753 | Realismo experimental |
| **Mpemba quântico em apagamento** | arXiv 2608.16254 | Estado mais quente apaga mais rápido e dissipa menos. Bound finito-no-tempo modificado |
| Transdução completa de informação em energia livre armazenada | arXiv 2612.04599 | Motor de Szilard com armadilha harmônica; 100% da informação vira energia gravitacional armazenada, custo de trabalho zero |
| Extração universal de sequências individuais | arXiv 2611.33984 | Bound: trabalho máx/símbolo = kT[ln\|X\| − H̄(x)], com H̄ = complexidade de Lempel-Ziv |
| Reeb-Wolf: Landauer para buracos negros com cabelo | arXiv 2608.12810 | **Ponte direta com OMEGA-1** |
| Apagamento de Landauer e informação de horizonte em universo em expansão | arXiv 2611.18879 | **Ponte direta com OMEGA-1** |

### Correção de física no prompt original

O prompt afirma que a eficiência de 99,7% "atinge o limite de Landauer". Errado por construção:
η = W/(k_B T ln2 · I) não pode passar de 1, e atingir 0,997 num motor simulado com erro de
medição de 1% seria sinal de bug, não de virtude. Motores reais com feedback ruidoso estão
**abaixo** do bound, e o bound correto para feedback é `W ≤ ΔF + kT·I_mutual` — com I_mutual
estimado, não assumido. Em simulação, I_mutual de 1,002 bits > 1 bit é impossível para 1 bit
binário: é artefato do estimador.

---

## 5. Ponte QM-Gravidade (OMEGA-1)

### 5.1 O que existe de sólido

- Entropia de Bekenstein-Hawking: S = k_B A / 4ℓ_P². Estabelecida.
- Formulação de ilha / curva de Page: linha ativa com dezenas de papers em 2026.
- **Reeb-Wolf Landauer para buracos negros**: relaciona energia mínima de apagar 1 bit à
  temperatura de Hawking do horizonte deformado. Isso **já é** a ponte termodinâmica-informação.
- **Landauer em universo FRW** (2611.18879): custo de apagar 1 bit vs informação do horizonte aparente.

### 5.2 O que não existe

Nenhuma evidência de que "a entropia de Bekenstein-Hawking seja a capacidade máxima de
armazenamento de informação de um cristal do tempo quântico". Não há paper, não há argumento
dimensional, não há mecanismo proposto. A hipótese como escrita é uma **justaposição de dois
objetos com a palavra "entropia" em comum**.

### 5.3 Como tornar OMEGA-1 testável

Não dá para "testar" a hipótese como escrita numa simulação. O que dá:

1. **Operacionalizar**: definir uma grandeza computável C(DTC) = capacidade de armazenamento de
   informação coerente de um DTC (ex.: tempo de coerência × bits por sítio, ou informação mútua
   entre medição inicial e estado em t).
2. **Calcular** C para famílias de DTC e comparar com A/4ℓ_P² do horizonte análogo simulado.
3. **Declarar falsificável**: se C(DTC) não escalar com a área do horizonte análogo em nenhum
   regime, hipótese refutada para essa classe.

Sem esse passo 1, qualquer "resultado" é narrativa. Este documento registra isso como a
principal correção de escopo do projeto.

---

## 6. Lacuna real — onde o OMEGA pode contribuir

Ninguém publicou um pipeline **end-to-end** que:

1. descobre equação com dimensionalidade restrita,
2. **traduz para Lean 4** com teste de round-trip numérico,
3. **prova** bem-definição, continuidade, sinal, assíntota e monotonicidade,
4. e reporta falha de prova como resultado.

As peças existem separadas (PySR + Physlib + LeanInteract + formalização de análise dimensional).
A integração com **verificação de fidelidade da tradução** é o diferencial defensável.
O paper 2610.08144 mostra que sem essa checagem o pipeline inteiro é teatro.

Segunda lacuna: **resultados negativos honestos**. DDEP mostra 49% de impostores. Um repositório
que publica "estas 3 equações pareciam boas e a prova formal mostrou que são patológicas" tem
mais valor científico que mais um benchmark com 99% de acurácia.

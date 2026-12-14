# 00 — Índice do Projeto OMEGA

Mapa da documentação. Cada documento registra **aprendizado validado**, com data e evidência.

| # | Documento | Conteúdo |
|---|---|---|
| 01 | [01-levantamento-estado-da-arte.md](01-levantamento-estado-da-arte.md) | Varredura densa: arXiv, GitHub, benchmarks. O que já existe e serve ao OMEGA |
| 02 | [02-auditoria-do-prompt-original.md](02-auditoria-do-prompt-original.md) | 6 erros técnicos no prompt de origem, com evidência de execução |
| 03 | [03-stack-validada.md](03-stack-validada.md) | Versões exatas, comandos, armadilhas de instalação |
| 04 | [04-pipeline-lean-validado.md](04-pipeline-lean-validado.md) | Como provar equações descobertas em Lean 4; templates que funcionam |
| 05 | [05-formulas-e-teoremas.md](05-formulas-e-teoremas.md) | Fórmulas verificadas, com prova e interpretação física |
| 06 | [06-hipotese-omega-1.md](06-hipotese-omega-1.md) | A ponte QM-Gravidade: o que é testável e o que é folclore |
| 07 | [07-decisoes-arquiteturais.md](07-decisoes-arquiteturais.md) | ADRs: por que cada escolha |
| 08 | [08-evidencia-arxiv.md](08-evidencia-arxiv.md) | Fichas de evidência dos papers críticos |
| 09 | [09-comissao-ias.md](09-comissao-ias.md) | Consultas à comissão de LLMs externos e verificação das respostas |
| 10 | [10-egraphs-avaliacao.md](10-egraphs-avaliacao.md) | E-graphs medidos: `eggp` rejeitado, `egglog` adotado como deduplicador |
| 11 | [11-heuristicas-e-licoes.md](11-heuristicas-e-licoes.md) | H1–H15 com efeito medido antes/depois; armadilhas de diagnóstico |
| 12 | [12-quebra-de-tetos.md](12-quebra-de-tetos.md) | H16–H23: tetos empíricos que caíram, e os que eram do estimador |
| 13 | [13-NOTA-CANVAS.md](13-NOTA-CANVAS.md) | Notas publicadas no canvas do Maestri |
| 14 | [14-descoberta-falsa.md](14-descoberta-falsa.md) | O x⁶ espúrio: como uma "descoberta" se dissolve ao ser medida |
| 15 | [15-leis-de-escala.md](15-leis-de-escala.md) | H24: descobrir expoentes de colapso sem saber a forma da lei. **Ver docs/16: não é novo** |
| 16 | [16-novidade-verificada.md](16-novidade-verificada.md) | Busca na literatura: o que já existe, o que é nosso, e a correção do docs/15 |
| **17** | [**17-lei-do-calibre.md**](17-lei-do-calibre.md) | **RESULTADO PRÓPRIO. A = β²σ²(ln T) exato; α não é observável sem calibração absoluta; lei de projeto L = Cε/(βσ(lnT))** |
| **18** | [**18-protocolo-omega.md**](18-protocolo-omega.md) | **As seis regras para não se enganar ao descobrir uma lei** |
| 19 | [19-superposicao-espaco-tangente.md](19-superposicao-espaco-tangente.md) | H29: superposição no espaço tangente — **hipótese principal derrubada pela medição** |
| **20** | [**20-espectro-do-colapso.md**](20-espectro-do-colapso.md) | **RESULTADO PRÓPRIO. O resíduo é uma matriz, não um escalar: modo dominante = (D−⟨D⟩)[log g], |cos|=1,00000; assinatura de qual expoente errou** |
| 21 | [21-auditoria-ab-inviavel.md](21-auditoria-ab-inviavel.md) | Auditoria do placar H20/H21 — o A/B é **inviável**; H21 é inócuo fora da família `power` |
| **22** | [**22-espectro-instrumento.md**](22-espectro-instrumento.md) | **RESULTADO PRÓPRIO. O espectro vira INSTRUMENTO: mede β por curva. Dᵢⱼ é linear em βᵢ·lnTᵢ; 1 inclinação vs 2 separa duas leis por 4 ordens de grandeza (1,7× vs 24.287×); detecta minoria de 1 curva em 10 com 0 falsos positivos** |
| **23** | [**23-ising-teste-real.md**](23-ising-teste-real.md) | **TESTE EM FÍSICA REAL. Ising 2D por Monte Carlo: β/ν = −0,1197 vs −0,1250 (erro 0,0053), e numa série maior −0,1265 (erro 0,0015 = 1,2%). Metropolis preso em Tc (τ~L^2,17) → Wolff. Colapso FSS erra β/ν em 37%: o caminho direto é melhor** |
| **24** | [**24-curva-de-operacao.md**](24-curva-de-operacao.md) | **CURVA DE OPERAÇÃO do detector: Δβ=0,02 detectado com 100% a ruído 0,1%; 0,30 a ruído 0,5%. Contraintuitivo: RUÍDO ZERO dá 100% de falso positivo (sobreajuste) — e o "ganho" do docs/22 NÃO é discriminante (1,09× duas leis vs 2,13× uma lei, distribuições sobrepostas)** |
| **25** | [**25-xy-bkt-falha.md**](25-xy-bkt-falha.md) | **RESULTADO NEGATIVO. XY 2D (BKT), onde o expoente VARIA continuamente: o instrumento NÃO mede η. M viola monotonicidade em L; causa é distribuição BIMODAL entre réplicas (0,12 a 0,90), não ruído. Trocar δ não mudou nada; mais sweeps também não. Modo lento de Goldstone → precisa cluster O(2)** |
## Resultados próprios

| # | Resultado | Evidência | O que é |
|---|---|---|---|
| 17 | **Lei do calibre** | `results/identifiability_law.json` — A_med/A_prev = 1,0000, CV 0,0%, n=36 | Forma fechada da curvatura do perfil de colapso, sem constante de ajuste; simetria α→α+s como razão da inobservabilidade de α; fórmula de projeto experimental |
| 22 | **Espectro = instrumento** | `results/shape_diagnosis.json` — sanidade resíduo 9,1e-5; P5 2,2×; P6 19.733×; P7 24.287×; P8 4/4 exatos fp=0; P9 1,7× | β por curva via deslocamento em log u; gauge de z (só diferenças observáveis); detector de 2 leis com separação de 4 ordens |
| 20 | **Espectro do colapso** | `results/collapse_spectrum.json` — P1 \|cos\|=1,00000; P2 0,99977; P3 expoente 1,958; P4 σ₂/σ₁=3,6e-4 | Decomposição do resíduo em modos; lei analítica do modo via operador de dilatação; diagnóstico de qual parâmetro errou (α→nada, β→um modo) |
| 19 | **Superposição (derrubada)** | `results/tangent_space.json` | Hipótese testada e refutada; sobra a decomposição observável/nula — registrada como falha |
| 17 | **α é convenção, β é físico** | Planck 1% ruído: razão max/min 1,0000 (livre) vs 5979× (fixo); β com 84835× | Corolário do anterior; vale para qualquer lei de escala |
| 15 | **Colapso sem forma conhecida** | `results/scaling_blind_test.json` — 12/12, erro máx 0,0011 | **Não é nosso** (Bhattacharjee-Seno 2001). Instrumento validado |
| **23** | **Ising: teste em física real** | `results/ising_fss.json` — β/ν = −0,1197 (erro 0,0053); Wolff: −0,1265 (erro 0,0015); Potts-3 −0,1295 ± 0,0081 vs −0,1333 | Validação do instrumento contra verdade EXTERNA (Onsager/Baxter), não contra dados que eu gerei. Colapso de 3 params erra β/ν em 37% |
| **24** | **Curva de operação do detector** | `results/shape_roc.json` — 288 execuções, Δβ 0→0,6 × ruído 0→0,5% | Onde o detector acerta e onde quebra. Δβ=0,02 a ruído 0,1%; 0,30 a 0,5%. **Refuta** o "ganho como discriminante" do docs/22 e mostra ruído zero = 100% falso positivo |
| **25** | **XY/BKT: falha medida** | `results/xy_bkt.json` — controle T=3 OK (slope −0,9456 vs −1); η recuperado 2,1× errado perto de T_BKT | Resultado **negativo**. O instrumento não foi calibrado para famílias contínuas de expoente. Pré-requisito descoberto: descorrelação, que Wolff dá em Ising/Potts mas não existe pronto em O(2) |
| — | **Protocolo OMEGA** | docs/18 — 17 regras (R1–R17) | Metodologia: controle negativo, modelo verdadeiro, calibre, identificabilidade, literatura, descorrelação, sobreposição, ruído zero | Metodologia: controle negativo, modelo verdadeiro, calibre, identificabilidade, literatura |

## Convenções

- **Validado** = rodou neste host, com saída registrada. Não é "deve funcionar".
- **Não validado** = leitura de documentação ou paper, sem execução. Marcado explicitamente.
- Toda afirmação sobre performance/versão tem que ter log correspondente em `results/`.
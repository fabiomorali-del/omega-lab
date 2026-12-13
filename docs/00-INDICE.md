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

## Convenções

- **Validado** = rodou neste host, com saída registrada. Não é "deve funcionar".
- **Não validado** = leitura de documentação ou paper, sem execução. Marcado explicitamente.
- Toda afirmação sobre performance/versão tem que ter log correspondente em `results/`.
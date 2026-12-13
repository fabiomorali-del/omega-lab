# 03 — Stack Validada

Tudo abaixo instalado e exercitado neste host em 2026-12-13. Nada de "deve funcionar".

## Hardware / SO

```
Linux 7.0.0-44-generic x86_64
NVMe: 234 GB (193 GB livres) — projeto em /media/fabio/NVME Dados/maquinaleis
System disk: 938 GB (642 GB livres)
```

## Python

| Item | Versão | Nota |
|---|---|---|
| Python | **3.12.3** (`/usr/bin/python3.12`) | O `python3` do PATH é o venv interno do Hermes (3.14) e **não tem** pacotes científicos. Sempre usar `/usr/bin/python3.12` |
| uv | 0.8+ | Instalação ~10× mais rápida que pip |
| venv | `.venv/` | 2,0 GB |

### Pacotes (versões reais verificadas)

| Pacote | Versão |
|---|---|
| numpy | 2.5.5 |
| scipy | 1.18.1 |
| sympy | 1.14.0 |
| numba | 0.68.1 |
| scikit-learn | (instalado) |
| networkx | (instalado) |
| matplotlib | (instalado) |
| **pysr** | **2.7.3** |
| **qutip** | **5.3.1** |
| **lean-interact** | instalado do PyPI |

## PySR 2.7.3 — estado real

- Backend: Julia `SymbolicRegression.jl` (auto-instalado pelo PySR no primeiro `fit`).
- Primeiro `fit` compila o pacote Julia: **~40–70 s**. Depois, cacheado.
- **Suporta unidades físicas nativamente** [V]:
  ```python
  model.fit(X, y, X_units=["kg", "m"], y_units="kg * m / s^2")
  ```
  Sintaxe de unidades = `DynamicQuantities.jl`. Marcador `[⋅]` = constante de unidade livre.
  `dimensionless_constants_only=True` para restringir constantes ajustadas.
- `deterministic=True, parallelism="serial"` para reprodutibilidade real
  (senão `random_state` não garante nada — emite warning).
- `.equations_` é DataFrame com `complexity`, `loss`, `score`, `equation`, `sympy_format`.
- `.get_best()` retorna a linha selecionada por `model_selection`.

### Performance medida (este host, serial)

| Benchmark | Config | Tempo | Resultado |
|---|---|---|---|
| Schwarzschild | 200×20, maxsize 25 | 16,7 s | `(x0 - 2.0)/x0` exato, loss 8,9e-17 |
| Casimir 1/d³ | 200×20, maxsize 25 | 8,3 s | `-0.013707784/((x0*x0)*x0)` exato, loss 5,0e-15 |

Conclusão: para screening, `populations=8, population_size=200, niterations=20` é suficiente
e roda em segundos. Não usar 10000×200 como no prompt original (levaria dias).

## QuTiP 5.3.1 — estado real

- `qt.floquet_modes(H, T, args=...)` **deprecated** → usar `FloquetBasis`.
- Signature `H(t, args)` **deprecated** → usar `H(t, **kwargs)`.
- `qt.liouvillian(H, c_ops)` funciona; `.eigenenergies()` devolve espectro completo
  (dimensão d² para Hilbert d).
- Verificado [V]: Liouvillian 16×16 para 2 qubits com decaimento, `max Re(eig) = 0`
  (estado estacionário presente) — consistente.

## Lean 4

```
Lean (version 4.33.1, x86_64-unknown-linux-gnu, commit 819816b2)
Lake  5.0.0-src+819816b
```

- Instalado via `elan` em `~/.elan`, toolchain `leanprover--lean4---v4.33.1`.
- Precisa de `elan default leanprover/lean4:v4.33.1` (sem isso: "no default toolchain configured").
- Projeto em `omega_lean_proofs/` → renomear para `lean/` na estrutura final.
- **Mathlib v4.33.1** com cache: 8690 arquivos, build em ~1 min.
- `.lake/` ocupa **7,6 GB** — não versionar (está no `.gitignore`).
- `package-filters`/`exe` do template `lake new` não atrapalham.

## O que NÃO funcionou

| Tentativa | Erro |
|---|---|
| `leanprover-community/lean-interop` | `Repository not found` — não existe |
| `LeanREPLConfig(project_dir=...)` | `TypeError: unexpected keyword 'project_dir'` |
| `LocalProject(path=...)` | `TypeError: unexpected keyword 'path'` |
| `python3` do PATH | É o venv do Hermes (3.14), sem numpy/scipy |
| `fun_prop` em `sqrt(1-rs/r)` | Não deriva `x ≠ 0` do domínio |
| arXiv API em rajada | HTTP 429. Precisa ≥3 s entre chamadas e backoff |

## Reprodução

```bash
cd omega-lab
/usr/bin/python3.12 -m venv .venv
. .venv/bin/activate
uv pip install numpy scipy sympy matplotlib numba scikit-learn networkx pysr qutip lean-interact
export PATH="$HOME/.elan/bin:$PATH"
elan default leanprover/lean4:v4.33.1
cd lean && lake update && lake exe cache get && lake build
```

"""H33 — CURVA DE OPERACAO do detector de duas leis.

O que faltava no docs/22: os P5-P9 mostram que o detector ACERTA casos
escolhidos por mim. Nao mostram onde ele quebra. Aqui meco a curva completa:

  - varre a SEPARACAO entre as duas leis (delta_beta) de 0 ate 0.6
  - varre o RUIDO de 0 ate 5%
  - mede: fracao de deteccao correta, falso positivo (chama 1 lei de 2),
    falso negativo (perde a heterogeneidade)

Isso responde o que nenhum doc atual responde: QUAL a menor diferenca de
expoente que este instrumento consegue ver com este n e este ruido.
"""
from __future__ import annotations

import json

import numpy as np

from omega_shape_diagnosis import analyse, partition_match

RESULTS_PATH = "results/shape_roc.json"


def gain(m):
    """Discriminante medido no docs/22: quanto o modelo de 2 grupos melhora."""
    if m is None or m["two"]["scale"] <= 0:
        return 1.0
    r1 = m["one"]["resid"]
    r2 = m["two"]["resid"]
    if r2 <= 0:
        return np.inf
    return r1 / r2


def trial(gap, noise, shape, seed, n_each=5, bt=2.0):
    betas = [1.0] * n_each + [1.0 + gap] * n_each
    m = analyse(betas, bt, shape=shape, seed=seed, noise=noise)
    if m is None:
        return None
    true = [0] * n_each + [1] * n_each
    labels = m["two"]["labels"]
    return {
        "gap": gap, "noise": noise, "shape": shape, "seed": seed,
        "gain": float(gain(m)),
        "got_two": bool(partition_match(labels, true)),
        "deltas": m["two"]["deltas"],
    }


def main():
    print("=" * 78)
    print("H33 — CURVA DE OPERACAO do detector: onde ele acerta e onde quebra")
    print("=" * 78)

    gaps = [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.45, 0.60]
    noises = [0.0, 1e-4, 1e-3, 5e-3]
    shapes = ["exp", "poly_gauss"]
    n_rep = 4

    rows = []
    for shape in shapes:
        for noise in noises:
            for gap in gaps:
                for rep in range(n_rep):
                    r = trial(gap, noise, shape, seed=1000 + 37 * rep)
                    if r is not None:
                        rows.append(r)

    print(f"\n{len(rows)} execucoes (Laya nao decide nada aqui: e medicao)")
    print("\n[P16] fracao de particao CORRETA (4 reps, n=5+5 por classe)")
    print(f"{'forma':>10} {'ruido':>8} " + "".join(f"{g:>7.2f}" for g in gaps))
    summary = {}
    for shape in shapes:
        for noise in noises:
            line = f"{shape:>10} {noise:>8.0e} "
            for gap in gaps:
                sel = [r for r in rows if r["shape"] == shape
                       and r["noise"] == noise and r["gap"] == gap]
                frac = (np.mean([r["got_two"] for r in sel]) if sel else np.nan)
                line += f"{frac:6.0%} " if np.isfinite(frac) else "   --  "
                summary[f"{shape}|{noise}|{gap}"] = float(frac) if np.isfinite(frac) else None
            print(line)

    # ---- falso positivo: gap=0 significa UMA lei so ----------------------
    print("\n[P17] FALSO POSITIVO: gap=0 (uma lei so) e o detector ve duas?")
    for shape in shapes:
        for noise in noises:
            sel = [r for r in rows if r["shape"] == shape
                   and r["noise"] == noise and r["gap"] == 0.0]
            fp = np.mean([r["got_two"] for r in sel]) if sel else np.nan
            g = np.mean([r["gain"] for r in sel]) if sel else np.nan
            print(f"    {shape:>10} ruido={noise:>7.0e}  fp={fp:5.0%}"
                  f"   ganho medio={g:6.2f}x")

    # ---- limiar de deteccao: menor gap com 100% de acerto ----------------
    print("\n[P18] MENOR separacao detectada com 100% de acerto (4/4)")
    thresh = {}
    for shape in shapes:
        for noise in noises:
            found = None
            for gap in gaps:
                sel = [r for r in rows if r["shape"] == shape
                       and r["noise"] == noise and r["gap"] == gap]
                if sel and all(r["got_two"] for r in sel):
                    found = gap
                    break
            thresh[f"{shape}|{noise}"] = found
            print(f"    {shape:>10} ruido={noise:>7.0e}  gap minimo = "
                  + (f"{found:.2f}" if found is not None else "NENHUM"))

    # ---- relacao com o ganho --------------------------------------------
    print("\n[P19] o ganho separa 'duas leis' de 'uma lei' em TODOS os regimes?")
    one = [r["gain"] for r in rows if r["gap"] == 0.0]
    two = [r["gain"] for r in rows if r["gap"] > 0.0 and r["got_two"]]
    if one and two:
        print(f"    uma lei : ganho max = {max(one):.2f}x  (n={len(one)})")
        print(f"    duas    : ganho min = {min(two):.2f}x  (n={len(two)})")
        print(f"    separacao = {min(two) / max(one):.2f}x" if max(one) > 0 else "")
        ok = min(two) > max(one)
        print("    -> P19 " + ("CONFIRMADA" if ok else "NAO confirmada")
              + ": o ganho e um discriminante consistente.")
    else:
        print("    -> dados insuficientes")

    with open(RESULTS_PATH, "w") as f:
        json.dump({"rows": rows, "summary": summary,
                   "thresholds": thresh}, f, indent=2)
    print(f"\n-> {RESULTS_PATH}")


if __name__ == "__main__":
    main()

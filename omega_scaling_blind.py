"""H24b — TESTE CEGO: descobrir uma lei de escala que NAO esta catalogada.

O H24 recuperou Planck (alpha=3, beta=1) e Wien. Mas Planck e uma lei
conhecida e a estrutura de escala dele e um resultado classico -- recuperar
isso prova que o metodo funciona, nao que ele descobre algo novo.

Este script faz o teste que importa: sintetiza uma familia de curvas com uma
lei de escala ARBITRARIA (expoentes sorteados, funcao mestra inventada), sem
dizer nada ao algoritmo, e verifica se ele recupera os expoentes.

Se recupera expoentes sorteados de uma funcao mestra arbitraria, entao o
metodo descobre estrutura de escala em geral -- e poderia, em principio,
encontrar uma que ninguem catalogou.

O que isto NAO prova (e a distincao e o ponto):
  * que a estrutura descoberta corresponde a uma lei DA NATUREZA. Para isso
    faltam dados reais de um sistema onde a lei e desconhecida -- e nenhum
    dataset assim existe no projeto hoje.
  * que o colapso e unico. Sempre ha familias de (alpha,beta) que colapsam
    por construcao quando a funcao mestra e monotona; o controle negativo
    e que da o direito de falar.
"""

from __future__ import annotations

import json

import numpy as np

from omega_config import RESULTS
from omega_scaling_law import discover_scaling_law, collapse_residual


def synth_scaling_law(alpha_true: float, beta_true: float,
                      temps: np.ndarray | None = None,
                      n_points: int = 300, noise: float = 0.0,
                      seed: int = 0, shape: str = "arbitrary",
                      ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Familia y = x^alpha * g(x / T^beta), com g ARBITRARIA.

    `g` nunca e dita ao algoritmo. So os dados sao entregues.
    """
    rng = np.random.default_rng(seed)
    if temps is None:
        temps = np.array([1.0, 1.7, 2.9, 5.0, 8.6, 14.8])
    x = np.exp(np.linspace(np.log(1e-2), np.log(1e2), n_points))

    def g(u: np.ndarray) -> np.ndarray:
        if shape == "arbitrary":
            # combinacao que nao e nenhuma funcao especial conhecida
            return (np.exp(-u ** 0.7) * (1.0 + 0.6 * np.sin(2.1 * np.log1p(u)))
                    / (1.0 + 0.3 * u ** 1.4))
        if shape == "bump":
            return np.exp(-((np.log(u) - 0.4) ** 2) / 0.8)
        return np.exp(-u)

    Y = np.empty((len(temps), n_points))
    for i, T in enumerate(temps):
        with np.errstate(all="ignore"):
            u = x / T ** beta_true
            Y[i] = x ** alpha_true * g(u)
    if noise > 0:
        Y = Y * (1.0 + rng.normal(0.0, 1.0, size=Y.shape) * noise)
    return x, temps, Y


def run() -> dict:
    rng = np.random.default_rng(20261213)
    trials = []
    print("Teste cego: expoentes sorteados, funcao mestra arbitraria")
    print(f"{'alpha_t':>8s} {'beta_t':>7s} {'alpha_d':>8s} {'beta_d':>7s}"
          f" {'res':>10s} {'err_a':>7s} {'err_b':>7s}")
    for i in range(12):
        a_t = float(rng.uniform(-3.0, 4.0))
        b_t = float(rng.uniform(-2.0, 2.0))
        shape = ["arbitrary", "bump", "exp"][i % 3]
        x, T, Y = synth_scaling_law(a_t, b_t, noise=0.01, seed=100 + i,
                                    shape=shape)
        r = discover_scaling_law(x, T, Y, alpha_lim=(-6, 6), beta_lim=(-4, 4))
        ea = abs(r["alpha"] - a_t)
        eb = abs(r["beta"] - b_t)
        trials.append({
            "shape": shape, "alpha_true": round(a_t, 4),
            "beta_true": round(b_t, 4), "alpha_found": r["alpha"],
            "beta_found": r["beta"], "err_alpha": round(ea, 4),
            "err_beta": round(eb, 4),
            "collapse": r["collapse_residual"],
        })
        print(f"{a_t:8.3f} {b_t:7.3f} {r['alpha']:8.3f} {r['beta']:7.3f}"
              f" {r['collapse_residual']:10.2e} {ea:7.4f} {eb:7.4f}")

    ea = np.array([t["err_alpha"] for t in trials])
    eb = np.array([t["err_beta"] for t in trials])
    ok = int(((ea <= 0.05) & (eb <= 0.05)).sum())
    out = {
        "n_trials": len(trials),
        "n_recovered_within_0.05": ok,
        "median_err_alpha": float(np.median(ea)),
        "median_err_beta": float(np.median(eb)),
        "max_err_alpha": float(ea.max()),
        "max_err_beta": float(eb.max()),
        "trials": trials,
    }
    print(f"\n{ok}/{len(trials)} com erro <= 0.05 em ambos os expoentes")
    print(f"erro mediano: alpha={np.median(ea):.4f} beta={np.median(eb):.4f}")
    print(f"erro maximo : alpha={ea.max():.4f} beta={eb.max():.4f}")
    return out


def main() -> None:
    out = run()
    (RESULTS / "scaling_blind_test.json").write_text(json.dumps(out, indent=2))
    print(f"\n-> {RESULTS / 'scaling_blind_test.json'}")


if __name__ == "__main__":
    main()

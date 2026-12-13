"""OMEGA — teste de DESCOBERTA FALSA em corpus congelado.

O placar 20/20 tem um ponto cego estrutural: os 5 benchmarks foram escolhidos
porque as familias H4/H16/H17/H18 SABEM expressa-los. Isso nao mede descoberta,
mede ajuste de catalogo. A pergunta honesta e:

    quando a lei verdadeira NAO esta na biblioteca, a maquina fica quieta?

Se `fit_split_linear` devolve ajuste para qualquer conjunto de pontos, entao o
`recovered=True` dos benchmarks nao significa nada -- ele sempre diz sim.

Este script mede duas taxas em 500 leis congeladas (seed fixa):

  recall          P(acha a forma | lei ESTA na biblioteca)   -- deve ser alto
  falso_explicar  P(devolve ajuste | lei NAO esta)           -- deve ser BAIXO

A segunda e a que nunca foi medida. Um metodo que devolve ajuste sempre tem
recall 100% e valor zero.
"""

from __future__ import annotations

import json
import math
import sys

import numpy as np
import sympy as sp

from omega_config import RESULTS
from omega_heuristics import (fit_split_linear, split_linear_to_sympy,
                             shape_match, chi2_reduced,
                             information_verdict, chi2_extrapolation,
                             is_pure_power_law)

X = sp.Symbol("x")


# --- geradores de lei ---------------------------------------------------------

def _in_library(rng: np.random.Generator) -> tuple[sp.Expr, str, tuple[float, float], str]:
    """Lei que alguma familia da biblioteca PODE expressar.

    Retorna (expr, nome, dominio, familia_esperada).
    """
    fam = rng.choice(["power", "poly_gauss", "inv_poly", "cosh", "log_shift",
                "tanh", "atan"])
    if fam == "power":
        b = float(rng.choice([-1.0, -2.0, -3.0, -0.5, 2.0, 3.0,
                              -0.375, 0.25, 1.5]))
        c = float(rng.uniform(0.3, 5.0))
        return c * X ** b, f"{c:.3f}*x**{b}", (0.5, 8.0), "power"
    if fam == "poly_gauss":
        a = float(rng.uniform(0.4, 2.5))
        c0 = float(rng.uniform(-2, 2))
        c2 = float(rng.uniform(-2, 2))
        return ((c0 + c2 * X ** 2) * sp.exp(-a * X ** 2),
                f"({c0:.3f}+{c2:.3f}*x^2)*exp(-{a:.3f}*x^2)",
                (-3.0, 3.0), "poly_gauss")
    if fam == "inv_poly":
        c = float(rng.uniform(0.5, 3.0))
        # sqrt(1 - c/x) tem forma de potencia inteira negativa nao serve;
        # usar o padrao Schwarzschild: raiz de 1 - c/x
        return sp.sqrt(1 - c / X), f"sqrt(1-{c:.3f}/x)", (1.05 * c, 15 * c), \
            "inv_poly"
    if fam in ("tanh", "atan"):
        b = float(rng.uniform(0.5, 3.0))
        c0 = float(rng.uniform(-1, 1))
        c1 = float(rng.uniform(0.5, 3.0))
        x0 = float(rng.uniform(-0.5, 0.5))
        fn = sp.tanh if fam == "tanh" else sp.atan
        return (c0 + c1 * fn(b * (X - x0)),
                f"{c0:.3f}+{c1:.3f}*{fam}({b:.3f}(x-{x0:.3f}))",
                (-3.0, 3.0), fam)
    if fam == "log_shift":
        c = float(rng.uniform(0.5, 2.0))
        c0 = float(rng.uniform(-1, 1))
        c1 = float(rng.uniform(0.3, 3.0))
        return c0 + c1 * sp.log(X + c), \
            f"{c0:.3f}+{c1:.3f}*log(x+{c:.3f})", (0.2, 6.0), "log_shift"
    # cosh
    b = float(rng.uniform(0.3, 3.0))
    c = float(rng.uniform(0.5, 4.0))
    return c * sp.cosh(b * X), f"{c:.3f}*cosh({b:.3f}*x)", (-2.0, 2.0), "cosh"


def _out_library(rng: np.random.Generator) -> tuple[sp.Expr, str, tuple[float, float]]:
    """Lei que NENHUMA familia da biblioteca expressa exatamente.

    Formas com dois canais (polinomio + oscilacao), arctan, produto de
    gaussianas deslocadas, sinc, tanh, exp*sin. A biblioteca e soma de
    `c_j*phi_j(x;theta)` com theta escalar e phi de UMA familia -- nao cobre
    nada disto.

    `log(x+c)` FOI REMOVIDO deste pool quando o H22 adicionou a familia
    `log_shift`. Manter seria trapaça: a lei passaria de "fora da
    biblioteca" para "dentro" e o falso positivo medido cairia por
    construcao, nao por merito. Os numeros do H22 sobre `log` sao medidos
    separadamente, no pool A (`_in_library`).
    """
    kind = rng.choice(["sin_plus_poly", "gauss2", "bessel_like", "sinc",
                       "exp_sin", "poly_cos", "damped_osc"])
    if kind == "poly_cos":
        c = float(rng.uniform(0.5, 2))
        return (X ** 2 / 5) * sp.cos(c * X), f"x^2*cos({c:.3f}x)/5", (-3.0, 3.0)
    if kind == "damped_osc":
        c = float(rng.uniform(0.5, 2))
        return (sp.exp(-0.5 * X) * sp.cos(c * X)
                + 0.3 * X), f"e^-0.5x cos({c:.3f}x)+0.3x", (0.0, 6.0)
    if kind == "gauss2":
        c = float(rng.uniform(0.5, 2))
        return sp.exp(-(X - c) ** 2) + 0.7 * sp.exp(-(X + c) ** 2), \
            "gauss deslocada dupla", (-4.0, 4.0)
    if kind == "bessel_like":
        c = float(rng.uniform(0.5, 2))
        return sp.cos(c * X) / (1 + X ** 2), f"cos({c:.3f}x)/(1+x^2)", (-5.0, 5.0)
    if kind == "sinc":
        return sp.sin(X) / X, "sin(x)/x", (0.2, 8.0)
    c = float(rng.uniform(0.5, 2))
    return sp.exp(-0.3 * X) * sp.sin(c * X), f"exp(-0.3x)sin({c:.3f}x)", (0.0, 8.0)


def _sample(expr: sp.Expr, dom: tuple[float, float], n: int,
            noise: float, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    lo, hi = dom
    x = rng.uniform(lo, hi, n)
    f = sp.lambdify(X, expr, "numpy")
    with np.errstate(all="ignore"):
        y = np.asarray(f(x), dtype=float)
        y = np.broadcast_to(y, (n,)).astype(float)
    ok = np.isfinite(y)
    x, y = x[ok], y[ok]
    if noise > 0:
        y = y + rng.normal(0.0, 1.0, size=y.shape) * noise * np.abs(y)
    return x[:, None], y


def _pred_from_fit(fit, x: np.ndarray) -> np.ndarray | None:
    try:
        e = split_linear_to_sympy(fit, "x")
        f = sp.lambdify(X, e, "numpy")
        with np.errstate(all="ignore"):
            p = np.asarray(f(x[:, 0]), dtype=float)
            p = np.broadcast_to(p, (len(x),)).astype(float)
        return p if np.all(np.isfinite(p)) else None
    except Exception:
        return None


def run(n_per_pool: int = 250, n_points: int = 200,
        noise: float = 0.01, seed: int = 20261213) -> dict:
    rng = np.random.default_rng(seed)
    stats = {
        "in_library": {"n": 0, "fit_returned": 0, "shape_ok": 0,
                       "family_ok": 0, "n_extrap": 0, "h20_pass": 0,
                       "h2021_pass": 0},
        "out_library": {"n": 0, "fit_returned": 0, "chi2_saturated": 0,
                        "n_extrap": 0, "h20_false": 0, "n_h21": 0,
                        "h2021_false": 0},
        "failures_in": [], "failures_out": [],
    }

    # --- pool A: a lei ESTA na biblioteca -> deve achar
    for _ in range(n_per_pool):
        expr, name, dom, fam_exp = _in_library(rng)
        Xd, y = _sample(expr, dom, n_points, noise, rng)
        if len(y) < 30:
            continue
        fit = fit_split_linear(Xd[:, 0], y, noise=noise)
        s = stats["in_library"]
        s["n"] += 1
        if fit is None:
            stats["failures_in"].append({"law": name, "reason": "fit=None"})
            continue
        s["fit_returned"] += 1
        if fit.family == fam_exp:
            s["family_ok"] += 1
        p = _pred_from_fit(fit, Xd)
        ft = sp.lambdify(X, expr, "numpy")
        with np.errstate(all="ignore"):
            yt = np.broadcast_to(np.asarray(ft(Xd[:, 0]), dtype=float),
                                 (len(y),)).astype(float)
        if p is not None:
            ok, dev = shape_match(p, yt, noise=noise)
            if ok:
                s["shape_ok"] += 1
            c2o, fte = chi2_extrapolation(Xd[:, 0], y, noise)
            ok_pow, _p = is_pure_power_law(Xd[:, 0], y)
            fam_pow_a = fit.family == "power"
            if np.isfinite(c2o) and fte > 0:
                s["n_extrap"] += 1
                s["h20_pass"] += int(c2o <= 10.0)
                s["h2021_pass"] += int(c2o <= 10.0 and
                                       (ok_pow or not fam_pow_a))
            else:
                stats["failures_in"].append(
                    {"law": name, "family": fit.family,
                     "expected": fam_exp, "shape_dev": round(dev, 6)})

    # --- pool B: a lei NAO esta na biblioteca -> deve ficar quieto
    for _ in range(n_per_pool):
        expr, name, dom = _out_library(rng)
        Xd, y = _sample(expr, dom, n_points, noise, rng)
        if len(y) < 30:
            continue
        fit = fit_split_linear(Xd[:, 0], y, noise=noise)
        s = stats["out_library"]
        s["n"] += 1
        if fit is not None:
            s["fit_returned"] += 1
            # A pergunta que importa de verdade: H19 (chi2) NAO usa a verdade,
            # entao ele pode DECLARAR "descobri" numa lei que nao esta na
            # biblioteca. `r2` alto e esperado (ajuste e ajuste); `chi2 ~ 1`
            # e o que o pipeline usa para dizer SATURATED, e isso seria uma
            # descoberta falsa declarada.
            p = _pred_from_fit(fit, Xd)
            c2 = float("nan")
            iv = "UNKNOWN"
            if p is not None:
                c2 = chi2_reduced(y, p, noise)
                iv = information_verdict(y, p, noise)[0]
            s["chi2_saturated"] += int(iv == "SATURATED")
            c2o, fte = chi2_extrapolation(Xd[:, 0], y, noise)
            ok_pow, p_pow = is_pure_power_law(Xd[:, 0], y)
            s["n_h21"] += 1
            if np.isfinite(c2o) and fte > 0:
                s["n_extrap"] += 1
                # H20 sozinho: declara descoberta se chi2_out <= 10
                s["h20_false"] += int(c2o <= 10.0)
                # H20+H21 CORRIGIDO: o H21 so pode vetar quando o ajuste
                # ESCOLHEU a familia `power`. Aplicado globalmente ele
                # derrubava o recall de 83.6% para 27.6%, porque cosh /
                # poly_gauss / inv_poly nao sao potencias por construcao --
                # vetavam a si mesmas. Medido antes da correcao: 0.8% de
                # falso positivo com 27.6% de recall nao e um bom ponto, e
                # um erro de escopo, nao um trade-off.
                fam_pow = fit is not None and fit.family == "power"
                s["h2021_false"] += int(c2o <= 10.0 and (ok_pow or not fam_pow))
            stats["failures_out"].append(
                {"law": name, "family": fit.family,
                 "r2": round(fit.r2, 4),
                 "chi2": round(c2, 3) if math.isfinite(c2) else None,
                 "info": iv})

    a, b = stats["in_library"], stats["out_library"]
    out = {
        "seed": seed,
        "noise": noise,
        "n_points": n_points,
        "in_library": {
            "n": a["n"],
            "fit_returned_rate": a["fit_returned"] / max(a["n"], 1),
            "shape_recall": a["shape_ok"] / max(a["n"], 1),
            "family_hit_rate": a["family_ok"] / max(a["n"], 1),
            "h20_recall": a["h20_pass"] / max(a["n_extrap"], 1),
            "h2021_recall": a["h2021_pass"] / max(a["n"], 1),
            "n_extrap": a["n_extrap"],
        },
        "out_library": {
            "n": b["n"],
            "false_explain_rate": b["fit_returned"] / max(b["n"], 1),
            # esta e a taxa de DESCOBERTA FALSA declarada pelo chi2 -- o
            # unico criterio do pipeline que dispensa ground truth.
            "false_discovery_rate": b["chi2_saturated"] / max(b["n"], 1),
            "h20_false_rate": b["h20_false"] / max(b["n_extrap"], 1),
            "h2021_false_rate": b["h2021_false"] / max(b["n"], 1),
            "n_extrap": b["n_extrap"],
        },
        "failures_in_sample": stats["failures_in"][:15],
        "failures_out_sample": stats["failures_out"][:15],
    }
    return out


def main() -> None:
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 250
    nz = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01
    res = run(n_per_pool=n, noise=nz)
    print(json.dumps(res, indent=2))
    out = RESULTS / "pysr_false_discovery.json"
    out.write_text(json.dumps(res, indent=2))
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
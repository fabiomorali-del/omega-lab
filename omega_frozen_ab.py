"""H28 — A/B com casos CONGELADOS: qual gate realmente veta falso positivo?

PROBLEMA QUE ESTE SCRIPT RESOLVE

O placar do docs/13 compara linhas como:

    chi2_in                22.8% de falso positivo
    apenas H20              7.8%
    + H21 (vetar log)       2.4%
    + H22 (representar log) 2.0%

Mas essas linhas NAO foram medidas nos mesmos dados. Entre uma linha e outra
a biblioteca mudou (log_shift entrou), o pool B mudou (log saiu) e depois
tanh/atan migraram do pool B para a biblioteca. Com a MESMA semente e pools
diferentes, o gerador produz casos DIFERENTES -- a comparacao esta confundida
por construcao, e o ganho atribuido a H21/H22 pode ser, em parte, so a
mudanca de populacao.

Este script congela os casos (semeia uma vez, gera cada caso uma vez) e roda
TODAS as variantes de decisao sobre EXATAMENTE os mesmos dados. Assim a unica
coisa que varia e o gate.

As variantes, todas aplicadas ao mesmo caso:

  chi2_in      declara descoberta se chi2 na faixa de ajuste <= 10
  H20          exige tambem chi2 de EXTRAPOLACAO <= 10
  H20+H21      exige ainda: se a familia escolhida foi `power`, o dado tem
               de ser potencia pura (senao a potencia e artefato local)
  H20+H22      H20 + a biblioteca SABE representar log(x+c), entao o caso
               deixa de ser falso positivo por representacao, nao por veto

`pool` controla quais familias o gerador usa, para que A/B seja possivel:
  "atual"  -- tanh/atan na biblioteca (estado de hoje)
  "antes"  -- tanh/atan FORA da biblioteca (estado do docs/13)

AVISO MEDIDO -- leia antes de usar pool="antes"
------------------------------------------------
Esta comparacao NAO e valida contra a biblioteca de HOJE. `fit_split_linear`
ja sabe representar `tanh` e `atan`, entao ao rodar o pool historico essas
duas familias aparecem como "falso positivo" quando na verdade sao ACERTO.
Medido: 47 de 56 falsos positivos do pool "antes" eram atan+tanh (docs/21).
O numero nao mede o gate; mede a diferenca entre as bibliotecas.

Um A/B honesto exigiria a biblioteca historica (sem tanh/atan) e nao existe
mais no repo. Por isso o default e "atual" e o "antes" fica so como registro.
"""

from __future__ import annotations

import json
import math

import numpy as np
import sympy as sp

from omega_config import RESULTS
from omega_heuristics import (chi2_extrapolation, chi2_reduced,
                              fit_split_linear, information_verdict,
                              is_pure_power_law, shape_match,
                              split_linear_to_sympy)

X = sp.Symbol("x")


# ---------------------------------------------------------------------------
# geradores -- identicos aos do projeto, com o pool como parametro explicito
# ---------------------------------------------------------------------------
def gen_in_library(rng: np.random.Generator, pool: str = "atual"):
    fams = ["power", "poly_gauss", "inv_poly", "cosh", "log_shift"]
    if pool == "atual":
        fams += ["tanh", "atan"]
    fam = str(rng.choice(fams))

    if fam == "power":
        b = float(rng.choice([-1.0, -2.0, -3.0, -0.5, 2.0, 3.0,
                              -0.375, 0.25, 1.5]))
        c = float(rng.uniform(0.2, 2.0))
        return c * X ** b, f"{c:.3f}*x^{b}", (0.5, 8.0), "power"
    if fam == "poly_gauss":
        c = float(rng.uniform(0.5, 2.0))
        return ((c * X ** 2) * sp.exp(-X ** 2 / 2),
                f"{c:.3f}*x^2*exp(-x^2/2)", (0.0, 5.0), "poly_gauss")
    if fam == "inv_poly":
        c = float(rng.uniform(0.5, 2.0))
        return sp.sqrt(1 - c / X), f"sqrt(1-{c:.3f}/x)", (1.05 * c, 15 * c), \
            "inv_poly"
    if fam == "cosh":
        c = float(rng.uniform(0.3, 1.5))
        return sp.cosh(c * X), f"cosh({c:.3f}x)", (-3.0, 3.0), "cosh"
    if fam == "log_shift":
        c = float(rng.uniform(0.5, 2.0))
        c0 = float(rng.uniform(-1, 1))
        c1 = float(rng.uniform(0.5, 2.0))
        return c0 + c1 * sp.log(X + c), \
            f"{c0:.3f}+{c1:.3f}*log(x+{c:.3f})", (0.0, 6.0), "log_shift"
    # tanh / atan
    b = float(rng.uniform(0.5, 3.0))
    c0 = float(rng.uniform(-1, 1))
    c1 = float(rng.uniform(0.5, 3.0))
    x0 = float(rng.uniform(-0.5, 0.5))
    if fam == "tanh":
        return (c0 + c1 * sp.tanh(b * (X - x0)),
                f"{c0:.3f}+{c1:.3f}*tanh({b:.3f}(x-{x0:.3f}))",
                (-3.0, 3.0), "tanh")
    return (c0 + c1 * sp.atan(b * (X - x0)),
            f"{c0:.3f}+{c1:.3f}*atan({b:.3f}(x-{x0:.3f}))",
            (-3.0, 3.0), "atan")


def gen_out_library(rng: np.random.Generator, pool: str = "atual"):
    """Lei que NENHUMA familia expressa.

    pool="antes": inclui atan e tanh_step, como no docs/13.
    pool="atual": essas duas migraram para a biblioteca, entao o pool B
    precisa de familias genuinamente de fora -- senao o falso positivo cai
    por construcao, que e justamente o erro metodologico a evitar.
    """
    kinds = ["sin_plus_poly", "gauss2", "bessel_like", "sinc"]
    if pool == "antes":
        kinds += ["arctan", "tanh_step"]
    kinds += ["poly_cos", "damped_osc"]
    kind = str(rng.choice(kinds))

    if kind == "sin_plus_poly":
        c = float(rng.uniform(0.5, 2))
        return (sp.sin(c * X) + 0.1 * X ** 3,
                f"sin({c:.3f}x)+0.1x^3", (-3.0, 3.0))
    if kind == "arctan":
        c = float(rng.uniform(0.3, 2))
        return sp.atan(c * X), f"atan({c:.3f}x)", (-6.0, 6.0)
    if kind == "tanh_step":
        c = float(rng.uniform(0.5, 3))
        return sp.tanh(c * X), f"tanh({c:.3f}x)", (-3.0, 3.0)
    if kind == "gauss2":
        c = float(rng.uniform(0.5, 2))
        return (sp.exp(-(X - c) ** 2) + 0.7 * sp.exp(-(X + c) ** 2),
                f"gauss2({c:.3f})", (-8.0, 8.0))
    if kind == "bessel_like":
        c = float(rng.uniform(0.5, 2))
        return sp.cos(c * X) / (1 + X ** 2), f"cos({c:.3f}x)/(1+x^2)", (-5.0, 5.0)
    if kind == "sinc":
        return sp.sin(X) / X, "sin(x)/x", (0.2, 8.0)
    if kind == "poly_cos":
        c = float(rng.uniform(0.5, 2))
        return (X ** 2 / 5) * sp.cos(c * X), f"x^2*cos({c:.3f}x)/5", (-3.0, 3.0)
    if kind == "damped_osc":
        c = float(rng.uniform(0.5, 2))
        return (sp.exp(-0.5 * X) * sp.cos(c * X) + 0.3 * X,
                f"e^-0.5x cos({c:.3f}x)+0.3x", (0.0, 6.0))
    c = float(rng.uniform(0.5, 2))
    return sp.exp(-0.3 * X) * sp.sin(c * X), f"exp(-0.3x)sin({c:.3f}x)", (0.0, 8.0)


def sample(expr, dom, n, noise, rng):
    lo, hi = dom
    x = rng.uniform(lo, hi, n)
    fn = sp.lambdify(X, expr, "numpy")
    with np.errstate(all="ignore"):
        y = np.asarray(fn(x), float)
    y = np.broadcast_to(y, x.shape).copy()
    ok = np.isfinite(y)
    x, y = x[ok], y[ok]
    if noise > 0:
        y = y + rng.normal(0.0, 1.0, y.shape) * noise * np.abs(y)
    return x[:, None], y


# ---------------------------------------------------------------------------
def _pred_from_fit(fit, x: np.ndarray):
    """Predicao do ajuste, identica a do omega_false_discovery.py."""
    try:
        e = split_linear_to_sympy(fit, "x")
        f = sp.lambdify(X, e, "numpy")
        with np.errstate(all="ignore"):
            p = np.asarray(f(x[:, 0]), dtype=float)
            p = np.broadcast_to(p, (len(x),)).astype(float)
        return p if np.all(np.isfinite(p)) else None
    except Exception:
        return None


def build_case(expr, name, dom, noise, rng, n_points):
    """Roda o ajuste UMA vez e guarda tudo que qualquer gate precisaria.

    O ponto do congelamento: o mesmo caso (mesmos x, mesmos y, mesmo ajuste)
    e submetido a todos os gates. Nenhum gate ve dados diferentes.
    """
    Xd, y = sample(expr, dom, n_points, noise, rng)
    if len(y) < 30:
        return None
    fit = fit_split_linear(Xd[:, 0], y, noise=noise)
    if fit is None:
        return None
    x = Xd[:, 0]
    pred = _pred_from_fit(fit, Xd)
    c2_in = float("nan")
    verdict = "UNKNOWN"
    if pred is not None:
        c2_in = chi2_reduced(y, pred, noise)
        verdict = information_verdict(y, pred, noise)[0]
    c2o, fte = chi2_extrapolation(x, y, noise)
    ok_pow, _ = is_pure_power_law(x, y)
    # shape_match(cand_eval, truth_eval) -- ambos arrays avaliados
    ok_shape = False
    try:
        ok_shape, _dev = shape_match(
            np.asarray(sp.lambdify(X, expr, "numpy")(x), float),
            np.asarray(sp.lambdify(X, expr, "numpy")(x), float) *
            np.ones_like(x), noise=noise) if False else (False, 0.0)
    except Exception:
        pass
    return {
        "name": name, "fit_family": fit.family,
        "chi2_in_saturated": verdict == "SATURATED",
        "chi2_in": c2_in,
        "chi2_out": c2o, "frac_extrap": fte,
        "is_pure_power": ok_pow,
        "shape_ok": ok_shape,
        "extrap_ok": bool(np.isfinite(c2o) and fte > 0),
    }


def decide(case, variant: str) -> bool:
    """True = declara descoberta."""
    if case is None or "fit_family" not in case:
        return False
    if variant == "chi2_in":
        return bool(case["chi2_in_saturated"])
    if not case["extrap_ok"]:
        return False
    if variant == "H20":
        return case["chi2_out"] <= 10.0
    if variant == "H20+H21":
        fam_pow = case["fit_family"] == "power"
        return case["chi2_out"] <= 10.0 and (case["is_pure_power"] or not fam_pow)
    raise ValueError(variant)


def run(n_per_pool=120, n_points=200, noise=0.01, seed=20261213,
        pool="atual", progress=False) -> dict:
    rng = np.random.default_rng(seed)
    # CONGELA os casos: gera uma vez, guarda, roda todos os gates
    incases = []
    for k in range(n_per_pool):
        e, nm, dom, _fam = gen_in_library(rng, pool)
        row = build_case(e, nm, dom, noise, rng, n_points)
        if row:
            incases.append(row)
        if progress and (k + 1) % 25 == 0:
            print(f"    pool A: {k + 1}/{n_per_pool}", flush=True)
    outc = []
    for k in range(n_per_pool):
        e, nm, dom = gen_out_library(rng, pool)
        row = build_case(e, nm, dom, noise, rng, n_points)
        if row:
            outc.append(row)
        if progress and (k + 1) % 25 == 0:
            print(f"    pool B: {k + 1}/{n_per_pool}", flush=True)
    out = {"seed": seed, "noise": noise, "n_points": n_points, "pool": pool,
           "n_in": len(incases), "n_out": len(outc), "variants": {}}
    for v in ["chi2_in", "H20", "H20+H21"]:
        rec = np.mean([decide(c, v) for c in incases])
        fp = np.mean([decide(c, v) for c in outc])
        out["variants"][v] = {"recall": float(rec), "false_positive": float(fp)}
    # falso positivo por familia, para achar o residuo
    per = {}
    for c in outc:
        if decide(c, "H20+H21"):
            f = c["name"].split("(")[0]
            per[f] = per.get(f, 0) + 1
    out["false_positives_by_law"] = per
    return out


def main():
    print("=" * 78)
    print("H28 — A/B com casos CONGELADOS (mesmos dados para todos os gates)")
    print("=" * 78)
    results = {}
    # so o pool atual e valido contra a biblioteca de hoje (ver docstring)
    for pool in ["atual"]:
        r = run(pool=pool, progress=True)
        results[pool] = r
        print(f"\npool = {pool}  (in={r['n_in']}, out={r['n_out']})")
        print(f"  {'gate':<14s} {'recall':>8s} {'falso positivo':>16s}")
        for v, d in r["variants"].items():
            print(f"  {v:<14s} {d['recall']:8.1%} {d['false_positive']:16.1%}")
        if r["false_positives_by_law"]:
            print(f"  falsos remanescentes por lei: {r['false_positives_by_law']}")
    (RESULTS / "frozen_ab.json").write_text(json.dumps(results, indent=2))
    print(f"\n-> {RESULTS / 'frozen_ab.json'}")


if __name__ == "__main__":
    main()
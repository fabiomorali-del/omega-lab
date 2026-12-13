"""H25 — O expoente de colapso e identificavel?

Motivo. No H24, ao ajustar Planck, eu obtive alpha = 2.85 e depois alpha =
2.91 antes de chegar em 2.9988. Tratei os dois como erro e consertei metrica
e otimizador. Este script pergunta: e se nao fossem so erro? Se alpha for
mal-identificado, o otimizador estava vagando num fundo plano de residuo, e
reportar 4 decimais e uma precisao que nao existe.

1. A redundancia EXATA da familia
--------------------------------
    y = x^alpha * g( x / T^beta )

Faca alpha -> alpha + s e g(u) -> u^(-s) g(u):

    x^(alpha+s) * (x/T^beta)^(-s) * g(u)
      = x^alpha * x^s * x^(-s) T^(beta s) * g(u)
      = T^(beta s) * [ x^alpha * g(u) ]
      = T^(beta s) * y

Ou seja: os dados NAO mudam, mas cada curva ganha uma amplitude constante
T_i^(beta*s), diferente por curva. Consequencia exata:

  * se as amplitudes por curva forem FIXAS (conhecidas), alpha e
    identificavel e o termo T_i^(beta s) quebra a degenerescencia;
  * se as amplitudes por curva forem LIVRES -- que e o caso de qualquer
    experimento com calibracao absoluta desconhecida -- entao alpha + s e
    INDISTINGUIVEL de alpha, para qualquer s.

Este script mede as duas situacoes. O segundo caso e o que importa: a
maioria dos dados experimentais reais tem amplitude livre por conjunto.
"""

from __future__ import annotations

import json

import numpy as np

from omega_config import RESULTS
from omega_scaling_law import collapse_residual


def g_master(u: np.ndarray, kind: str = "exp") -> np.ndarray:
    if kind == "exp":
        return np.exp(-u)
    if kind == "powerlaw":
        return u ** -0.35
    if kind == "flat":
        return np.ones_like(u)
    if kind == "bump":
        return np.exp(-((np.log(u) - 0.4) ** 2) / 0.8)
    raise ValueError(kind)


def make_data(alpha: float, beta: float, temps: np.ndarray,
              n: int = 400, noise: float = 0.0, seed: int = 0,
              kind: str = "exp") -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    x = np.exp(np.linspace(np.log(1e-2), np.log(1e2), n))
    Y = np.empty((len(temps), n))
    for i, T in enumerate(temps):
        with np.errstate(all="ignore"):
            Y[i] = x ** alpha * g_master(x / T ** beta, kind)
    if noise > 0:
        Y = Y * (1.0 + rng.normal(0.0, 1.0, Y.shape) * noise)
    return x, temps, Y


def collapse_free_amplitude(x, temps, y, alpha: float, beta: float,
                            n_grid: int = 60) -> float:
    """Colapso quando cada curva tem amplitude livre (offset em log).

    Identico ao collapse_residual, mas subtrai a media de cada curva na grade
    comum antes de medir a variancia. Isso e exatamente "amplitude vertical
    por curva desconhecida".
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    temps = np.asarray(temps, float)
    if y.ndim == 1:
        y = y[None, :]
    X = np.broadcast_to(x, y.shape) if x.ndim == 1 else np.asarray(x, float)
    with np.errstate(all="ignore"):
        U = X / temps[:, None] ** beta
        V = y / X ** alpha
    good = np.isfinite(U) & np.isfinite(V) & (U > 0) & (V > 0)
    if good.sum() < 40:
        return float("nan")
    LU = np.where(good, np.log(U), np.nan)
    LV = np.where(good, np.log(V), np.nan)
    curves = []
    for i in range(LU.shape[0]):
        m = np.isfinite(LU[i]) & np.isfinite(LV[i])
        if m.sum() < 10:
            continue
        o = np.argsort(LU[i][m])
        curves.append((LU[i][m][o], LV[i][m][o]))
    if len(curves) < 2:
        return float("nan")
    lo = max(c[0][0] for c in curves)
    hi = min(c[0][-1] for c in curves)
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        return float("nan")
    grid = np.linspace(lo, hi, n_grid)
    M = np.vstack([np.interp(grid, lu, lv) for lu, lv in curves])
    M = M - M.mean(axis=1, keepdims=True)      # <- amplitude livre
    return float(np.mean(np.var(M, axis=0)))


def profile(fn, x, temps, Y, alpha_true, beta, half=0.8, n=81):
    al = np.linspace(alpha_true - half, alpha_true + half, n)
    rs = np.array([fn(x, temps, Y, float(a), beta) for a in al])
    return al, rs


def half_width(alphas, rs):
    """Meia-largura do nivel r <= 2*r_min, interpolada. None = plano."""
    ok = np.isfinite(rs)
    if ok.sum() < 5:
        return None
    a, r = alphas[ok], rs[ok]
    r_min = float(np.min(r))
    if not np.isfinite(r_min):
        return None
    thr = 2.0 * r_min
    if r.max() <= thr:
        return None
    i0 = int(np.argmin(r))
    right = left = None
    for i in range(i0, len(r) - 1):
        if r[i] <= thr < r[i + 1]:
            f = (thr - r[i]) / (r[i + 1] - r[i])
            right = a[i] + f * (a[i + 1] - a[i])
            break
    for i in range(i0, 0, -1):
        if r[i] <= thr < r[i - 1]:
            f = (thr - r[i]) / (r[i - 1] - r[i])
            left = a[i] + f * (a[i - 1] - a[i])
            break
    if left is None or right is None:
        return None
    return float(0.5 * (right - left))


def run() -> dict:
    print("=" * 74)
    print("H25 — o expoente de colapso e identificavel?")
    print("=" * 74)

    # ------------------------------------------------------------------ 1
    print("\n[1] Redundancia exata: alpha -> alpha+s  <=>  amplitude T^(beta*s)")
    s, alpha0, beta0 = 0.40, 2.0, 1.0
    temps = np.array([1.0, 2.4, 5.8, 14.0])
    x, Tt, Y = make_data(alpha0, beta0, temps, n=200, noise=0.0, kind="exp")
    Y2 = np.empty_like(Y)
    for i, T in enumerate(temps):
        u = x / T ** beta0
        Y2[i] = x ** (alpha0 + s) * (u ** -s * g_master(u, "exp"))
    # as duas versoes batem exatamente, a menos de amplitude por curva
    ratios = Y2 / Y
    spread = float(np.ptp(ratios, axis=1).max())
    print(f"    y(alpha={alpha0 + s:.2f}, g*u^-{s}) / y(alpha={alpha0:.2f}, g)"
          f" e CONSTANTE por curva")
    print(f"    espalhamento dentro de cada curva: {spread:.3e}")
    print(f"    razao por curva (= T^(beta*s)): "
          f"{np.round(ratios.mean(axis=1), 5).tolist()}")
    print(f"    T^(beta*s) previsto           : "
          f"{np.round(temps ** (beta0 * s), 5).tolist()}")
    print("    -> amplitude por curva e EXATAMENTE T^(beta*s): a familia nao")
    print("       distingue alpha de alpha+s se a amplitude for livre.")

    # ------------------------------------------------------------------ 2
    print("\n[2] Amplitude FIXA: alpha e identificavel. Largura vs beta*log T")
    print(f"    {'beta':>5s} {'dlogT':>6s} {'meia_largura':>13s}"
          f" {'1/(beta*dlogT)':>15s}")
    rows_fixed = []
    for beta in [0.0, 0.1, 0.25, 0.5, 1.0, 2.0]:
        for spread in [0.7, 1.5, 3.0]:
            temps = 4.0 * np.exp(np.array([-spread, 0.0, spread]))
            dlog = float(np.log(temps.max() / temps.min()))
            x, Tt, Y = make_data(2.0, beta, temps, n=400, noise=0.01,
                                 seed=7, kind="exp")
            al, rs = profile(collapse_residual, x, Tt, Y, 2.0, beta)
            hw = half_width(al, rs)
            inv = 1.0 / (beta * dlog) if beta * dlog > 0 else float("inf")
            rows_fixed.append({"beta": beta, "dlogT": round(dlog, 4),
                               "half_width": None if hw is None else round(hw, 5),
                               "predicted_1_over": round(inv, 4)
                               if np.isfinite(inv) else None})
            print(f"    {beta:5.2f} {dlog:6.3f} "
                  f"{('%.5f' % hw) if hw is not None else 'plano':>13s} "
                  f"{('%.4f' % inv) if np.isfinite(inv) else 'inf':>15s}")
    print("    -> meia_largura x (beta*dlogT) aproximadamente constante:")
    prods = [r["half_width"] * r["beta"] * r["dlogT"]
             for r in rows_fixed
             if r["half_width"] is not None and r["beta"] > 0]
    if prods:
        print(f"       produto: media={np.mean(prods):.4f} "
              f"desvio={np.std(prods):.4f} (n={len(prods)})")

    # ------------------------------------------------------------------ 3
    print("\n[3] Amplitude LIVRE (caso experimental): alpha desaparece")
    print(f"    {'beta':>5s} {'dlogT':>6s} {'meia_largura':>13s}")
    rows_free = []
    for beta in [0.5, 1.0, 2.0]:
        for spread in [1.5, 3.0]:
            temps = 4.0 * np.exp(np.array([-spread, 0.0, spread]))
            dlog = float(np.log(temps.max() / temps.min()))
            x, Tt, Y = make_data(2.0, beta, temps, n=400, noise=0.01,
                                 seed=7, kind="exp")
            al, rs = profile(collapse_free_amplitude, x, Tt, Y, 2.0, beta)
            hw = half_width(al, rs)
            rows_free.append({"beta": beta, "dlogT": round(dlog, 4),
                              "half_width": None if hw is None else round(hw, 5)})
            print(f"    {beta:5.2f} {dlog:6.3f} "
                  f"{('%.5f' % hw) if hw is not None else 'PLANO (> 0.8)':>13s}")

    # ------------------------------------------------------------------ 4
    print("\n[4] Planck real: qual a faixa honesta de alpha?")
    from omega_scaling_law import planck_spectra
    nu, Tp, B = planck_spectra(noise=0.01)
    al, rs = profile(collapse_residual, nu, Tp, B, 3.0, 1.0, half=0.5, n=101)
    hw = half_width(al, rs)
    print(f"    perfil r(alpha) em beta=1, Planck 1% ruido:")
    for a, r in zip(al[::10], rs[::10]):
        print(f"      alpha={a:6.3f}  r={r:.3e}")
    print(f"    meia_largura em alpha: "
          f"{('%.4f' % hw) if hw is not None else 'plano'}")
    if hw:
        print(f"    -> alpha = 3.00 +- {hw:.2f} (faixa que o DADO nao separa)")
        print("    -> reportar alpha=2.9988 com 4 decimais superestima a")
        print("       informacao contida nos dados.")

    out = {"gauge_spread": spread,
           "gauge_ratio_observed": ratios.mean(axis=1).tolist(),
           "gauge_ratio_predicted": (temps ** (beta0 * s)).tolist(),
           "fixed_amplitude": rows_fixed,
           "free_amplitude": rows_free,
           "planck_half_width": hw}
    (RESULTS / "identifiability.json").write_text(json.dumps(out, indent=2))
    print(f"\n-> {RESULTS / 'identifiability.json'}")
    return out


if __name__ == "__main__":
    run()

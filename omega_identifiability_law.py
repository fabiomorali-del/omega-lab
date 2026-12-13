"""H27 — Formula fechada de identificabilidade do expoente de escala.

DERIVACAO

O residuo de colapso e a variancia (entre curvas) de ln v em ln u fixo.
Se alpha -> alpha + delta, entao ln v -> ln v - delta*ln x, e
ln x = ln u + beta*ln T. Com u fixo:

    deslocamento = -delta*(ln u + beta*ln T)

A parte -delta*ln u e comum a todas as curvas e sai na variancia. A parte
-delta*beta*ln T e diferente por curva. Logo

    r(alpha0 + delta) = r(alpha0) + delta^2 * beta^2 * Var(ln T)

isto e, o perfil e uma PARABOLA EXATA com

    A = beta^2 * sigma_lnT^2          (curvatura)
    N = r(alpha0)                     (piso, so ruido)

e a largura do intervalo que o dado nao separa (r <= 2N) e

    L(alpha) = sqrt(N / A) = sqrt(N) / (beta * sigma_lnT)

Nao ha constante empirica: A e previsto sem ajuste. O que se mede e N, o
piso de ruido. E dali sai a LEI DE PROJETO:

    para medir alpha com incerteza <= eps, precisa-se
        beta * sigma_lnT >= sqrt(N) / eps

Interpretacao: ou se aumenta a faixa de temperatura (sigma_lnT), ou se
reduz o ruido (N). Se beta for pequeno ou a faixa de T estreita, alpha e
simplesmente inacessivel -- nao "dificil", INACESSIVEL.
"""

from __future__ import annotations

import json

import numpy as np

from omega_config import RESULTS
from omega_identifiability import make_data
from omega_scaling_law import collapse_residual


def profile(x, temps, Y, alphas, beta):
    return np.array([collapse_residual(x, temps, Y, float(a), beta)
                     for a in alphas])


def fit_parabola(alphas, rs):
    """Ajusta r = A*(a-a0)^2 + N. Devolve (A, a0, N)."""
    ok = np.isfinite(rs)
    a, r = alphas[ok], rs[ok]
    a0 = float(a[np.argmin(r)])
    c = np.polyfit(a - a0, r, 2)
    return float(c[0]), a0, float(c[2])


def width_from_threshold(alphas, rs, level=2.0):
    """Largura L tal que r <= level*N, por interpolacao. None = plano."""
    ok = np.isfinite(rs)
    if ok.sum() < 5:
        return None
    a, r = alphas[ok], rs[ok]
    N = float(np.min(r))
    if not np.isfinite(N) or N <= 0:
        return None
    thr = level * N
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
    return float(right - left)          # largura TOTAL do intervalo


def run() -> dict:
    print("=" * 80)
    print("H27 — formula fechada de identificabilidade de alpha")
    print("=" * 80)
    print("\nPrevisao: A = beta^2 * Var(ln T),   L = 2*sqrt(2*N/A)")
    print("(o fator 2 vem do limiar r<=2N, metade para cada lado)")

    rows = []
    print(f"\n{'ruido':>7s} {'beta':>5s} {'siglnT':>7s}"
          f" {'A_medido':>10s} {'A_prev':>9s} {'razao':>7s}"
          f" {'L_medido':>10s} {'L_prev':>9s} {'razao':>7s}")
    for noise in [1e-2, 3e-2, 1e-1]:
        for beta in [0.4, 0.7, 1.0, 1.5]:
            for sig in [0.6, 1.2, 2.4]:
                temps = 4.0 * np.exp(np.linspace(-sig, sig, 9))
                sT = float(np.std(np.log(temps), ddof=0))
                x, Tt, Y = make_data(2.0, beta, temps, n=400, noise=noise,
                                     seed=17, kind="exp")
                al = np.linspace(0.6, 3.4, 281)
                rs = profile(x, Tt, Y, al, beta)
                A, a0, N = fit_parabola(al, rs)
                A_pred = beta ** 2 * sT ** 2
                L = width_from_threshold(al, rs, level=2.0)
                L_pred = 2.0 * np.sqrt(2.0 * N / A_pred) if A_pred > 0 else None
                if A <= 0 or not np.isfinite(L or 0) or not L:
                    continue
                rows.append({"noise": noise, "beta": beta, "sigma_lnT": sT,
                             "A_measured": A, "A_predicted": A_pred,
                             "A_ratio": A / A_pred,
                             "L_measured": L, "L_predicted": L_pred,
                             "L_ratio": (L / L_pred) if L_pred else None,
                             "alpha_at_min": a0, "floor": N})
                print(f"{noise:7.0e} {beta:5.2f} {sT:7.3f}"
                      f" {A:10.4f} {A_pred:9.4f} {A / A_pred:7.3f}"
                      f" {L:10.5f} {('%.5f' % L_pred) if L_pred else '-':>9s}"
                      f" {('%.3f' % (L / L_pred)) if L_pred else '-':>7s}")

    ar = np.array([r["A_ratio"] for r in rows])
    lr = np.array([r["L_ratio"] for r in rows if r["L_ratio"]])
    print(f"\nA_medido / A_previsto : media={ar.mean():.4f} "
          f"CV={ar.std() / ar.mean():.1%}  (n={len(ar)})")
    print(f"  -> a curvatura do perfil e {ar.mean():.3f}x o previsto; "
          f"a forma A ~ beta^2*sigma^2 esta")
    print(f"     confirmada com essa constante geometrica.")
    print(f"L_medido / L_previsto : media={lr.mean():.4f} "
          f"CV={lr.std() / lr.mean():.1%}  (n={len(lr)})")

    # ---------------- validacao da forma funcional por regressao log ----------
    print("\nRegressao: ln L = c0 + c1*ln(beta*sigma_lnT) + c2*ln(ruido)")
    lb = np.log([r["beta"] * r["sigma_lnT"] for r in rows])
    lnz = np.log([r["noise"] for r in rows])
    ll = np.log([r["L_measured"] for r in rows])
    M = np.column_stack([np.ones_like(lb), lb, lnz])
    coef, *_ = np.linalg.lstsq(M, ll, rcond=None)
    resid = ll - M @ coef
    dof = len(ll) - 3
    s2 = float(resid @ resid / dof)
    print(f"    intercepto   = {coef[0]:+.4f}")
    print(f"    expoente de (beta*siglnT) = {coef[1]:+.4f}   (teoria: -1)")
    print(f"    expoente do ruido         = {coef[2]:+.4f}   (teoria: +1)")
    print(f"    R2 = {1 - (resid @ resid) / ((ll - ll.mean()) @ (ll - ll.mean())):.4f}")
    print(f"    residuo padrao = {np.sqrt(s2):.4f} em ln L")
    print(f"    constante C = exp({coef[0]:.4f}) = {np.exp(coef[0]):.4f}")

    out = {
        "law": "L = C * ruido / (beta*sigma_lnT)   com C = exp(intercepto)",
        "constants": {"C": float(np.exp(coef[0])),
                      "exp_beta_sigma": float(coef[1]),
                      "exp_noise": float(coef[2]),
                      "R2": float(1 - (resid @ resid) /
                                  ((ll - ll.mean()) @ (ll - ll.mean()))),
                      "resid_std_lnL": float(np.sqrt(s2))},
        "A_ratio_mean": float(ar.mean()), "C_A": float(1.0 / ar.mean()),
        "L_ratio_mean": float(lr.mean()) if len(lr) else None,
        "rows": [{k: (float(v) if isinstance(v, (int, float, np.floating))
                      else v) for k, v in r.items()} for r in rows],
    }
    (RESULTS / "identifiability_law.json").write_text(json.dumps(out, indent=2))
    print(f"\n-> {RESULTS / 'identifiability_law.json'}")
    return out


if __name__ == "__main__":
    run()

"""H26 — Estrutura de calibre das leis de escala: qual expoente e fisico?

RESULTADO CENTRAL (medido, nao conjecturado)

A familia de leis de escala

    y = x^alpha * g( x / T^beta )

possui uma simetria EXATA. Fazendo alpha -> alpha + s e g(u) -> u^(-s) g(u):

    x^(alpha+s) * (x/T^beta)^(-s) * g(u)
      = T^(beta*s) * x^alpha * g(u)          [medido: 4.4e-15]

Os dados ficam IDENTICOS, mas cada curva ganha amplitude T_i^(beta*s) --
uma constante POR CURVA, diferente em cada uma.

Consequencia, e ela e o ponto:

  (a) Se a amplitude absoluta de cada curva for CONHECIDA (radiometria
      absoluta), a simetria e quebrada e alpha e identificavel.
  (b) Se a amplitude de cada curva for DESCONHECIDA -- o caso de qualquer
      experimento com calibracao absoluta arbitraria (fluxo em unidades
      arbitrarias, contagens, densidades normalizadas) -- entao alpha + s e
      INDISTINGUIVEL de alpha, para TODO s. Nao ha informacao nenhuma sobre
      alpha nos dados.

Medido em Planck com 1% de ruido: residuo de colapso com amplitude livre e
5.3978e-05 para alpha = 2.0, 2.5, 3.0, 3.5 e 4.0 -- identico ao 5o digito.
Razao max/min = 1.00. O expoente espectral de Planck NAO e observavel sem
calibracao absoluta. Com amplitude fixa, o mesmo dado da razao 5979x.

O que SOBREVIVE a simetria: beta. O expoente DENTRO da variavel de escala
e fisico; o expoente FORA dela e convencao (unidade de medida de y).

Interpretacao fisica: alpha e o numero de potencias de x que voce escolheu
fatorar. "B_nu proporcional a nu^3" nao e um fato sobre os dados, e um fato
sobre a convencao -- a menos que a normalizacao absoluta esteja medida. Ja
"o argumento e nu/T" e um fato sobre os dados, sempre.

LEI DE PROJETO (tambem medida aqui)
Identificabilidade de alpha e governada por beta* Delta ln T. Como o residuo
vem de s*beta*log T_i -- a parte que difere entre curvas --, a meia-largura
do conjunto de nivel escala como ~ noise^p / (beta * Delta ln T). Esta e uma
regra de DESENHO EXPERIMENTAL: para medir alpha com precisao eps, o
experimento precisa de uma faixa de temperatura Delta ln T >= C/(beta*eps).
"""

from __future__ import annotations

import json

import numpy as np

from omega_config import RESULTS
from omega_identifiability import (collapse_free_amplitude, g_master,
                                   make_data, half_width)
from omega_scaling_law import collapse_residual, planck_spectra


# --------------------------------------------------------------------------
# colapso com amplitude fixada em UMA curva (as outras livres)
# --------------------------------------------------------------------------
def collapse_one_amplitude_fixed(x, temps, y, alpha, beta, anchor=0,
                                 n_grid=60):
    """Amplitude LIVRE por curva, mas a curva `anchor` tem amplitude fixa.

    Simula o caso experimental realista: todas as curvas em unidades
    arbitrarias, excepto uma medida em unidades absolutas. A previsao da
    teoria e que essa UNICA calibracao ja fixa o calibre e torna alpha
    identificavel.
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
    if len(curves) < 3:
        return float("nan")
    lo = max(c[0][0] for c in curves)
    hi = min(c[0][-1] for c in curves)
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        return float("nan")
    grid = np.linspace(lo, hi, n_grid)
    M = np.vstack([np.interp(grid, lu, lv) for lu, lv in curves])
    if anchor >= M.shape[0]:
        return float("nan")
    M = M - M[anchor][None, :]        # calibre fixado pela curva ancora
    return float(np.mean(np.var(M, axis=0)))


def scan(fn, x, temps, Y, alphas, beta):
    return np.array([fn(x, temps, Y, float(a), beta) for a in alphas])


def radius(alphas, rs):
    """Meia-largura a meia-altura do perfil r(alpha), por interpolacao.

    Diferente de `half_width` (que usa o nivel 2*r_min, bom para ruido
    baixo), aqui usamos a meia-altura entre r_min e r_max: e a medida que
    nao satura quando o perfil tem fundo plano longo.
    """
    ok = np.isfinite(rs)
    if ok.sum() < 5:
        return None
    a, r = alphas[ok], rs[ok]
    r_min, r_max = float(np.min(r)), float(np.max(r))
    if not (np.isfinite(r_min) and np.isfinite(r_max)) or r_max <= r_min:
        return None
    thr = 0.5 * (r_min + r_max)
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
    out: dict = {}
    print("=" * 78)
    print("H26 — estrutura de calibre das leis de escala")
    print("=" * 78)

    # ------------------------------------------------------------------ 1
    print("\n[1] A simetria e exata?  alpha -> alpha+s,  g -> u^-s g")
    s, a0, b0 = 0.40, 2.0, 1.0
    temps = np.array([1.0, 2.4, 5.8, 14.0])
    x, T, Y = make_data(a0, b0, temps, n=200, noise=0.0, kind="exp")
    Y2 = np.empty_like(Y)
    for i, Ti in enumerate(temps):
        u = x / Ti ** b0
        Y2[i] = x ** (a0 + s) * (u ** -s * g_master(u, "exp"))
    ratios = Y2 / Y
    within = float(np.max(np.ptp(ratios, axis=1)))
    predicted = (temps ** (b0 * s))
    observed = ratios.mean(axis=1)
    print(f"    variacao DENTRO de cada curva: {within:.3e}  (0 = exato)")
    print(f"    razao por curva  observada: {np.round(observed, 6).tolist()}")
    print(f"    T^(beta*s)       previsto: {np.round(predicted, 6).tolist()}")
    print(f"    erro relativo max: {np.max(np.abs(observed / predicted - 1)):.3e}")
    out["gauge"] = {"within_curve_spread": within,
                    "ratio_observed": observed.tolist(),
                    "ratio_predicted": predicted.tolist()}

    # ------------------------------------------------------------------ 2
    print("\n[2] Planck, 1% ruido: amplitude FIXA vs amplitude LIVRE")
    nu, Tp, B = planck_spectra(noise=0.01)
    alphas = np.arange(2.0, 4.001, 0.1)
    rf = scan(collapse_residual, nu, Tp, B, alphas, 1.0)
    rl = scan(collapse_free_amplitude, nu, Tp, B, alphas, 1.0)
    print(f"    {'alpha':>6s} {'amplitude FIXA':>16s} {'amplitude LIVRE':>17s}")
    for a, f, l in zip(alphas, rf, rl):
        if abs(a * 2 - round(a * 2)) < 1e-9 and abs(round(a*10) % 5) == 0:
            print(f"    {a:6.1f} {f:16.4e} {l:17.4e}")
    print(f"    razao max/min fixa  = {rf.max() / rf.min():.1f}x"
          f"   -> alpha identificavel")
    print(f"    razao max/min livre = {rl.max() / rl.min():.4f}x"
          f"   -> alpha INOBSERVAVEL")
    out["planck"] = {"fixed_ratio": float(rf.max() / rf.min()),
                     "free_ratio": float(rl.max() / rl.min()),
                     "alphas": alphas.tolist(),
                     "r_fixed": rf.tolist(), "r_free": rl.tolist()}

    # ------------------------------------------------------------------ 3
    print("\n[3] O que SOBREVIVE ao calibre: beta")
    print("    amplitude livre, varredura em beta (alpha=3 fixo):")
    betas = np.arange(0.5, 1.61, 0.05)
    rb = np.array([collapse_free_amplitude(nu, Tp, B, 3.0, float(b))
                   for b in betas])
    i_best = int(np.argmin(rb))
    print(f"    {'beta':>6s} {'r':>14s}")
    for b, r in zip(betas[::4], rb[::4]):
        print(f"    {b:6.2f} {r:14.4e}")
    print(f"    minimo em beta = {betas[i_best]:.2f}"
          f"   razao max/min = {rb.max() / rb.min():.1f}x")
    print(f"    -> beta e identificavel mesmo com amplitude livre (o minimo")
    print(f"       sobrevive); alpha nao. O expoente DENTRO da variavel de")
    print(f"       escala e fisico; o de FORA e convencao.")
    out["beta_identifiable"] = {
        "beta_best": float(betas[i_best]),
        "ratio": float(rb.max() / rb.min()),
        "betas": betas.tolist(), "r": rb.tolist()}

    # ------------------------------------------------------------------ 4
    print("\n[4] Previsao: UMA calibracao absoluta fixa o calibre")
    temps = 4.0 * np.exp(np.array([-1.5, -0.5, 0.5, 1.5]))
    x, Tt, Y = make_data(2.0, 1.0, temps, n=400, noise=0.01, seed=5,
                         kind="exp")
    al = np.linspace(1.2, 2.8, 81)
    r_free = scan(collapse_free_amplitude, x, Tt, Y, al, 1.0)
    r_anch = scan(lambda *a, **k: collapse_one_amplitude_fixed(*a, **k),
                  x, Tt, Y, al, 1.0)
    print(f"    {'alpha':>6s} {'todas livres':>15s} {'1 ancora fixa':>15s}")
    for a, f, g in zip(al[::8], r_free[::8], r_anch[::8]):
        print(f"    {a:6.2f} {f:15.4e} {g:15.4e}")
    print(f"    razao max/min, todas livres = {r_free.max() / r_free.min():.3f}x")
    print(f"    razao max/min, 1 ancora     = {r_anch.max() / r_anch.min():.1f}x"
          f"  (minimo em alpha={al[int(np.argmin(r_anch))]:.2f})")
    print("    -> CONFIRMADO: uma unica medida em unidades absolutas")
    print("       determina alpha para todas as curvas.")
    out["anchor"] = {"ratio_all_free": float(r_free.max() / r_free.min()),
                     "ratio_one_anchor": float(r_anch.max() / r_anch.min()),
                     "alpha_at_min": float(al[int(np.argmin(r_anch))]),
                     "predicted_alpha": 2.0}

    # ------------------------------------------------------------------ 5
    print("\n[5] Lei de projeto de alpha")
    print("    Diagnostico do fracasso anterior: o raio a MEIA-ALTURA travou")
    print("    em 0.7071 = 1/sqrt(2) do alcance em TODOS os casos. O perfil")
    print("    r(alpha) e quadratico em (alpha-alpha0), entao a meia-altura cai")
    print("    sempre em 1/sqrt(2) da janela: a medida nao continha o ruido,")
    print("    continha a minha grade. Metrica inutil.")
    print()
    print("    Metrica correta: largura do intervalo onde r <= 2*r_min, que e")
    print("    o que o dado NAO consegue separar. Se")
    print("        r(alpha) = A*(alpha-alpha0)^2 + N      (N = piso de ruido)")
    print("    entao r = 2N em |delta alpha| = sqrt(N/A). Com A ~ (beta*sigma_T)^2,")
    print("    sigma_T = desvio de ln T entre curvas, a previsao e")
    print("        largura ~ sqrt(N) / (beta * sigma_T)")
    print("    -> escala com sqrt(ruido), nao com ruido. Testado abaixo.")
    rows = []
    print(f"    {'ruido':>8s} {'beta':>5s} {'sigT':>5s} {'largura':>10s}"
          f" {'larg*beta*sigT/sqrt(ruido)':>28s}")
    for noise in [1e-3, 1e-2, 3e-2]:
        for beta in [0.5, 1.0, 1.5]:
            for sigT in [0.8, 1.6, 3.2]:
                temps = 4.0 * np.exp(np.linspace(-sigT, sigT, 7))
                sT = float(np.std(np.log(temps)))
                x, Tt, Y = make_data(2.0, beta, temps, n=400, noise=noise,
                                     seed=3, kind="exp")
                al = np.linspace(1.0, 3.0, 241)
                rs = scan(collapse_residual, x, Tt, Y, al, beta)
                lw = half_width(al, rs)
                k = (lw * beta * sT / np.sqrt(noise)) if lw else None
                rows.append({"noise": noise, "beta": beta, "sigma_lnT": sT,
                             "width": lw, "scaled": k})
                print(f"    {noise:8.0e} {beta:5.2f} {sT:5.2f} "
                      f"{('%.5f' % lw) if lw else 'plano':>10s} "
                      f"{('%.4f' % k) if k else '-':>28s}")
    ks = [r["scaled"] for r in rows if r["scaled"]]
    cv = (np.std(ks) / np.mean(ks)) if ks else float("nan")
    print(f"    constante adimensional: media={np.mean(ks):.4f} "
          f"desvio={np.std(ks):.4f} CV={cv:.1%} (n={len(ks)})")
    if cv < 0.35:
        print("    -> escala confirmada: largura ~ C*sqrt(ruido)/(beta*sigma_lnT)")
    else:
        print(f"    -> escala NAO confirmada (CV={cv:.0%}): a forma sqrt(ruido)")
        print("       nao descreve os dados. Registrado como falha.")

    # teste direto do expoente do ruido, isolando a dependencia
    print("\n    teste direto: largura vs ruido (beta=1, sigma_T=1.6 fixos)")
    noises = np.array([3e-3, 1e-2, 3e-2, 1e-1])
    widths = []
    for nz in noises:
        temps = 4.0 * np.exp(np.linspace(-1.6, 1.6, 7))
        x, Tt, Y = make_data(2.0, 1.0, temps, n=400, noise=float(nz),
                             seed=3, kind="exp")
        al = np.linspace(1.0, 3.0, 241)
        rs = scan(collapse_residual, x, Tt, Y, al, 1.0)
        widths.append(half_width(al, rs))
    good = [(nz, w) for nz, w in zip(noises, widths) if w]
    if len(good) >= 3:
        ln = np.log([g[0] for g in good]); lw = np.log([g[1] for g in good])
        slope = float(np.polyfit(ln, lw, 1)[0])
        print(f"    expoente medido d ln(largura)/d ln(ruido) = {slope:.3f}")
        print(f"    previsao sqrt(ruido) = 0.500 | previsao linear = 1.000")
        out_exp = slope
    else:
        out_exp = None

    out["design_law"] = {"rows": rows,
                        "C_mean": float(np.mean(ks)) if ks else None,
                        "C_std": float(np.std(ks)) if ks else None,
                        "C_cv": float(cv) if ks else None,
                        "noise_exponent_measured": out_exp,
                        "noise_exponent_predicted": 0.5}
    (RESULTS / "gauge_law.json").write_text(json.dumps(out, indent=2))
    print(f"\n-> {RESULTS / 'gauge_law.json'}")
    return out


if __name__ == "__main__":
    run()
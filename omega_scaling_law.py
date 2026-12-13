"""OMEGA H24 — DESCOBERTA DE LEIS DE ESCALA (colapso de curvas).

O que este modulo faz que nenhum anterior fazia: encontra uma LEI sem saber
a forma da lei.

Ideia fisica. Muitas leis da natureza nao sao uma funcao y=f(x), mas uma
RELACAO DE ESCALA: y/x^alpha depende de x/T^beta apenas. Ou seja, familias
inteiras de curvas (uma por temperatura, massa, tamanho) colapsam numa unica
curva mestra quando plotadas nas coordenadas certas. Isto e o conteudo de:
  * lei de Wien (deslocamento do pico do corpo negro)
  * funcao de Planck (espectro universal)
  * Buckingham-Pi (grupos adimensionais)
  * grupo de renormalizacao (universalidade perto de pontos criticos)

Esses resultados levaram decadas de fisica teorica. A pergunta deste modulo:
os expoentes (alpha, beta) podem ser DESCOBERTOS a partir dos dados brutos,
sem que ninguem diga a forma da lei?

Metodo (H24).
  1. Recebe uma familia de curvas y_i(x), uma por parametro T_i.
  2. Para cada (alpha, beta) candidato, forma u = x / T^beta e v = y / x^alpha.
  3. Mede COLAPSO: em cada faixa de u, quanto as curvas de T diferentes
     discordam entre si (dispersao de log v). Colapso perfeito = 0.
  4. Minimiza essa dispersao sobre (alpha, beta).

Honestidade. O colapso e uma condicao NECESSARIA, nao suficiente: para
qualquer conjunto suave existe algum (alpha,beta) que "colapsa" por
construcao. Por isso o modulo reporta tambem um CONTROLE: o mesmo
procedimento aplicado a dados que NAO tem estrutura de escala (ruido puro,
ou espectro de potencia simples) tem que dar colapso ruim. Sem o controle,
o numero nao significa nada -- a licao dos 22.8% de descoberta falsa.
"""

from __future__ import annotations

import json

import numpy as np

from omega_config import CONST, RESULTS


# --- dados: espectro de corpo negro (Planck) ---------------------------------
#
# B_nu(T) = (2 h nu^3 / c^2) / (exp(h nu / k T) - 1)
#
# A estrutura de escala e EXATA e conhecida: B/nu^3 depende so de nu/T.
# O algoritmo NAO recebe isso. Ele tem que encontrar alpha=3, beta=1 sozinho.


def planck_spectra(temps=(1000.0, 2000.0, 3000.0, 4000.0, 5000.0),
                   n_points: int = 400,
                   nu_range: tuple[float, float] = (1e13, 2e15),
                   noise: float = 0.0,
                   seed: int = 0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Espectros de Planck em varias temperaturas. Devolve (nu, T, B)."""
    rng = np.random.default_rng(seed)
    h, c, kB = CONST.h, CONST.c, CONST.kB
    nu = np.exp(np.linspace(np.log(nu_range[0]), np.log(nu_range[1]), n_points))
    Nu, Tt = np.meshgrid(nu, np.asarray(temps, dtype=float))
    with np.errstate(all="ignore"):
        x = h * Nu / (kB * Tt)
        B = (2.0 * h * Nu ** 3 / c ** 2) / np.expm1(np.clip(x, 1e-12, 700.0))
    if noise > 0:
        B = B * (1.0 + rng.normal(0.0, 1.0, size=B.shape) * noise)
    return nu, np.asarray(temps, dtype=float), B


def wien_spectra(temps=(3000.0, 4000.0, 5000.0), n_points: int = 400,
                 lam_range: tuple[float, float] = (1e-7, 3e-5),
                 noise: float = 0.0, seed: int = 0,
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Planck em comprimento de onda: B_lam, com pico em lam_max = b/T.

    Serve como segunda lei independente: aqui a escala e B*lam^5 = g(lam*T).
    """
    rng = np.random.default_rng(seed)
    h, c, kB = CONST.h, CONST.c, CONST.kB
    lam = np.exp(np.linspace(np.log(lam_range[0]), np.log(lam_range[1]),
                             n_points))
    L, Tt = np.meshgrid(lam, np.asarray(temps, dtype=float))
    with np.errstate(all="ignore"):
        x = h * c / (L * kB * Tt)
        B = (2.0 * h * c ** 2 / L ** 5) / np.expm1(np.clip(x, 1e-12, 700.0))
    if noise > 0:
        B = B * (1.0 + rng.normal(0.0, 1.0, size=B.shape) * noise)
    return lam, np.asarray(temps, dtype=float), B


# --- H24: busca do colapso ----------------------------------------------------


def collapse_residual(x: np.ndarray, temps: np.ndarray, y: np.ndarray,
                      alpha: float, beta: float, n_grid: int = 60) -> float:
    """DISCORDANCIA ENTRE CURVAS medida em GRADE COMUM de u = x/T^beta.

    Terceira versao, e a primeira correta. Historico medido (Planck sem ruido,
    onde o colapso e EXATO e o residuo tem que ser 0):

      v1: variancia de TODOS os pontos de log v por faixa -> 0.655 em (3,1)
          Erro: dentro da faixa, os pontos carregam a INCLINACAO da funcao,
          que e da lei e nao da discordancia. Pior: o minimo migrava para
          alpha=2.85 -- falso teto de precisao.
      v2: media de log v POR CURVA por faixa              -> 7.2e-3 em (3,1)
          Erro menor: cada curva amostra u = x/T^beta numa MALHA PROPRIA
          (nu fixo, T diferente), entao as medias de curvas distintas sao
          tomadas em u deslocados. O deslocamento vezes a inclinacao vira
          residuo sistematico -- e desloca o minimo para alpha=2.91.
      v3: INTERPOLAR cada curva na MESMA grade de log u, depois medir a
          variancia entre curvas ponto a ponto. E isto que "colapso"
          significa literalmente: as curvas ficam uma sobre a outra.

    A licao vale alem deste modulo: comparar curvas so faz sentido no mesmo
    eixo. Duas metricas erradas seguidas produziram um "resultado" plausivel
    (alpha=2.85, beta=1.02) que parecia descoberta e era artefato.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    temps = np.asarray(temps, dtype=float)
    if y.ndim == 1:
        y = y[None, :]
    X = np.broadcast_to(x, y.shape) if x.ndim == 1 else np.asarray(x, float)
    Tt = temps[:, None]
    with np.errstate(all="ignore"):
        U = X / Tt ** beta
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
        lu, lv = LU[i][m], LV[i][m]
        o = np.argsort(lu)
        curves.append((lu[o], lv[o]))
    if len(curves) < 2:
        return float("nan")

    lo = max(c[0][0] for c in curves)
    hi = min(c[0][-1] for c in curves)
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        return float("nan")
    grid = np.linspace(lo, hi, n_grid)

    interp = [np.interp(grid, lu, lv) for lu, lv in curves]
    M = np.vstack(interp)              # (n_curvas, n_grid)
    return float(np.mean(np.var(M, axis=0)))


def discover_scaling_law(x: np.ndarray, temps: np.ndarray, y: np.ndarray,
                         alpha_lim: tuple[float, float] = (-8.0, 8.0),
                         beta_lim: tuple[float, float] = (-4.0, 4.0),
                         ) -> dict:
    """Busca (alpha, beta) que maximiza o colapso -- por NELDER-MEAD 2D.

    Historico medido (Planck 1% de ruido, verdade = (3, 1)):

      grade 60x60 + refino em 3x3             -> alpha=2.8475 (erro 5.1%)
      mesma coisa, 6 niveis de refino         -> alpha=2.8475 (nao melhora)
      grade fina 0.005 em torno do candidato  -> alpha=3.0000 (exato)

    Diagnostico: a grade grossa NUNCA continha (3,1). O refino local andava
    so em passos de +-passo/2, entao ficava preso a um erro de grade fixo --
    60 pontos em (-8,8) dao passo 0.27 em alpha, e o refino nao corrigia
    porque alpha e beta sao correlacionados (mover um sozinho PIORA, como ja
    tinha acontecido no H23 com tanh). Segundo caso do MESMO bug nesta sessao.

    A correcao certa nao e grade mais fina (custo quadratico). E um metodo
    que anda na diagonal: Nelder-Mead, que se adapta a covariancia local.
    A grade grossa fica so como SEMENTE.
    """
    from scipy.optimize import minimize

    alphas = np.linspace(alpha_lim[0], alpha_lim[1], 48)
    betas = np.linspace(beta_lim[0], beta_lim[1], 48)
    seed = (float("inf"), 0.0, 0.0)
    for a in alphas:
        for b in betas:
            r = collapse_residual(x, temps, y, float(a), float(b))
            if np.isfinite(r) and r < seed[0]:
                seed = (r, float(a), float(b))
    if seed[1] == 0.0 and seed[2] == 0.0 and not np.isfinite(seed[0]):
        return {"ok": False, "reason": "grade nao encontrou colapso"}

    def obj(p: np.ndarray) -> float:
        r = collapse_residual(x, temps, y, float(p[0]), float(p[1]))
        return r if np.isfinite(r) else 1e12

    try:
        res = minimize(obj, np.array([seed[1], seed[2]]),
                       method="Nelder-Mead",
                       options={"xatol": 1e-8, "fatol": 1e-14,
                                "maxiter": 4000, "maxfev": 4000})
        alpha, beta = (float(res.x[0]), float(res.x[1])) \
            if np.all(np.isfinite(res.x)) else (seed[1], seed[2])
    except Exception:
        alpha, beta = seed[1], seed[2]
    r_best = collapse_residual(x, temps, y, alpha, beta)
    if not np.isfinite(r_best) or r_best > seed[0]:
        alpha, beta, r_best = seed[2], seed[1], seed[0]
        alpha, beta = seed[1], seed[2]

    r_null = collapse_residual(x, temps, y, 0.0, 0.0)
    ok = np.isfinite(y) & (y > 0)
    tot_var = float(np.var(np.log(y[ok])))
    return {
        "ok": True,
        "alpha": round(alpha, 4),
        "beta": round(beta, 4),
        "collapse_residual": float(r_best),
        "residual_at_identity": float(r_null),
        "total_log_variance": tot_var,
        "collapse_gain": float(1.0 - r_best / tot_var) if tot_var > 0 else None,
        "improvement_vs_identity": (float(1.0 - r_best / r_null)
                                    if np.isfinite(r_null) and r_null > 0
                                    else None),
    }


def master_curve(x: np.ndarray, temps: np.ndarray, y: np.ndarray,
                 alpha: float, beta: float, n_bins: int = 80,
                 ) -> tuple[np.ndarray, np.ndarray]:
    """Curva mestra: mediana de y/x^alpha em faixas de x/T^beta."""
    X = np.broadcast_to(np.asarray(x, float), np.asarray(y).shape) \
        if np.asarray(x).ndim == 1 else np.asarray(x, float)
    u = (X / np.asarray(temps, float)[:, None] ** beta).ravel()
    v = (np.asarray(y, float) / X ** alpha).ravel()
    ok = np.isfinite(u) & np.isfinite(v) & (u > 0) & (v > 0)
    u, v = u[ok], v[ok]
    lu, lv = np.log(u), np.log(v)
    order = np.argsort(lu)
    lu, lv = lu[order], lv[order]
    bins = np.linspace(lu.min(), lu.max(), n_bins + 1)
    idx = np.clip(np.digitize(lu, bins) - 1, 0, n_bins - 1)
    us, vs = [], []
    for b in range(n_bins):
        m = idx == b
        if m.sum() < 3:
            continue
        us.append(float(np.median(lu[m])))
        vs.append(float(np.median(lv[m])))
    return np.asarray(us), np.asarray(vs)


# --- controles negativos ------------------------------------------------------
#
# Sem estes, "achei colapso" nao prova nada: qualquer familia suave colapsa
# para algum expoente. A pergunta e se o colapso do dado REAL e melhor que o
# de dados que sabemos nao ter lei de escala.


def control_noise(n_temps: int = 5, n_points: int = 400,
                  seed: int = 7) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Curvas independentes de ruido lognormal -- nao ha escala comum."""
    rng = np.random.default_rng(seed)
    x = np.exp(np.linspace(np.log(1.0), np.log(100.0), n_points))
    temps = np.linspace(1.0, 5.0, n_temps)
    y = np.exp(rng.normal(0.0, 1.0, size=(n_temps, n_points)))
    return x, temps, y


def control_random_power(n_temps: int = 5, n_points: int = 400,
                         seed: int = 11) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cada curva e potencia com expoente ALEATORIO por temperatura.

    Parece obedecer lei de potencia, mas o expoente muda com T -- entao nao
    existe (alpha, beta) que colapse: e um falso positivo tentador.
    """
    rng = np.random.default_rng(seed)
    x = np.exp(np.linspace(np.log(1.0), np.log(100.0), n_points))
    temps = np.linspace(1.0, 5.0, n_temps)
    y = np.empty((n_temps, n_points))
    for i in range(n_temps):
        b = rng.uniform(-3.0, 3.0)
        y[i] = x ** b * np.exp(rng.normal(0.0, 0.3))
    return x, temps, y


def main() -> None:
    out: dict = {}

    print("=" * 72)
    print("H24 — descoberta de lei de escala sem conhecer a forma da lei")
    print("=" * 72)

    # 1. Planck em frequencia: B/nu^3 depende de nu/T  -> esperado (3, 1)
    nu, T, B = planck_spectra(noise=0.01)
    r1 = discover_scaling_law(nu, T, B)
    out["planck_nu"] = r1
    print(f"\nPlanck B_nu (frequencia), 1% ruido")
    print(f"  alpha = {r1['alpha']}   (teoria: 3)")
    print(f"  beta  = {r1['beta']}    (teoria: 1)")
    print(f"  colapso residual = {r1['collapse_residual']:.3e}"
          f"  (identidade: {r1['residual_at_identity']:.3e})")

    # 2. Planck em comprimento de onda: B*lam^5 = g(lam*T) -> esperado (-5,-1)
    lam, T2, Bl = wien_spectra(noise=0.01)
    r2 = discover_scaling_law(lam, T2, Bl)
    out["planck_lambda"] = r2
    print(f"\nPlanck B_lambda (comprimento de onda), 1% ruido")
    print(f"  alpha = {r2['alpha']}   (teoria: -5)")
    print(f"  beta  = {r2['beta']}    (teoria: -1)")

    # 3. controles negativos
    for nm, fn in (("ruido lognormal", control_noise),
                   ("potencia expoente aleatorio", control_random_power)):
        xc, Tc, yc = fn()
        rc = discover_scaling_law(xc, Tc, yc)
        out[f"control_{nm.replace(' ', '_')}"] = rc
        print(f"\nCONTROLE: {nm}")
        print(f"  melhor colapso = {rc['collapse_residual']:.3e}"
              f"   alpha={rc['alpha']} beta={rc['beta']}")

    # 4. lei de Wien: o pico de B_nu(nu) deve ocorrer em nu/T constante.
    # Medido diretamente no espectro (nao na curva colapsada, que e monotona
    # em B/nu^3 -- medir ali dava 1.8e9, dois erros meus empilhados).
    peaks = []
    for i in range(len(T)):
        i_pk = int(np.argmax(B[i]))
        peaks.append(float(nu[i_pk] / T[i]))
    wien_meas = float(np.mean(peaks))
    wien_theory = 2.821439372 * CONST.kB / CONST.h   # nu_max/T, Hz/K
    out["wien_frequency_constant_measured"] = wien_meas
    out["wien_frequency_constant_theory"] = wien_theory
    out["wien_relative_error"] = abs(wien_meas - wien_theory) / wien_theory
    print(f"\nLei de Wien (pico de B_nu, medido no espectro):")
    print(f"  nu_max/T medido   = {wien_meas:.6e} Hz/K")
    print(f"  nu_max/T teoria   = {wien_theory:.6e} Hz/K")
    print(f"  erro relativo     = {out['wien_relative_error']:.2e}")

    (RESULTS / "scaling_law.json").write_text(json.dumps(out, indent=2))
    print(f"\n-> {RESULTS / 'scaling_law.json'}")


if __name__ == "__main__":
    main()
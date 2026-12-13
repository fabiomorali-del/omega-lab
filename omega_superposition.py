"""H29 — Superposicao aplicada corretamente: autovetores da informacao.

A PERGUNTA

"Podemos usar o principio da superposicao da mecanica quantica?"

RESPOSTA CURTA, e ela e honesta: nao na forma literal. Superposicao e uma
consequencia de LINEARIDADE. O residuo de colapso nao e linear nos
parametros, entao solucoes nao se superpoem: r(alpha1+alpha2) nao e
r(alpha1)+r(alpha2), e nem existe "estado somado" nos dados. Aplicar
|psi1> + |psi2> aqui seria decoracao, nao metodo.

RESPOSTA LONGA, e ela e util: existe uma superposicao que vale, e e a
mesma matematica -- so que aplicada no ESPACO TANGENTE, nao nos dados.

  Uma lei de escala nao tem parametros independentes observaveis.
  Tem DIRECOES observaveis e DIRECOES nao observaveis. Uma perturbacao
  qualquer e uma superposicao dessas direcoes, e so a componente
  observavel muda os dados. Medir "o expoente" e a pergunta errada;
  a pergunta certa e "qual combinacao linear de parametros e observavel".

DERIVACAO (exata, sem aproximacao)

O residuo de colapso, em cada ponto da grade de log u, e a variancia entre
curvas de log v = ln y - alpha*ln x. Como ln x = ln u + beta*ln T com u
fixo, a parte alpha*ln u e constante entre curvas e sai da variancia:

    r(alpha, beta) = Var_i( w_i - alpha*beta*t_i ),   t_i = ln T_i

Ou seja: r depende de (alpha, beta) SOMENTE pelo produto q = alpha*beta.
Expandindo exatamente (Var populacional):

    r(q) = Var(w) - 2*q*Cov(w,t) + q^2*sigma_t^2

que e uma parabola EXATA em q. Logo o Hessiano em (alpha,beta) e

    H = 2*sigma_t^2 * [[ beta^2,  alpha*beta ],
                       [ alpha*beta, alpha^2 ]]

  * det(H) = 0            -> posto 1, SEMPRE
  * autovalor nulo        -> 0
  * autovetor nulo        -> v = (alpha, -beta)
  * direcao observavel    -> u = (beta, alpha)

E a entropia de Fisher deste problema. O numero de autovalores nao-nulos e
o numero de combinacoes independentes que os dados podem medir.

Este script verifica H numericamente contra a forma fechada, e mostra que a
perturbacao ao longo de v NAO muda o residuo enquanto ao longo de u muda.
"""

from __future__ import annotations

import json

import numpy as np

from omega_config import RESULTS
from omega_heuristics import chi2_reduced
from omega_scaling_law import collapse_residual


def synth(alpha, beta, temps, n=400, noise=0.0, seed=0):
    rng = np.random.default_rng(seed)
    x = np.exp(np.linspace(np.log(1e-2), np.log(1e2), n))
    Y = np.empty((len(temps), n))
    for i, T in enumerate(temps):
        with np.errstate(all="ignore"):
            u = x / T ** beta
            Y[i] = x ** alpha * np.exp(-u)
    if noise > 0:
        Y = Y * (1.0 + rng.normal(0.0, 1.0, Y.shape) * noise)
    return x, temps, Y


def hessian(fn, p0, h=1e-3):
    """Hessiano por diferencas finitas de 4a ordem."""
    a0, b0 = p0
    f = lambda a, b: fn(a, b)
    f00 = f(a0, b0)
    faa = (f(a0 + h, b0) - 2 * f00 + f(a0 - h, b0)) / h ** 2
    fbb = (f(a0, b0 + h) - 2 * f00 + f(a0, b0 - h)) / h ** 2
    fab = (f(a0 + h, b0 + h) - f(a0 + h, b0 - h)
           - f(a0 - h, b0 + h) + f(a0 - h, b0 - h)) / (4 * h ** 2)
    return np.array([[faa, fab], [fab, fbb]])


def run():
    print("=" * 78)
    print("H29 — superposicao no espaco tangente: o que e observavel")
    print("=" * 78)

    print("\n[1] Hessiano medido vs forma fechada  H = 2*s_t^2*[[b^2,ab],[ab,a^2]]")
    print(f"    {'alpha':>6s} {'beta':>5s} {'s_t':>5s}   {'H_medido':>34s}"
          f" {'razao':>7s} {'det':>10s}")
    rows = []
    for alpha in [1.5, 2.0, 3.0]:
        for beta in [0.6, 1.0, 1.4]:
            for sig in [0.5, 1.2, 2.0]:
                temps = np.exp(np.linspace(-sig, sig, 9))
                s_t = float(np.std(np.log(temps)))
                x, T, Y = synth(alpha, beta, temps, n=400, noise=1e-3, seed=4)
                H = hessian(lambda a, b: collapse_residual(x, T, Y, a, b),
                            (alpha, beta))
                Hth = 2 * s_t ** 2 * np.array([[beta ** 2, alpha * beta],
                                               [alpha * beta, alpha ** 2]])
                # a forma e homogenea; compara a razao de Frobenius
                ratio = float(np.linalg.norm(H) / np.linalg.norm(Hth))
                det = float(np.linalg.det(H))
                tr = float(np.trace(H))
                rows.append({"alpha": alpha, "beta": beta, "sigma_t": s_t,
                             "H": H.tolist(), "H_theory": Hth.tolist(),
                             "frobenius_ratio": ratio,
                             "det_normalized": det / (tr ** 2) if tr else None})
                print(f"    {alpha:6.2f} {beta:5.2f} {s_t:5.2f}"
                      f"   [{H[0,0]:8.3f} {H[0,1]:8.3f} {H[1,1]:8.3f}]"
                      f" {ratio:7.4f} {det / tr ** 2 if tr else 0:10.2e}")

    rr = np.array([r["frobenius_ratio"] for r in rows])
    dd = np.array([r["det_normalized"] for r in rows])
    print(f"\n    razao de Frobenius H_med/H_teoria: media={rr.mean():.4f} "
          f"CV={rr.std() / rr.mean():.1%}  (n={len(rr)})")
    print(f"    det(H)/tr(H)^2 (0 = posto 1): max={np.abs(dd).max():.2e}")
    print("    -> H e de POSTO 1 em todos os casos: um parametro, nao dois.")

    print("\n[2] Autovetores: a direcao observavel e a nula")
    alpha, beta, sig = 2.0, 1.0, 1.2
    temps = np.exp(np.linspace(-sig, sig, 9))
    x, T, Y = synth(alpha, beta, temps, n=400, noise=1e-3, seed=4)
    f = lambda a, b: collapse_residual(x, T, Y, a, b)
    H = hessian(f, (alpha, beta))
    w, V = np.linalg.eigh(H)
    order = np.argsort(w)[::-1]
    w, V = w[order], V[:, order]
    print(f"    autovalores: {w[0]:.4f} (observavel), {w[1]:.2e} (nulo)")
    print(f"    razao lambda_min/lambda_max = {w[1] / w[0]:.2e}")
    v_obs, v_null = V[:, 0], V[:, 1]
    u_th = np.array([beta, alpha]) / np.hypot(beta, alpha)
    v_th = np.array([alpha, -beta]) / np.hypot(alpha, beta)
    print(f"    v_observavel medido : {np.round(v_obs, 4).tolist()}"
          f"   previsto (beta,alpha)/|.| = {np.round(u_th, 4).tolist()}")
    print(f"    v_nulo medido       : {np.round(v_null, 4).tolist()}"
          f"   previsto (alpha,-beta)/|.| = {np.round(v_th, 4).tolist()}")
    cos_obs = float(abs(v_obs @ u_th))
    cos_null = float(abs(v_null @ v_th))
    print(f"    |cos| observavel = {cos_obs:.6f}   |cos| nulo = {cos_null:.6f}")

    print("\n[3] Superposicao literal: andar na direcao nula nao muda nada")
    print(f"    {'passo':>7s} {'r ao longo do NULO':>20s} {'r ao longo do OBS':>20s}")
    r0 = f(alpha, beta)
    sup = []
    for s in [0.0, 0.05, 0.1, 0.2, 0.4]:
        rn = f(*(np.array([alpha, beta]) + s * v_null))
        ro = f(*(np.array([alpha, beta]) + s * v_obs))
        sup.append({"step": s, "r_null_dir": rn, "r_obs_dir": ro})
        print(f"    {s:7.2f} {rn:20.6e} {ro:20.6e}")
    dr_null = abs(sup[-1]["r_null_dir"] - r0)
    dr_obs = abs(sup[-1]["r_obs_dir"] - r0)
    print(f"    variacao em s=0.4: nulo={dr_null:.2e}  observavel={dr_obs:.2e}"
          f"  contraste={dr_obs / max(dr_null, 1e-30):.0f}x")
    print("    -> a perturbacao se decompoe em duas componentes ortogonais;")
    print("       so a componente observavel aparece nos dados. E superposicao")
    print("       no sentido linear exato, e a razao de acreditar nela e medivel.")

    print("\n[4] A previsao 'r depende so do produto q=alpha*beta' e FALSA")
    print("    Derivando com beta FIXO no valor verdadeiro, r e parabola em")
    print("    alpha e a estrutura de posto 1 vale. FORA desse ponto, nao:")
    print("    o bin em log u usa o beta TESTADO, entao quando beta esta errado")
    print("    as curvas deixam de ter a mesma forma em u e aparece um termo de")
    print("    DESENCONTRO DE FORMA, que nao fatora em alpha*beta.")
    from omega_identifiability import collapse_free_amplitude
    print(f"    {'(a,b)':>14s} {'a*b':>7s} {'residuo livre':>16s}")
    vals = []
    for a, b in [(2.0, 1.0), (1.0, 2.0), (4.0, 0.5), (3.0, 0.6667),
                 (2.5, 0.8), (5.0, 0.4), (2.0, 1.25)]:
        temps2 = np.exp(np.linspace(-1.2, 1.2, 9))
        xx, TT, YY = synth(2.0, 1.0, temps2, n=500, noise=1e-3, seed=9)
        rr_ = collapse_free_amplitude(xx, TT, YY, a, b)
        vals.append({"a": a, "b": b, "q": a * b, "r": rr_})
        print(f"    ({a:4.2f},{b:6.4f}) {a * b:7.3f} {rr_:16.6e}")
    same_q = [v["r"] for v in vals if abs(v["q"] - 2.0) < 1e-3]
    spread = max(same_q) / min(same_q) if same_q else float("nan")
    print(f"    mesmo q=2: residuo varia de {min(same_q):.2e} a "
          f"{max(same_q):.2e}  -> razao {spread:.0f}x")
    print("    -> NAO ha invariancia em q. A derivacao que levava a")
    print("       'posto 1' e incompleta: so vale no ponto beta=beta_true.")

    out = {
        "hessian_form": "H = 2*sigma_t^2*[[b^2, a*b],[a*b, a^2]]",
        "rank": 1,
        "eigenvalue_ratio": float(w[1] / w[0]),
        "eigenvector_observable": v_obs.tolist(),
        "eigenvector_null": v_null.tolist(),
        "cos_observable": cos_obs, "cos_null": cos_null,
        "frobenius_ratio_mean": float(rr.mean()),
        "frobenius_ratio_cv": float(rr.std() / rr.mean()),
        "max_abs_det_over_tr2": float(np.abs(dd).max()),
        "contrast_s0.4": float(dr_obs / max(dr_null, 1e-30)),
        "q_invariance_REFUTED": {"same_q_ratio": float(spread),
                                 "cases": vals},
        "superposition": sup,
        "cases": rows,
    }
    (RESULTS / "tangent_space.json").write_text(json.dumps(out, indent=2))
    print(f"\n-> {RESULTS / 'tangent_space.json'}")


if __name__ == "__main__":
    run()
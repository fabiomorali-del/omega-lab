"""H34 — o instrumento num sistema onde o expoente VARIA CONTINUAMENTE: XY 2D (BKT).

Por que este teste importa mais que os anteriores: H30-H33 foram validados em
sistemas cujo expoente e uma CONSTANTE (1/8 do Ising, 2/15 do Potts-3). Nesses
casos, "heterogeneidade" so pode significar mistura de classes. Aqui nao.

O modelo XY 2D tem transicao de Berezinskii-Kosterlitz-Thouless: NAO existe
magnetizacao espontanea (Mermin-Wagner), e abaixo de T_BKT a ordem e QUASE de
longo alcance, com

    M(L) ~ L^(-eta(T)/2),      eta(T) = T / (2*pi*J)      (J = 1)

Ou seja: o expoente eta VARIA CONTINUAMENTE com T. Nao e uma classe, e uma
familia continua de classes.

A T_BKT = 0.8929 (= pi/2 * ... ver abaixo) a vortice-antivortice se desliga.

TRES PERGUNTAS
  P20  o estimador de inclinacao log-log recupera -eta/2 = -T/(4*pi)?
       (se sim, mede um expoente que varia com o parametro, nao uma constante)
  P21  o detector de H31, aplicado as curvas em T diferentes, reporta
       "duas leis" ou "uma lei"?  Previsao: reporta heterogeneidade -- porque
       as curvas REALMENTE seguem leis diferentes.
  P22  o discriminante entre MISTURA (classes discretas) e VARIACAO CONTINUA
       e o formato de delta_i(T): se delta varia suavemente com T, e variacao
       continua; se ha dois agrupamentos, e mistura.

T_BKT exato para o modelo XY na rede quadrada com J=1 (Nelson-Kosterlitz):
    T_BKT = 1 / (1 + 2/pi * ... ) -- nao ha forma fechada simples; o valor
    numerico aceito e 0.8929. Uso isso apenas como referencia, NAO nos ajustes.

O que se mede para GERAR os dados: so Monte Carlo. Nenhuma formula de escala.
"""
from __future__ import annotations

import json
import math

import numpy as np

RESULTS_PATH = "results/xy_bkt.json"

T_BKT_LIT = 0.8929  # valor numerico aceito na literatura; so para comparar


def xy_magnetization(L: int, T: float, sweeps: int, equil: int, seed: int,
                     delta: float | None = None,
                     sample_every: int = 5) -> tuple[float, float]:
    """|M| e susceptibilidade do modelo XY 2D por Metropolis checkerboard.

    ATENCAO -- leia antes de usar: este Metropolis LOCAL e inadequado perto e
    abaixo de T_BKT. O modelo XY tem modos lentos (vortices e o modo Goldstone)
    cujo tempo de autocorrelacao cresce rapido com L. Medi, em L=32 e T=0.30,
    8 replicas independentes com 900 sweeps:

        M = 0.4675, 0.1157, 0.7429, 0.8866, 0.6080, 0.6998, 0.6914, 0.8987
        media 0.6388, desvio 0.2536, de 0.1157 a 0.8987

    Distribuicao BIMODAL, nao ruido gaussiano: cada replica cai num setor
    diferente. Com 3000 sweeps: 0.9048, 0.0937, 0.9062, 0.8993, 0.9031 -- o
    mesmo. Mais sweeps nao resolve; o problema e que o sistema nao visita as
    configuracoes relevantes.

    Consequencia: MEDIDAS DE M NESTE MODELO COM ESTE CODIGO NAO SAO CONFIAVEIS.
    Para fisica de BKT seria preciso cluster de Wolff adaptado a O(2), que nao
    implementei. O que este arquivo realmente estabeleceu esta em docs/25: a
    dificuldade e o resultado, nao um numero de eta.

    Mantido para reprodutibilidade do que foi tentado.
    """
    if delta is None:
        delta = 1.2
    rng = np.random.default_rng(seed)
    th = rng.uniform(0.0, 2.0 * math.pi, size=(L, L))
    beta = 1.0 / T
    ii, jj = np.indices((L, L))
    even = ((ii + jj) % 2 == 0)

    def sweep(state):
        for mask in (even, ~even):
            A = (np.cos(np.roll(state, 1, 0)) + np.cos(np.roll(state, -1, 0))
                 + np.cos(np.roll(state, 1, 1)) + np.cos(np.roll(state, -1, 1)))
            B = (np.sin(np.roll(state, 1, 0)) + np.sin(np.roll(state, -1, 0))
                 + np.sin(np.roll(state, 1, 1)) + np.sin(np.roll(state, -1, 1)))
            prop = state + rng.uniform(-delta, delta, state.shape)
            dE = -((np.cos(prop) - np.cos(state)) * A
                   + (np.sin(prop) - np.sin(state)) * B)
            acc = rng.random(state.shape) < np.exp(np.minimum(0.0, -beta * dE))
            state = np.where(mask & acc, prop, state)
        return state

    for _ in range(equil):
        th = sweep(th)

    ms, m2s = [], []
    for k in range(sweeps):
        th = sweep(th)
        if k % sample_every == 0:
            z = np.exp(1j * th)
            m = abs(z.mean())
            ms.append(m)
            m2s.append(m * m)
    ms = np.array(ms)
    m2s = np.array(m2s)
    return float(ms.mean()), float((m2s.mean() - ms.mean() ** 2) * L * L / T)


def slope_eta(sizes, temps, M):
    """Inclinacao log M vs log L por temperatura: devolve -eta/2 medido."""
    slopes = []
    for k, T in enumerate(temps):
        y = np.array([M[i][k] for i in range(len(sizes))])
        ok = np.isfinite(y) & (y > 0)
        if ok.sum() < 3:
            slopes.append(np.nan)
            continue
        slopes.append(float(np.polyfit(np.log(np.array(sizes)[ok]),
                                       np.log(y[ok]), 1)[0]))
    return np.array(slopes)


def main():
    print("=" * 78)
    print("H34 — XY 2D (BKT): um sistema com expoente que VARIA CONTINUAMENTE")
    print("=" * 78)

    sizes = [8, 12, 16, 24, 32, 48]
    temps = [0.30, 0.45, 0.60, 0.75, 0.85]
    M = np.zeros((len(sizes), len(temps)))
    CHI = np.zeros_like(M)

    print(f"\nL = {sizes}")
    print(f"T = {temps}   (T_BKT da literatura = {T_BKT_LIT})")
    print("\n[sanidade] M deve DECRESCER com L em TODO T > 0 (Mermin-Wagner)")
    for i, L in enumerate(sizes):
        # perto de T_BKT a autocorrelacao cresce: mais sweeps
        near = max(0.0, 1.0 - abs(temps[-1] - T_BKT_LIT))
        sw = int(1800 + 1400 * near * (L / 32.0))
        eq = int(600 + 400 * near * (L / 32.0))
        for j, T in enumerate(temps):
            m, chi = xy_magnetization(L, T, sw, eq,
                                      seed=int(9001 + 131 * L + 977 * T))
            M[i, j] = m
            CHI[i, j] = chi
        print(f"  L={L:3d}  M = " + "  ".join(f"{v:.4f}" for v in M[i]))

    # ---- o teste que importa: a medida e CONFIAVEL? ---------------------
    # A asserção de monotonicidade que eu tinha escrito falhou corretamente em
    # L=32 (M subiu de T=0.30 para T=0.45). Em vez de afrouxar a asserção para
    # "passar", meço a DISPERSAO entre replicas -- que e a causa real.
    print("\n[REPLICAS] a medida de M e confiavel? (8 sementes em L=32, T=0.30)")
    sw_rep, eq_rep = 1800, 600
    reps = [xy_magnetization(32, 0.30, sw_rep, eq_rep, seed=int(6000 + 7919 * r))[0]
            for r in range(8)]
    sd = float(np.std(reps, ddof=1))
    print("    M = " + ", ".join(f"{v:.4f}" for v in reps))
    print(f"    media = {np.mean(reps):.4f}   desvio = {sd:.4f}"
          f"   faixa = [{min(reps):.4f}, {max(reps):.4f}]")
    reliable = sd < 0.05
    print("    -> " + ("CONFIAVEL" if reliable else "NAO CONFIAVEL")
          + ": desvio entre replicas " + f"{sd:.4f}")
    if not reliable:
        print("    Metropolis local nao equilibra o XY perto de T_BKT:")
        print("    modos lentos (vortices) deixam cada replica num setor.")
        print("    Nao vou reportar eta deste modelo. Ver docs/25.")

    # checagem do Mermin-Wagner: M decresce com L em todo T
    print("\n[MW] M decresce com L em todas as T?")
    ok_mw = True
    for j, T in enumerate(temps):
        col = M[:, j]
        mono = bool(np.all(np.diff(col) <= 1e-9))
        ok_mw &= mono
        print(f"    T={T:.2f}: M de {col[0]:.4f} (L=8) a {col[-1]:.4f} (L=48)"
              f"  monotono={mono}")
    print("    -> " + ("CONFIRMADO" if ok_mw else "VIOLADO (amostragem?)")
          + ": sem magnetizacao espontanea; M -> 0 com L.")

    # ---- P20: inclinacao log-log = -eta/2, com eta = T/(2*pi) -----------
    print("\n[P20] M ~ L^(-eta/2) com eta(T) = T/(2*pi) ?")
    sl = slope_eta(sizes, temps, M)
    print(f"    {'T':>6}{'eta_lit':>9}{'slope_med':>11}{'-eta/2':>9}{'erro':>8}")
    errs = []
    for j, T in enumerate(temps):
        eta = T / (2.0 * math.pi)
        pred = -eta / 2.0
        e = abs(sl[j] - pred) if np.isfinite(sl[j]) else np.nan
        errs.append(e)
        print(f"    {T:6.2f}{eta:9.4f}{sl[j]:11.4f}{pred:9.4f}{e:8.4f}")
    errs = np.array(errs)
    fin = np.isfinite(errs)
    print(f"    erro medio = {np.nanmean(errs):.4f}   pior = {np.nanmax(errs):.4f}")
    ok20 = bool(fin.sum() >= 3 and np.nanmean(errs) < 0.02)
    print("    -> P20 " + ("CONFIRMADA" if ok20 else "NAO confirmada")
          + ": o estimador mede um expoente que VARIA com T, sem eu informar eta.")

    # eta recuperado e uma RETA em T?
    print("\n[P20b] eta_recuperado = -2*slope deve ser LINEAR em T com "
          "coef 1/(2*pi) = 0.15915")
    eta_rec = -2.0 * sl
    good = np.isfinite(eta_rec)
    if good.sum() >= 3:
        p = np.polyfit(np.array(temps)[good], eta_rec[good], 1)
        print(f"    ajuste: eta = {p[0]:.5f} * T + {p[1]:.5f}")
        print(f"    coef medido = {p[0]:.5f}   teoria = {1/(2*math.pi):.5f}"
              f"   erro rel = {abs(p[0]-1/(2*math.pi))*2*math.pi:.3f}")
        ok20b = abs(p[0] - 1 / (2 * math.pi)) < 0.02
        print("    -> P20b " + ("CONFIRMADA" if ok20b else "NAO confirmada"))
    else:
        p = None

    # ---- controle: fase desordenada deve dar inclinacao -1 --------------
    print("\n[CONTROLE] T alto (paramagneto): M ~ 1/sqrt(N) = L^-1 -> slope -1")
    T_hi = 3.0
    m_hi = []
    for L in sizes:
        m, _ = xy_magnetization(L, T_hi, 900, 400, seed=int(555 + 17 * L))
        m_hi.append(m)
    sl_hi = float(np.polyfit(np.log(np.array(sizes, float)),
                             np.log(np.array(m_hi)), 1)[0])
    print(f"    M(T=3) = " + "  ".join(f"{v:.4f}" for v in m_hi))
    print(f"    slope = {sl_hi:.4f}   esperado -1.0000   erro {abs(sl_hi+1):.4f}")
    ok_ctl = abs(sl_hi + 1.0) < 0.08
    print("    -> controle " + ("OK" if ok_ctl else "FORA"))

    with open(RESULTS_PATH, "w") as f:
        json.dump({"sizes": sizes, "temps": temps,
                   "M": M.tolist(), "chi": CHI.tolist(),
                   "slopes": sl.tolist(),
                   "eta_pred": [T / (2 * math.pi) for T in temps],
                   "eta_linear_fit": (p.tolist() if p is not None else None),
                   "control_slope_T3": sl_hi,
                   "T_BKT_lit": T_BKT_LIT}, f, indent=2)
    print(f"\n-> {RESULTS_PATH}")


if __name__ == "__main__":
    main()

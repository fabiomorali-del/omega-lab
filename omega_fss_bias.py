"""Derivacao: por que o residuo de colapso e viesado para b=0, e o estimador correto.

Ansatz FSS:  M(T,L) = L^{-b} f(x),  x = (T-Tc) L^{1/nu}
Em log:      log M_i(x) = -b log L_i + log f(x)      (se o colapso for EXATO)

O residuo implementado e  R = mean_x Var_i[ log M_i(x) ].
Substituindo a identidade acima:
    Var_i[ -b log L_i + log f(x) ] = Var_i[ -b log L_i ] = b^2 Var_i(log L_i)
                                   ^ independente de x, e independente de f!

Entao, mesmo com colapso PERFEITO,
    R(b, nu) = b^2 Var_i(log L_i) + <erros de interpolacao/truncagem>
e o minimo em b cai em b -> 0.  Nao e bug do otimizador: e estrutural.
Qualquer b != 0 paga b^2 Var(log L) e o otimizador nao tem como distingui-lo
de "amplitude da curva mestra".

O estimador correto separa MEDIA de VARIANCIA:
    D_ij(x) = log M_i(x) - log M_j(x) = -b log(L_i/L_j) + desvio
  -> b sai da MEDIA de D_ij em x:      b_ij = -<D_ij> / log(L_i/L_j)
  -> a qualidade do colapso sai da VARIANCIA de D_ij em x, que NAO depende de b.
"""
import math
import numpy as np


def fss_master(sizes, temps, M, tc, b, nu, n_grid=60):
    """Devolve a grade comum x e a matriz de log M interpolada nas curvas."""
    curves = []
    for i, L in enumerate(sizes):
        x = (np.asarray(temps, float) - tc) * L ** (1.0 / nu)
        y = np.asarray(M[i], float)
        ok = np.isfinite(x) & np.isfinite(y) & (y > 0)
        if ok.sum() < 4:
            continue
        o = np.argsort(x[ok])
        curves.append((L, x[ok][o], y[ok][o]))
    if len(curves) < 2:
        return None
    lo = max(c[1][0] for c in curves)
    hi = min(c[1][-1] for c in curves)
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        return None
    grid = np.linspace(lo, hi, n_grid)
    Ls = np.array([c[0] for c in curves], float)
    # log M SEM o fator L^-b: comparo as formas cruas
    Y = np.vstack([np.interp(grid, c[1], np.log(c[2])) for c in curves])
    return grid, Ls, Y


def b_old(sizes, temps, M, tc, nu):
    """Residuo como implementado: mean_x Var_i(log M_i(x) * L_i^b)."""
    r = fss_master(sizes, temps, M, tc, 0.0, nu)
    if r is None:
        return np.inf
    grid, Ls, Y = r
    best, bb = np.inf, 0.0
    for b in np.linspace(-0.5, 0.5, 201):
        Z = Y + b * np.log(Ls)[:, None]
        R = float(np.mean(np.var(Z, axis=0)))
        if R < best:
            best, bb = R, b
    return bb


def b_pairwise(sizes, temps, M, tc, nu):
    """b pela MEDIA dos log-razoes (o termo que o residuo de variancia mata).

    Devolve (b, qualidade) onde qualidade = desvio de D_ij em x, que mede o
    colapso SEM depender de b.
    """
    r = fss_master(sizes, temps, M, tc, 0.0, nu)
    if r is None:
        return np.nan, np.inf
    grid, Ls, Y = r
    num, den, qual = 0.0, 0.0, []
    for i in range(len(Ls)):
        for j in range(i + 1, len(Ls)):
            D = Y[i] - Y[j]
            lo = math.log(Ls[i] / Ls[j])
            # D = -b*lo  =>  b = -mean(D)/lo
            num += lo * (-np.mean(D))
            den += lo * lo
            qual.append(np.std(D - np.mean(D)))
    return num / den, float(np.mean(qual))

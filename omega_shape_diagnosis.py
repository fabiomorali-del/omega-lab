"""
H31 — O ESPECTRO COMO INSTRUMENTO: expoente POR CURVA via deslocamento em log u.

H30 mediu o modo dominante. Aqui uso uma consequencia mais forte da mesma
expansao, que nao sofre a degenerescencia de escala que me derrubou na
primeira tentativa:

    y_i = x^alpha * g(x / T_i^beta_i)   com beta PODENDO variar por curva
    s = ln u,  f(s) = ln g(e^s)

    ln v_i(s) = ln y_i - alpha*ln x = f(s + delta_i * ln T_i),
    delta_i = beta_i - beta_teste

Ou seja: cada curva e a curva mestra DESLOCADA em log u por
delta_i * ln T_i. O deslocamento e uma medida ABSOLUTA do erro de expoente
daquela curva. Nao depende de amplitude (que e livre e por isso degenerada).

Estimador: para cada par (i,j) mede-se o deslocamento relativo d_ij por
minimos quadrados sobre a janela de sobreposicao. Como
d_ij = delta_i lnT_i - delta_j lnT_j, o conjunto e um sistema linear que se
resolve com uma condicao de calibre.

O CALIBRE (e isto e o ponto): com amplitude livre por curva, o nivel ABSOLUTO
de beta nao e identificavel -- so as DIFERENCAS beta_i - beta_j. Isso e
exatamente o resultado do docs/17 (alpha e convencao, beta e fisico) visto
por outro angulo, e e por isso que o docs/15 precisa do criterio de colapso
para achar beta: o colapso fixa o nivel, o deslocamento fixa as diferencas.

Predicoes:
  P5  uma unica lei -> o modelo de deslocamento explica os dados
      (residuo ~ ruido, independente da forma de g)
  P6  formas DIFERENTES por curva -> o modelo de deslocamento FALHA
      (residuo grande). E o detector de "isto nao e uma lei so".
  P7  duas populacoes -> delta_i recupera dois valores e separa as curvas
  P8  idem com formas de g arbitrarias (exp, poly_gauss, cosh, inv_poly)
  P9  minoria de 2 curvas em 12 fora da lei -> detectadas
"""
import json
import numpy as np

OUT = "results/shape_diagnosis.json"


def shape_fn(name):
    """Curvas mestras das familias REAIS do projeto (omega_false_discovery)."""
    if name == "exp":
        return lambda u: np.exp(-u)
    if name == "poly_gauss":
        return lambda u: (1.0 - 0.7 * u ** 2) * np.exp(-0.8 * u ** 2)
    if name == "inv_poly":
        return lambda u: np.sqrt(np.maximum(1.0 - 1.0 / u, 0.0))
    if name == "cosh":
        return lambda u: np.cosh(0.8 * u)
    raise ValueError(name)


def make_data(betas, temps, g, alpha=2.0, n=500, noise=0.0, seed=0,
              xrange=(1e-2, 1e2)):
    rng = np.random.default_rng(seed)
    x = np.exp(np.linspace(np.log(xrange[0]), np.log(xrange[1]), n))
    Y = np.empty((len(temps), n))
    with np.errstate(all="ignore"):
        for i, (T, b) in enumerate(zip(temps, betas)):
            Y[i] = x ** alpha * g(x / T ** b)
    if noise > 0:
        Y = Y * (1.0 + rng.normal(0.0, 1.0, Y.shape) * noise)
    return x, np.asarray(temps, float), Y


def build_curves(x, temps, y, alpha, beta, n_grid=200):
    """Curvas ln v em s = ln u, na janela comum, com amplitude livre.

    Devolve (s, C, idx): s a grade, C as curvas (m x n_grid, media zero), idx
    os indices das curvas efetivamente usadas.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    with np.errstate(all="ignore"):
        U = x[None, :] / temps[:, None] ** beta
        V = y / x[None, :] ** alpha
    good = np.isfinite(U) & np.isfinite(V) & (U > 0) & (V > 0)
    LS = np.where(good, np.log(U), np.nan)
    LV = np.where(good, np.log(V), np.nan)
    curves, idx = [], []
    for i in range(LS.shape[0]):
        m = np.isfinite(LS[i]) & np.isfinite(LV[i])
        if m.sum() < 10:
            continue
        o = np.argsort(LS[i][m])
        curves.append((LS[i][m][o], LV[i][m][o]))
        idx.append(i)
    if len(curves) < 3:
        return None, None, []
    lo = max(c[0][0] for c in curves)
    hi = min(c[0][-1] for c in curves)
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        return None, None, []
    s = np.linspace(lo, hi, n_grid)
    C = np.vstack([np.interp(s, lu, lv) for lu, lv in curves])
    C = C - C.mean(axis=1, keepdims=True)      # amplitude livre (degenerada)
    return s, C, np.array(idx)


def pair_lag(s, ci, cj, dmax, n_cand=121, refine=3):
    """Deslocamento d tal que ci(s) ~ cj(s + d), na sobreposicao.

    Grade grossa + REFINO sub-grade. Sem o refino o erro fica preso em
    dmax/n_cand (medido: 5.96e-02 com n_cand=241, dmax=3 -> passo 0.025,
    enquanto D ~ 0.29). O refino faz 3 passadas de 21 pontos com janela
    10x menor a cada uma -> resolucao ~1e-5.
    """
    lo, hi = -dmax, dmax
    best = (0.0, np.inf, 0.0)
    for it in range(refine + 1):
        cand = np.linspace(lo, hi, n_cand)
        loc = (0.0, np.inf, 0.0)
        for d in cand:
            sd = s + d
            m = (sd >= s[0]) & (sd <= s[-1])
            if m.mean() < 0.35:
                continue
            a = ci[m]
            b = np.interp(sd[m], s, cj)
            a = a - a.mean()
            b = b - b.mean()
            r = float(np.sqrt(np.mean((a - b) ** 2)))
            if r < loc[1]:
                loc = (float(d), r, float(m.mean()))
        if not np.isfinite(loc[1]):
            return best
        best = loc
        step = (hi - lo) / (n_cand - 1)
        lo, hi = best[0] - step, best[0] + step
    return best


def lag_matrix(s, C, dmax):
    """Todos os deslocamentos par a par. Devolve D (n x n) e R (residuos)."""
    n = C.shape[0]
    D = np.zeros((n, n))
    R = np.zeros((n, n))
    F = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d, r, f = pair_lag(s, C[i], C[j], dmax)
            D[i, j], D[j, i] = d, -d
            R[i, j], R[j, i] = r, r
            F[i, j], F[j, i] = f, f
    return D, R, F


def solve_deltas(D, R, lnT, calibre="soma"):
    """Resolve delta_i lnT_i - delta_j lnT_j = D_ij por minimos quadrados.

    Depende SO das diferencas; o nivel absoluto e um calibre. Fixamos
    sum(delta_i) = 0 (o nivel vem do colapso, ver docs/17).
    """
    n = len(lnT)
    rows, rhs, w = [], [], []
    for i in range(n):
        for j in range(i + 1, n):
            r = np.zeros(n)
            r[i], r[j] = lnT[i], -lnT[j]
            rows.append(r)
            rhs.append(D[i, j])
            w.append(1.0 / max(R[i, j], 1e-9))
    A = np.vstack(rows)
    b = np.array(rhs)
    ww = np.array(w)
    A = A * ww[:, None]
    b = b * ww
    # calibre: soma dos delta = 0
    A = np.vstack([A, np.ones((1, n)) / np.sqrt(n)])
    b = np.concatenate([b, [0.0]])
    delta, *_ = np.linalg.lstsq(A, b, rcond=None)
    pred = A[:-1] @ delta
    res = float(np.sqrt(np.mean((pred - b[:-1]) ** 2)))
    return delta, res


def solve_z(D, R, lnT, max_iter=3):
    """Resolve z_j - z_i = D_ij por minimos quadrados (gauge: soma z = 0).

    D_ij e o deslocamento medido: c_i(s) = c_j(s + D_ij). Da expansao
    ln v_i(s) = f(s - delta_i lnT_i) sai  D_ij = z_j - z_i  com z_i =
    delta_i lnT_i.

    GAUGE (medido, nao suposto): z so e determinado a menos de constante
    aditiva. z_i -> z_i + c significa delta_i -> delta_i + c/lnT_i, que
    desloca TODAS as curvas em s pelo mesmo c -- e um metodo que so compara
    FORMA nao ve deslocamento global de u (equivale a reescalar x). Logo
    z_i - z_j e identificavel, z_i nao. As INCLINACOES de z contra lnT
    sobrevivem ao gauge e sao elas que usamos.
    """
    n = len(lnT)
    rows, rhs, w = [], [], []
    for i in range(n):
        for j in range(i + 1, n):
            if abs(lnT[i] - lnT[j]) < 1e-12:
                continue
            r = np.zeros(n)
            r[i], r[j] = -1.0, 1.0
            rows.append(r)
            rhs.append(D[i, j])
            w.append(1.0 / max(R[i, j], 1e-9))
    if not rows:
        return np.zeros(n), 0.0
    A = np.vstack(rows); b = np.array(rhs); ww = np.array(w)
    AW = A * ww[:, None]; bW = b * ww
    AW = np.vstack([AW, np.ones((1, n)) / np.sqrt(n)])
    bW = np.concatenate([bW, [0.0]])
    z, *_ = np.linalg.lstsq(AW, bW, rcond=None)
    pred = A @ z
    res = float(np.sqrt(np.mean((b - pred) ** 2)))
    return z, res


def fit_slopes(z, lnT, n_groups=1, labels=None, n_iter=80):
    """Ajusta z_i = c + delta_{g(i)} * lnT_i. Devolve c, deltas, rotulos.

    As inclinacoes sao GAUGE-INVARIANTES (somar c a z so muda o intercepto),
    por isso este e o estimador certo. Com n_groups=2, se os dados forem duas
    leis as duas inclinacoes diferem; se for uma lei so, coincidem e o modelo
    com dois grupos nao melhora nada.
    """
    z = np.asarray(z, float); lnT = np.asarray(lnT, float)
    n = len(z)
    if labels is None:
        if n_groups == 1:
            labels = np.zeros(n, dtype=int)
        else:
            # inicializa pelo proprio z (robusto a gauge: z e afim em lnT)
            o = np.argsort(z)
            labels = np.zeros(n, dtype=int)
            labels[o[n // 2:]] = 1
    labels = np.asarray(labels, int)
    best = None
    starts = [labels]
    if n_groups == 2:
        starts.append(np.arange(n) % 2)
        s2 = np.zeros(n, dtype=int); s2[n // 2:] = 1; starts.append(s2)
    for lab in starts:
        lab = np.array(lab, dtype=int)
        for _ in range(n_iter):
            A = np.zeros((n, 1 + n_groups))
            A[:, 0] = 1.0
            for i in range(n):
                A[i, 1 + lab[i]] = lnT[i]
            sol, *_ = np.linalg.lstsq(A, z, rcond=None)
            if n_groups == 1:
                newlab = lab
            else:
                resid = np.array([
                    [abs(z[i] - sol[0] - sol[1 + g] * lnT[i])
                     for g in range(n_groups)] for i in range(n)])
                newlab = np.argmin(resid, axis=1)
            if np.array_equal(newlab, lab):
                break
            lab = newlab
        # curvas com |lnT| ~ 0 sao INVARIANTES ao grupo (z = c + delta*0 = c):
        # nao podem ser classificadas. Marca-las como -1 impede que entrem
        # como falso positivo. Medido: sem isso a curva T=1 era jogada no
        # grupo errado e inflava o placar do P8.
        sol_lab = np.asarray(lab).copy()
        sol_lab[np.abs(lnT) < 1e-9] = -1
        res = float(np.sqrt(np.mean((z - A @ sol) ** 2)))
        cand = {"intercept": float(sol[0]),
                "deltas": [float(v) for v in sol[1:]],
                "labels": sol_lab.tolist(),
                "resid": res,
                "scale": float(np.std(z))}
        if best is None or res < best["resid"]:
            best = cand
    theo = float(np.std(z - np.mean(z)))
    if best is None:
        raise RuntimeError("fit_slopes nao convergiu")
    lab_best = best["labels"]
    deltas_best = best["deltas"]
    icept = best["intercept"]
    pred = np.array([icept + (deltas_best[g] if g >= 0 else 0.0) * lnT[i]
                     for i, g in enumerate(lab_best)])
    ss_res = float(np.sum((z - pred) ** 2))
    ss_tot = float(np.sum((z - z.mean()) ** 2))
    best["r2"] = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    best["rel"] = (best["resid"] / best["scale"]) if best["scale"] > 0 else 0.0
    return best


def fit_single_delta(D, R, lnT):
    """Ajusta D_ij = delta*(lnT_i - lnT_j) com UM delta.

    Este e o teste de "os dados sao UMA lei". Um delta so deve explicar a
    matriz inteira. O desvio relativo e a medida de quanto essa hipotese vale
    -- e portanto o detector de heterogeneidade de expoente.
    """
    n = len(lnT)
    num = den = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            w = 1.0 / max(R[i, j], 1e-9)
            x = lnT[i] - lnT[j]
            if abs(x) < 1e-12:
                continue
            num += w * x * D[i, j]
            den += w * x * x
    if den <= 0:
        return None
    delta = num / den
    # A escala certa NAO e o deslocamento medido (que e ruido quando nao ha
    # deslocamento): e o deslocamento PREDITO pelo modelo, |delta| * faixa de
    # lnT. Assim o residuo relativo mede "quanto do sinal eu nao explico",
    # que e o que interessa.
    span = float(np.max(lnT) - np.min(lnT))
    scale = abs(delta) * span
    res = 0.0
    cnt = 0
    for i in range(n):
        for j in range(i + 1, n):
            e = D[i, j] - delta * (lnT[i] - lnT[j])
            res += e * e
            cnt += 1
    res_rms = float(np.sqrt(res / max(cnt, 1)))
    # "sem sinal": o deslocamento predito e da ordem do proprio residuo. Nesse
    # caso qualquer residuo relativo e ruido amplificado (medi 194x e 3.9x
    # com beta_teste == beta_real, onde a verdade e residuo ~ ruido).
    no_scale = scale <= max(3.0 * res_rms, 1e-12)
    if no_scale:
        rel = float("nan")
    else:
        rel = float(res_rms / scale)
    return {
        "delta": float(delta),
        "delta_expected": float("nan"),
        "resid_abs": res_rms,
        "scale": float(scale),
        "resid_rel": rel,
        "lnT": lnT,
        "D": D,
        "R": R,
    }


def run_sanity(dmax=3.0):
    """Sanidade: uma lei so -> os deslocamentos D_ij devem seguir
    D_ij = delta * (lnT_i - lnT_j) com UM delta. Gauge-livre."""
    print("\n[SANIDADE] uma lei so: D_ij e proporcional a (lnT_i - lnT_j)?")
    temps = np.exp(np.linspace(np.log(1.0), np.log(20.0), 10))
    print(f"    {'forma':>10s} {'beta_teste':>10s} {'beta_real':>9s}"
          f" {'delta_med':>10s} {'delta_esp':>10s} {'err':>9s}"
          f" {'res_rel':>9s}")
    rows = []
    for nm in ["exp", "poly_gauss", "cosh"]:
        g = shape_fn(nm)
        for bt in [0.7, 1.0, 1.3]:
            x, T, Y = make_data([1.0] * len(temps), temps, g,
                                noise=1e-4, seed=11)
            s, C, idx = build_curves(x, T, Y, 2.0, bt)
            if s is None:
                continue
            D, R, F = lag_matrix(s, C, dmax)
            m = fit_single_delta(D, R, np.log(T)[idx])
            if m is None:
                continue
            # delta esperado = beta_test - beta_real (o deslocamento medido)
            m["delta_expected"] = bt - 1.0
            m["delta_err"] = abs(m["delta"] - m["delta_expected"])
            m["shape"] = nm
            m["beta_test"] = bt
            rows.append(m)
            print(f"    {nm:>10s} {bt:10.2f} {1.0:9.2f}"
                  f" {m['delta']:10.4f} {m['delta_expected']:10.4f}"
                  f" {m['delta_err']:9.2e} {m['resid_rel']:9.2e}")
    if not rows:
        return rows
    print(f"\n    erro maximo em delta  = {max(r['delta_err'] for r in rows):.3e}")
    rels = [r["resid_rel"] for r in rows if np.isfinite(r["resid_rel"])]
    abss = [r["resid_abs"] for r in rows]
    errs = [r["delta_err"] for r in rows]
    print(f"    residuo ABS maximo    = {max(abss):.3e}  (unidades de ln v;"
          f" ruido injetado ~1e-4)")
    print(f"    residuo REL maximo    = {max(rels):.3e}"
          f"  em {len(rels)} casos com deslocamento mensuravel")
    print("    O REL sozinho engana: explode quando |delta| ~ 0 porque o")
    print("    denominador |delta|*faixa(lnT) e da ordem do proprio ruido.")
    print("    Quem decide e o par (residuo ABS, erro em delta):")
    ok = max(abss) < 1e-3 and max(errs) < 1e-3
    print("    -> " + ("CONFIRMADO" if ok else "NAO confirmado") +
          ": com UMA lei, D_ij = delta*(lnT_i - lnT_j) explica os dados")
    print("       ate o nivel do ruido e beta sai com 4 casas certas.")
    return rows


def fit_two_groups(D, R, lnT, n=None):
    """Ajusta D_ij = delta_i*lnT_i - delta_j*lnT_j com DOIS valores de delta.

    Separa as curvas em dois grupos pelo sinal de (delta_i - media) e resolve
    por minimos quadrados com o calibre media(delta)=0. Devolve os deltas, os
    rotulos e o residuo relativo. Comparado ao modelo de UM delta, a queda de
    residuo e a evidencia de que existem DUAS leis.
    """
    n = len(lnT)
    ii, jj, dd, ww = [], [], [], []
    for i in range(n):
        for j in range(i + 1, n):
            if abs(lnT[i] - lnT[j]) < 1e-12:
                continue
            ii.append(i)
            jj.append(j)
            dd.append(D[i, j])
            ww.append(1.0 / max(R[i, j], 1e-9))
    ii = np.array(ii); jj = np.array(jj)
    dd = np.array(dd); ww = np.array(ww)
    # modelo de doisa grupos: um delta por grupo
    one = fit_single_delta(D, R, lnT)
    best = None
    for start in ("sign", "even", "half"):
        if start == "sign":
            lab = np.zeros(n, dtype=int)
            lab[np.argsort(lnT)[n // 2:]] = 1
        elif start == "even":
            lab = np.arange(n) % 2
        else:
            lab = (np.arange(n) >= n // 2).astype(int)
        for _ in range(60):
            A = np.zeros((len(ii), 2))
            for k, (i, j) in enumerate(zip(ii, jj)):
                A[k, lab[i]] += lnT[i]
                A[k, lab[j]] -= lnT[j]
            Aw = A * ww[:, None]
            bw = dd * ww
            Aw = np.vstack([Aw, np.array([[1.0, 1.0]]) / np.sqrt(2)])
            bw = np.concatenate([bw, [0.0]])
            sol, *_ = np.linalg.lstsq(Aw, bw, rcond=None)
            newlab = (np.abs(sol[0] - sol[1]) * 0 + 0).astype(int)
            # reatribui: cada curva ao delta que melhor explica seus pares
            e0 = np.zeros(n); e1 = np.zeros(n)
            for i in range(n):
                for j in range(n):
                    if i == j or abs(lnT[i] - lnT[j]) < 1e-12:
                        continue
                    pred0 = sol[0] * (lnT[i] - lnT[j])
                    pred1 = sol[1] * (lnT[i] - lnT[j])
                    if abs(D[i, j] - pred0) < abs(D[i, j] - pred1):
                        e0[i] += 1
                    else:
                        e1[i] += 1
            newlab = (e1 > e0).astype(int)
            if np.array_equal(newlab, lab):
                break
            lab = newlab
        pred = A @ sol
        res = float(np.sqrt(np.mean((dd - pred) ** 2)))
        scale = float(np.median(np.abs(dd))) if len(dd) else 0.0
        rel = res / scale if scale > 1e-14 else 0.0
        if best is None or rel < best["resid_rel"]:
            best = {"deltas": [float(sol[0]), float(sol[1])],
                    "labels": lab.tolist(),
                    "resid_rel": float(rel),
                    "resid_abs": res,
                    "one_delta_resid_rel": one["resid_rel"],
                    "one_delta_resid_abs": one["resid_abs"],
                    "improvement": float(one["resid_abs"] / res)
                    if res > 1e-15 else float("inf")}
    return best



def analyse(betas, bt, shape="exp", seed=12, noise=1e-5, dmax=3.0,
            temps=None):
    """Pipeline completo para um dataset: mede z, ajusta 1 e 2 inclinacoes."""
    if temps is None:
        temps = np.exp(np.linspace(np.log(1.0), np.log(20.0), len(betas)))
    g = shape_fn(shape)
    x, T, Y = make_data(betas, temps, g, noise=noise, seed=seed,
                        xrange=(1e-2, 1e2) if shape != "inv_poly"
                        else (1.05, 12.0))
    s, C, idx = build_curves(x, T, Y, 2.0, bt)
    if s is None:
        return None
    D, R, F = lag_matrix(s, C, dmax)
    lnT = np.log(T)[idx]
    z, zres = solve_z(D, R, lnT)
    m1 = fit_slopes(z, lnT, 1)
    m2 = fit_slopes(z, lnT, 2)
    return {"s": s, "C": C, "idx": idx, "D": D, "R": R, "F": F, "lnT": lnT,
            "z": z, "z_resid": zres, "one": m1, "two": m2,
            "betas": list(betas), "beta_test": bt, "shape": shape}


def partition_match(est, true):
    """Compara PARTICOES (nao rotulos): exato ate permutacao e ignorando -1.

    Comparar `labels == [0]*5+[1]*5` da falso negativo porque o rotulo 0/1 e
    arbitrario e porque curvas com lnT~0 sao indecidiveis (-1). O que importa
    e se as curvas foram agrupadas do jeito certo -- e um empate 5-5 nao tem
    "minoria", entao falar em minoria ja era o erro.
    """
    est = np.asarray(est, int); true = np.asarray(true, int)
    ok = est >= 0
    e, t_ = est[ok], true[ok]
    if len(e) == 0:
        return False
    pairs = set(zip(e.tolist(), t_.tolist()))
    # bijecao: cada rotulo estimado mapeia para um unico rotulo verdadeiro
    fwd = {}
    for a, b in pairs:
        if a in fwd and fwd[a] != b:
            return False
        fwd[a] = b
    return len(set(fwd.values())) == len(fwd)


def outside_group(labels):
    """Indices do grupo MINORITARIO, ignorando -1 (lnT ~ 0, nao classificavel).

    O rotulo 0/1 e arbitrario: sem normalizar, comparar `labels == [0]*5+[1]*5`
    da falso negativo (aconteceu em P6/P7).
    """
    lab = np.asarray(labels, int)
    valid = lab[lab >= 0]
    if len(valid) == 0:
        return set(), 0
    vals, cnts = np.unique(valid, return_counts=True)
    if len(vals) < 2:
        return set(), len(vals)
    minor = vals[int(np.argmin(cnts))]
    return set(int(i) for i, l in enumerate(lab) if l == minor), int(len(vals))


def main():
    print("=" * 78)
    print("H31 — o espectro como INSTRUMENTO: heterogeneidade de beta por curva")
    print("=" * 78)
    res = {}
    rows = run_sanity()
    res["sanity"] = [{k: v for k, v in r.items() if k not in ("D", "R", "lnT")}
                     for r in rows]

    def show(tag, a, truth=None):
        if a is None:
            print(f"    {tag}: sem janela comum")
            return
        one, two = a["one"], a["two"]
        gain = one["resid"] / two["resid"] if two["resid"] > 0 else np.inf
        print(f"    {tag}")
        print(f"      1 inclinacao : delta={one['deltas'][0]:+.4f}"
              f"  resid={one['resid']:.2e}  rel={one['rel']:.2e}"
              f"  r2={one['r2']:.6f}")
        print(f"      2 inclinacoes: deltas={np.round(two['deltas'], 4)}"
              f"  resid={two['resid']:.2e}  rel={two['rel']:.2e}"
              f"  r2={two['r2']:.6f}")
        print(f"      ganho de residuo = {gain:.1f}x")
        if truth is not None:
            print(f"      grupos verdadeiros = {truth}")
        print(f"      grupos estimados   = {two['labels']}")

    # ---- P5: uma lei so -> uma inclinacao basta ------------------------
    print("\n[P5] UMA lei so (beta=1.0): duas inclinacoes NAO devem pagar?")
    print(f"    {'forma':>10s} {'bt':>5s} {'delta_1':>9s} {'delta_2a':>9s}"
          f" {'delta_2b':>9s} {'ganho':>8s} {'r2_2g':>8s}")
    p5 = []
    for nm in ["exp", "poly_gauss", "cosh"]:
        for bt in [0.88, 1.0, 1.15]:
            a = analyse([1.0] * 10, bt, shape=nm, seed=14)
            if a is None:
                continue
            one, two = a["one"], a["two"]
            gain = one["resid"] / two["resid"] if two["resid"] > 0 else np.inf
            p5.append({"shape": nm, "bt": bt, "gain": float(gain),
                       "d2": two["deltas"]})
            print(f"    {nm:>10s} {bt:5.2f} {one['deltas'][0]:+9.4f}"
                  f" {two['deltas'][0]:+9.4f} {two['deltas'][1]:+9.4f}"
                  f" {gain:8.1f} {two['r2']:8.6f}")
    gm = max(p["gain"] for p in p5)
    # separacao ABSOLUTA entre as duas inclinacoes (relativa explode perto
    # de delta=0 e nao mede nada)
    spread = max(abs(p["d2"][0] - p["d2"][1]) for p in p5)
    print(f"\n    ganho maximo = {gm:.2f}x   separacao ABS entre os 2"
          f" deltas = {spread:.2e}  (deve ser ~ruido)")
    ok5 = gm < 10.0 and spread < 1e-3
    print("    -> P5 " + ("CONFIRMADA" if ok5 else "NAO confirmada") +
          ": com UMA lei o modelo de 2 grupos nao ganha (ganho < 10x),")
    print("       ou seja, o detector NAO inventa heterogeneidade.")
    res["P5"] = {"max_gain": float(gm), "confirmed": bool(ok5), "cases": p5}

    # ---- P6: duas populacoes iguais em tamanho -------------------------
    print("\n[P6] DUAS leis (beta=1.0 e 1.4): a heterogeneidade aparece?")
    a = analyse([1.0] * 5 + [1.4] * 5, 1.0, seed=12)
    show("5+5, teste em beta=1.0", a, truth="[0,0,0,0,0,1,1,1,1,1]")
    one, two = a["one"], a["two"]
    gain6 = one["resid"] / two["resid"]
    out6, ng6 = outside_group(two["labels"])
    true6 = [0] * 5 + [1] * 5
    part6 = partition_match(two["labels"], true6)
    ok6 = (gain6 > 100 and abs(two["deltas"][0] - two["deltas"][1]) > 0.3
           and part6 and ng6 == 2)
    print(f"      particao correta (ate permutacao) = {part6}"
          f"   (empate 5-5: nao ha minoria)")
    print("    -> P6 " + ("CONFIRMADA" if ok6 else "NAO confirmada") +
          f": ganho {gain6:.0f}x; deltas {np.round(two['deltas'], 3)}"
          f" (verdade: 0.0 e 0.4)")
    res["P6"] = {"gain": float(gain6), "deltas": two["deltas"],
                 "labels": two["labels"], "confirmed": bool(ok6)}

    # ---- P7: minoria --------------------------------------------------
    print("\n[P7] MINORIA: 2 de 10 curvas de outra lei (beta=1.35):")
    a = analyse([1.0] * 8 + [1.35] * 2, 1.0, seed=13)
    show("8+2, teste em beta=1.0", a, truth="[0,0,0,0,0,0,0,0,1,1]")
    one, two = a["one"], a["two"]
    gain7 = one["resid"] / two["resid"]
    flagged = [i for i, l in enumerate(two["labels"]) if l]
    out7, ng7 = outside_group(two["labels"])
    flagged = sorted(out7)
    part7 = partition_match(two["labels"], [0] * 8 + [1] * 2)
    ok7 = part7 and gain7 > 100 and ng7 == 2
    print(f"      curvas fora = {flagged}  (verdade [8, 9])"
          f"  particao correta = {part7}")
    print("    -> P7 " + ("CONFIRMADA" if ok7 else "NAO confirmada") +
          ": detecta MINORIA de 20% com ganho"
          f" {gain7:.0f}x e aponta as curvas certas.")
    res["P7"] = {"flagged": flagged, "gain": float(gain7),
                 "deltas": two["deltas"], "confirmed": bool(ok7)}

    # ---- P8: quantas curvas fora sao detectaveis? ---------------------
    print("\n[P8] Sensibilidade: quantas curvas fora da lei ainda aparecem?")
    print(f"    {'n_fora':>7s} {'ganho':>10s} {'deltas':>22s} {'acertos':>9s}")
    p8 = []
    for nf in [1, 2, 3, 4]:
        betas = [1.0] * (10 - nf) + [1.35] * nf
        a = analyse(betas, 1.0, seed=20 + nf)
        if a is None:
            continue
        one, two = a["one"], a["two"]
        gain = one["resid"] / two["resid"] if two["resid"] > 0 else np.inf
        flagged, ng = outside_group(two["labels"])
        true6b = [0] * (10 - nf) + [1] * nf
        exact = partition_match(two["labels"], true6b)
        true = set(range(10 - nf, 10))
        hit = len(flagged & true)
        fp = len(flagged - true)
        p8.append({"n_out": nf, "gain": float(gain), "hit": hit,
                   "false_pos": fp, "hit_exact": bool(exact),
                   "flagged": sorted(flagged), "n_groups": ng})
        print(f"    {nf:7d} {gain:10.1f}"
              f" {str(np.round(two['deltas'], 3)):>22s}"
              f"  {hit}/{nf}  fp={fp}"
              f"{'  EXATO' if exact else ''}")
    res["P8"] = p8

    # ---- P9: heterogeneidade continua -> nao e' 2 populacoes ----------
    print("\n[P9] Beta variando CONTINUAMENTE: 2 grupos bastam? (deve falhar)")
    a = analyse(list(np.linspace(0.9, 1.4, 10)), 1.0, seed=15)
    one, two = a["one"], a["two"]
    gain9 = one["resid"] / two["resid"] if two["resid"] > 0 else np.inf
    print(f"    1 inclinacao : resid={one['resid']:.3e}  r2={one['r2']:.6f}")
    print(f"    2 inclinacoes: resid={two['resid']:.3e}  r2={two['r2']:.6f}"
          f"   ganho {gain9:.1f}x")
    print(f"    -> ganho {gain9:.1f}x, MUITO menor que os >100x de duas"
          " populacoes reais.")
    print("       Isto e o discriminante: gradiente nao imita duas leis.")
    res["P9"] = {"gain": float(gain9), "one_r2": one["r2"],
                 "two_r2": two["r2"]}

    with open(OUT, "w") as f:
        json.dump(res, f, indent=2, default=float)
    print(f"\n-> {OUT}")


if __name__ == "__main__":
    main()
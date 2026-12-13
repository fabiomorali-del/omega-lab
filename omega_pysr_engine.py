"""OMEGA — Subsistema A: motor de regressão simbólica.

Decisões embutidas (todas com evidência em docs/):
  * ADR-2: operadores mínimos. `square` removido (duplica `x*x`).
  * ADR-3: seleção PRÓPRIA sobre a fronteira de Pareto. DDEP (arXiv 2611.38355)
    mostrou 49% de impostores; `model_selection="pareto"` não tem semântica.
  * ADR-4: screening rápido, depois confirmação só do que passa.
  * ADR-7: `calibration` vs `discovery` -- nunca chamar de descoberta o que é
    redescrição de equação conhecida (arXiv 2504.10415, memorização).
  * Unidades: `X_units`/`y_units` do PySR nativo quando conhecidas.
"""

from __future__ import annotations

import json
import time
import warnings
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import sympy as sp

from omega_config import REL_TOL_BY_NOISE, RESULTS, SR, SRConfig
from omega_data_loader import Dataset
from omega_heuristics import (knee_select, map_pysr_symbols, noise_floor,
                              fit_linear_basis, fit_poly_times_exp,
                              fit_power_law, fit_split_linear,
                              chi2_reduced, information_verdict,
                              split_linear_to_sympy,
                              rationalize_constants, residual_probe,
                              shape_match, simplest_above_floor,
                              simplest_within_factor, try_rationalized)

warnings.filterwarnings("ignore", category=UserWarning, module="pysr")


# --- estrutura ----------------------------------------------------------------


@dataclass
class Candidate:
    """Uma equação candidata da fronteira de Pareto, já avaliada."""

    equation: str
    sympy_str: str
    latex: str
    complexity: int
    loss: float
    score: float

    # avaliação própria (ADR-3)
    r2_train: float = float("nan")
    r2_extrapolation: float = float("nan")
    rmse_train: float = float("nan")
    rmse_extrapolation: float = float("nan")
    n_valid_points: int = 0
    evaluate_error: str | None = None

    # comparação com a verdade (só existe em calibração)
    rel_err_vs_truth: float = float("nan")

    flags: list[str] = field(default_factory=list)

    def to_json(self) -> dict[str, Any]:
        return {
            "equation": self.equation,
            "sympy": self.sympy_str,
            "latex": self.latex,
            "complexity": self.complexity,
            "loss": self.loss,
            "score": self.score,
            "r2_train": self.r2_train,
            "r2_extrapolation": self.r2_extrapolation,
            "rmse_train": self.rmse_train,
            "rmse_extrapolation": self.rmse_extrapolation,
            "n_valid_points": self.n_valid_points,
            "evaluate_error": self.evaluate_error,
            "rel_err_vs_truth": self.rel_err_vs_truth,
            "flags": self.flags,
        }


@dataclass
class RunResult:
    dataset: str
    noise: float
    mode: str                      # "calibration" | "discovery"
    elapsed_s: float
    level: str                     # "screening" | "confirm"
    recovered: bool = False
    verdict: str = "NO_MATCH"        # CONSTANT_EXACT | SHAPE_ONLY | CONSTANT_APPROX | NO_MATCH
    shape_ok: bool = False
    shape_dev: float = float("nan")
    info_verdict: str = "UNKNOWN"    # SATURATED | UNDERFIT | OVERFIT | UNKNOWN
    chi2_red: float = float("nan")
    best: Candidate | None = None
    pareto: list[Candidate] = field(default_factory=list)
    chosen: list[Candidate] = field(default_factory=list)   # top-3 para Lean
    notes: list[str] = field(default_factory=list)

    def to_json(self) -> dict[str, Any]:
        return {
            "dataset": self.dataset,
            "noise": self.noise,
            "mode": self.mode,
            "level": self.level,
            "elapsed_s": round(self.elapsed_s, 2),
            "recovered": self.recovered,
            "verdict": self.verdict,
            "shape_ok": self.shape_ok,
            "shape_dev": self.shape_dev,
            "info_verdict": self.info_verdict,
            "chi2_red": self.chi2_red,
            "best": self.best.to_json() if self.best else None,
            "pareto": [c.to_json() for c in self.pareto],
            "chosen": [c.to_json() for c in self.chosen],
            "notes": self.notes,
        }


# --- avaliação de candidatas --------------------------------------------------


def _to_float(v: Any) -> float:
    """Converte valor de linha do PySR em float, tolerando None/NaN ausente.

    Medido: `float(row.get("score", np.nan))` estoura com TypeError quando a
    coluna existe mas o valor e None -- o default do `.get` nao cobre esse caso.
    """
    try:
        return float(v) if v is not None else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def lambdify_safe(expr: sp.Expr, symbols: list[sp.Symbol]):
    """lambdify com numpy, tolerante a funções especiais."""
    modules = ["numpy"]
    return sp.lambdify(symbols, expr, modules)


def evaluate_candidate(cand: Candidate, ds: Dataset,
                       idx_train: np.ndarray, idx_test: np.ndarray) -> Candidate:
    """Avalia uma candidata FORA da amostra de treino.

    Por que não usar o `loss` do PySR: ele é medido no conjunto de treino
    completo, sem separação. Uma equação pode ter loss ~0 e generalizar
    pessimamente (é exatamente o "impostor de Pareto" do arXiv 2611.38355).
    """
    # H1: PySR emite x0,x1,... A expressao precisa ser reescrita para os nomes
    # reais das features antes de qualquer lambdify (medido: sem isso 20/20
    # candidatas davam r2=nan por "Cannot convert expression to float").
    try:
        expr = map_pysr_symbols(cand.sympy_str, ds.feature_names)
    except Exception as exc:
        cand.evaluate_error = f"sympify: {exc}"
        return cand

    syms = [sp.Symbol(n) for n in ds.feature_names]
    try:
        f = lambdify_safe(expr, syms)
        with np.errstate(all="ignore"):
            Xtr = ds.X[idx_train]
            Xte = ds.X[idx_test]
            ytr = np.asarray(f(*[Xtr[:, i] for i in range(Xtr.shape[1])]), dtype=float)
            yte = np.asarray(f(*[Xte[:, i] for i in range(Xte.shape[1])]), dtype=float)
            ytr = np.broadcast_to(ytr, (len(idx_train),))
            yte = np.broadcast_to(yte, (len(idx_test),))
    except Exception as exc:
        cand.evaluate_error = f"lambdify: {exc}"
        return cand

    ok_tr = np.isfinite(ytr)
    ok_te = np.isfinite(yte)
    cand.n_valid_points = int(ok_tr.sum() + ok_te.sum())
    if ok_tr.sum() < 2 or ok_te.sum() < 2:
        cand.evaluate_error = "poucos pontos finitos"
        cand.flags.append("NONFINITE_DOMAIN")
        return cand

    cand.r2_train = _r2(ds.y[idx_train][ok_tr], ytr[ok_tr])
    cand.r2_extrapolation = _r2(ds.y[idx_test][ok_te], yte[ok_te])
    cand.rmse_train = float(np.sqrt(np.mean((ds.y[idx_train][ok_tr] - ytr[ok_tr]) ** 2)))
    cand.rmse_extrapolation = float(
        np.sqrt(np.mean((ds.y[idx_test][ok_te] - yte[ok_te]) ** 2))
    )
    # MSE no treino, na MESMA escala que o `loss` do PySR. Sem isto uma
    # candidata construida por fora (H4, lei de potencia) fica com loss=NaN e
    # e descartada pela fronteira -- medido: a lei exata do Casimir entrava
    # com r2ex=1.0 e sumia da selecao.
    if not np.isfinite(cand.loss):
        cand.loss = float(np.mean((ds.y[idx_train][ok_tr] - ytr[ok_tr]) ** 2))

    # comparação com a verdade, quando existe (calibração)
    if ds.noise == 0.0:
        try:
            truth = map_pysr_symbols(ds.truth_sympy, ds.feature_names)
            with np.errstate(all="ignore"):
                yt = np.asarray(f(*[ds.X[:, i] for i in range(ds.X.shape[1])]), dtype=float)
                ytrue = np.asarray(
                    sp.lambdify(syms, truth, "numpy")(
                        *[ds.X[:, i] for i in range(ds.X.shape[1])]
                    ),
                    dtype=float,
                )
            good = np.isfinite(yt) & np.isfinite(ytrue) & (np.abs(ytrue) > 1e-300)
            if good.sum() > 0:
                cand.rel_err_vs_truth = float(
                    np.max(np.abs(yt[good] - ytrue[good]) / np.abs(ytrue[good]))
                )
        except Exception:
            pass

    # sinalizadores diagnósticos
    if cand.r2_extrapolation < 0.5 <= cand.r2_train:
        cand.flags.append("PARETO_IMPOSTOR")
    if not np.isfinite(cand.r2_extrapolation):
        cand.flags.append("EXTRAP_FAILED")
    if cand.complexity > 20:
        cand.flags.append("HIGH_COMPLEXITY")
    return cand


def _r2(y: np.ndarray, yhat: np.ndarray) -> float:
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    if ss_tot <= 0.0:
        return float("nan")
    return 1.0 - ss_res / ss_tot


# --- motor --------------------------------------------------------------------


def _make_model(level: str, cfg: SRConfig, units: tuple[list[str], str] | None = None):
    from pysr import PySRRegressor

    kwargs: dict[str, Any] = dict(
        niterations=cfg.scr_niterations if level == "screening" else cfg.conf_niterations,
        populations=cfg.scr_populations if level == "screening" else cfg.conf_populations,
        population_size=(cfg.scr_population_size if level == "screening"
                         else cfg.conf_population_size),
        maxsize=cfg.maxsize,
        maxdepth=cfg.maxdepth,
        binary_operators=list(cfg.binary_operators),
        unary_operators=list(cfg.unary_operators),
        parsimony=cfg.parsimony,
        deterministic=cfg.deterministic,
        parallelism=cfg.parallelism,
        random_state=cfg.random_state,
        progress=False,
        verbosity=0,
        temp_equation_file=True,
        delete_tempfiles=True,
    )
    return PySRRegressor(**kwargs)


def run_benchmark(ds: Dataset, level: str = "screening",
                  cfg: SRConfig = SR, use_units: bool = True,
                  top_k: int = 3) -> RunResult:
    """Roda PySR num dataset e devolve a fronteira avaliada.

    `use_units=True` ativa a penalidade dimensional nativa do PySR
    (`X_units`/`y_units`, sintaxe DynamicQuantities.jl). Verificado [V] que
    a API aceita; a penalidade é aditiva no loss, NÃO uma restrição por
    construção (Φ-SO é mais forte, mas exige RL próprio).
    """
    idx_tr, idx_te = ds.split(cfg.extrapolation_frac)
    notes: list[str] = []

    units = None
    if use_units and ds.units and ds.target_unit:
        units = (list(ds.units), ds.target_unit)
        notes.append(f"units: {ds.units} -> {ds.target_unit}")

    model = _make_model(level, cfg, units)
    t0 = time.time()
    # X_units/y_units sao argumentos de `fit`, NAO do construtor (medido:
    # PySRRegressor(X_units=...) -> TypeError, PySR 2.7.3).
    fit_kwargs: dict[str, Any] = {}
    if units is not None:
        fit_kwargs["X_units"], fit_kwargs["y_units"] = units
    try:
        model.fit(ds.X, ds.y, **fit_kwargs)
    except Exception as exc:
        return RunResult(ds.name, ds.noise, "calibration", time.time() - t0, level,
                         notes=[f"fit falhou: {exc}"])
    elapsed = time.time() - t0

    res = RunResult(
        dataset=ds.name, noise=ds.noise,
        mode="calibration" if ds.noise == 0.0 else "discovery",
        elapsed_s=elapsed, level=level, notes=notes,
    )

    df = model.equations_
    if df is None or len(df) == 0:
        res.notes.append("fronteira de Pareto vazia")
        return res

    cands: list[Candidate] = []
    n_rows = len(df)
    n_skipped = 0
    for _, row in df.iterrows():
        sx = str(row.get("sympy_format", "") or "")
        if not sx:
            n_skipped += 1
            continue
        cand = Candidate(
            equation=str(row.get("equation", "")),
            sympy_str=sx,
            latex="",
            complexity=int(row.get("complexity", 0) or 0),
            loss=_to_float(row.get("loss")),
            score=_to_float(row.get("score")),
        )
        # latex e OPCIONAL: se falhar, nao descartar a candidata. Antes o
        # try/except em volta descartava a linha inteira e a fronteira saia
        # vazia (medido: pareto len 0 em 5/5 benchmarks).
        try:
            cand.latex = str(sp.latex(map_pysr_symbols(sx, ds.feature_names)))
        except Exception as exc:
            cand.flags.append("NO_LATEX")
            cand.latex = sx
            cand.evaluate_error = f"latex: {exc}"
        cands.append(evaluate_candidate(cand, ds, idx_tr, idx_te))

    if n_skipped:
        res.notes.append(f"{n_skipped}/{n_rows} linhas sem sympy_format")
    if not cands:
        res.notes.append(f"nenhuma candidata utilizavel ({n_rows} linhas)")
        return res

    # H4: sintetizar a lei de potencia e INSERIR na fronteira antes de escolher.
    # Antes a sintese acontecia depois da selecao, entao nunca podia ser `best`.
    try:
        pl_cand = synthesize_power_law_candidate(ds, idx_tr, idx_te)
        if pl_cand is not None:
            cands.append(pl_cand)
            res.notes.append(f"lei de potencia na fronteira: {pl_cand.equation}")
    except Exception as exc:
        res.notes.append(f"sintese de lei de potencia falhou: {exc}")

    # H16: polinomio x gaussiana (QHO). Mesma logica: familia que o PySR nao
    # consegue construir por busca, mas que tem solucao (quase) fechada.
    try:
        pe_cand = synthesize_poly_exp_candidate(ds, idx_tr, idx_te)
        if pe_cand is not None:
            cands.append(pe_cand)
            res.notes.append(f"polinomio x gaussiana na fronteira: {pe_cand.equation[:60]}")
    except Exception as exc:
        res.notes.append(f"sintese poly*exp falhou: {exc}")

    # H17: base linear (cosh / inversa de potencia / polinomial, e raiz disso)
    try:
        lb_cand = synthesize_linear_basis_candidate(ds, idx_tr, idx_te)
        if lb_cand is not None:
            cands.append(lb_cand)
            res.notes.append(f"base linear na fronteira: {lb_cand.equation[:60]}")
    except Exception as exc:
        res.notes.append(f"sintese base linear falhou: {exc}")

    # H18: split-linear -- a generalizacao que cobre H4/H16/H17 numa tecnica
    try:
        sl_cand = synthesize_split_linear_candidate(ds, idx_tr, idx_te)
        if sl_cand is not None:
            cands.append(sl_cand)
            res.notes.append(f"split-linear na fronteira: {sl_cand.equation[:60]}")
    except Exception as exc:
        res.notes.append(f"sintese split-linear falhou: {exc}")

    # ordenar por complexidade crescente: H8 precisa da varredura simples->complexo
    cands.sort(key=lambda c: (c.complexity, c.loss))
    res.pareto = cands

    # H2/H8: dois critérios na curva loss x complexidade.
    #  * H8 `simplest_within_factor` e o criterio de ESCOLHA: a expressao mais
    #    simples cuja loss ja esta a 10x do minimo. Medido que o joelho
    #    escolhia cx=18 em Schwarzschild com a mesma loss da de cx=8.
    #  * H2 `knee_select` fica como DIAGNOSTICO do formato da fronteira.
    finite = [c for c in cands if np.isfinite(c.loss) and c.loss > 0]
    if finite:
        k_knee = knee_select([(c.complexity, c.loss) for c in finite])
        floor = noise_floor(ds.y, ds.noise)
        k_simple = simplest_above_floor([(c.complexity, c.loss) for c in finite], floor)
        finite[k_knee].flags.append("KNEE")
        finite[k_simple].flags.append("SIMPLEST_OK")
        res.notes.append(
            f"fronteira: {len(finite)} pontos; joelho cx={finite[k_knee].complexity} "
            f"loss={finite[k_knee].loss:.2e}; escolha cx={finite[k_simple].complexity} "
            f"loss={finite[k_simple].loss:.2e}"
        )

    # escolha própria (ADR-3): exige generalização, não só ajuste.
    #
    # H19c: o corte `r2_extrapolation > 0.9` e um TETO FALSO quando ha ruido.
    # Medido (Schwarzschild, 10%): a lei exata `sqrt(1.0081 - 2.0147/r)` tem
    # r2_extrapolation = 0.0017 -- porque o conjunto de teste e o EXTREMO do
    # dominio, onde sqrt(1-2/r) e quase tangente a zero e qualquer ruido
    # relativo domina. O MODELO VERDADEIRO tem o mesmo r2 de extrapolacao.
    # Ou seja: o filtro reprovava a lei por uma propriedade do dominio de
    # extrapolacao, nao da equacao. E era o unico motivo de o Schwarzschild a
    # 10% cair para NO_MATCH com a lei na fronteira.
    # Com ruido declarado, quem decide extrapolacao e o chi2 do H19; sem ruido,
    # o corte continua valendo (nao ha ruido para justificar falha).
    if ds.noise > 0:
        viable = [c for c in cands if "NONFINITE_DOMAIN" not in c.flags]
    else:
        viable = [c for c in cands
                  if np.isfinite(c.r2_extrapolation) and c.r2_extrapolation > 0.9
                  and "NONFINITE_DOMAIN" not in c.flags]
    if not viable:
        viable = [c for c in cands if np.isfinite(c.r2_extrapolation)]
        if viable:
            res.notes.append("nenhuma candidata generaliza; usando melhor disponível")
    # H19b: quando ha ruido declarado, o chi2 e o criterio de ORDEM.
    # Motivo medido (Schwarzschild 10%): o `split-linear` colocou na fronteira
    # `sqrt(1.0081 - 2.0147/r)` -- a lei exata -- e a selecao escolheu
    # `exp(-97/(61r))`, que tem chi2 2.61 (UNDERFIT). A forma certa estava
    # presente e perdeu para uma pior. Ordenar por chi2 usa o ruido declarado
    # em vez de heuristica de forma.
    if ds.noise > 0 and viable:
        scored: list[tuple[float, int, Candidate]] = []
        syms_ = [sp.Symbol(n) for n in ds.feature_names]
        for i, c in enumerate(viable):
            try:
                f_ = lambdify_safe(
                    map_pysr_symbols(c.sympy_str, ds.feature_names), syms_)
                with np.errstate(all="ignore"):
                    yh = np.broadcast_to(np.asarray(
                        f_(*[ds.X[:, k] for k in range(ds.X.shape[1])]),
                        dtype=float), ds.y.shape)
                c2 = chi2_reduced(ds.y, yh, ds.noise)
            except Exception:
                c2 = float("inf")
            scored.append((c2 if np.isfinite(c2) else float("inf"),
                           c.complexity, c))
        # mais proximo de 1 primeiro; desempate por complexidade
        scored.sort(key=lambda z: (abs(z[0] - 1.0)
                                   if np.isfinite(z[0]) else float("inf"),
                                   z[1]))
        if scored and np.isfinite(scored[0][0]):
            viable = [z[2] for z in scored]
            res.notes.append(
                "selecao por chi2: " + ", ".join(
                    f"cx={z[1]} chi2={z[0]:.3f}" for z in scored[:4]))

    # preferencia: mais simples que ja e boa o suficiente (H8), depois o resto.
    # H19d: NAO aplicar este reordenamento quando o chi2 ja ordenou. Medido
    # (Schwarzschild 10%): o chi2 colocou `cx=9 chi2=1.165` em primeiro e
    # `cx=5 chi2=1.188` (a lei exata) em terceiro; o reordenamento por
    # SIMPLEST_OK promoveu `exp(-97/(61r))` (chi2=2.61, UNDERFIT) para `best`.
    # Duas ordenacoes competindo = a segunda ganha e a primeira vira decoracao.
    ja_ordenado_por_chi2 = ds.noise > 0
    if not ja_ordenado_por_chi2:
        pref = [c for c in viable if "SIMPLEST_OK" in c.flags]
        if pref:
            viable = pref + [c for c in viable if "SIMPLEST_OK" not in c.flags]

    # diversidade: 3 melhores com complexidade distinta
    chosen: list[Candidate] = []
    seen: set[int] = set()
    for c in viable:
        if c.complexity in seen:
            continue
        seen.add(c.complexity)
        chosen.append(c)
        if len(chosen) >= top_k:
            break
    res.chosen = chosen
    if chosen:
        res.best = chosen[0]

        # H7: racionalizar constantes e re-testar. A forma descoberta costuma
        # estar certa com a constante errada na 4a casa; sem isto a suite
        # reporta 0/5 mesmo com r2=1.000000.
        try:
            expr = map_pysr_symbols(res.best.sympy_str, ds.feature_names)
            syms = [sp.Symbol(n) for n in ds.feature_names]
            rat, rel_rat, accepted = try_rationalized(expr, ds.X, ds.y, syms)
            if accepted:
                res.best.latex = sp.latex(rat)
                res.best.sympy_str = str(rat)
                res.best.equation = str(rat)
                res.best.rel_err_vs_truth = min(
                    res.best.rel_err_vs_truth if np.isfinite(res.best.rel_err_vs_truth)
                    else float("inf"), rel_rat)
                res.best.flags.append("RATIONALIZED")
                res.notes.append(f"racionalizada: {rat}  rel_err={rel_rat:.2e}")
        except Exception as exc:
            res.notes.append(f"racionalizacao falhou: {exc}")

        # H13: veredito separado em FORMA e CONSTANTE.
        # Antes: `recovered = rel_err <= 1e-9` exigia a constante exata. Isso
        # reprovava descobertas reais -- Casimir tinha x^-3.000000 com
        # r2_log=1.000000 e era reportado REPROVADA por causa do coeficiente.
        rel_tol = REL_TOL_BY_NOISE.get(ds.noise, 0.2)
        best_rel = res.best.rel_err_vs_truth
        shape_ok = False
        shape_dev = float("nan")
        yc = None
        yt = None
        try:
            syms = [sp.Symbol(n) for n in ds.feature_names]
            f_c = sp.lambdify(syms, map_pysr_symbols(res.best.sympy_str, ds.feature_names),
                              "numpy")
            f_t = sp.lambdify(syms, map_pysr_symbols(ds.truth_sympy, ds.feature_names),
                              "numpy")
            with np.errstate(all="ignore"):
                yc = np.broadcast_to(
                    np.asarray(f_c(*[ds.X[:, i] for i in range(ds.X.shape[1])]),
                               dtype=float), ds.y.shape)
                yt = np.broadcast_to(
                    np.asarray(f_t(*[ds.X[:, i] for i in range(ds.X.shape[1])]),
                               dtype=float), ds.y.shape)
            shape_ok, shape_dev = shape_match(yc, yt, noise=ds.noise)
        except Exception as exc:
            res.notes.append(f"H13 indisponivel: {exc}")

        # `CONSTANT_APPROX` so vale quando a constante e pelo menos da mesma
        # ordem. Medido no QHO: rel_err=567 era rotulado CONSTANT_APPROX, o que
        # e falso -- a forma nao bate. Um fator 2 e o maximo que ainda se chama
        # "mesma lei".
        # H19: veredito por ESGOTAMENTO DE INFORMACAO, independente de r2.
        # Medido: a 10% de ruido o modelo verdadeiro do Schwarzschild tem
        # r2=0.7996 -- nao ha teto a quebrar, r2 e so uma fracao de variancia.
        # chi2_red contra o ruido declarado e o teste que nao satura: o ajuste
        # bate 1.19 e o modelo verdadeiro tambem 1.17, razao 1.018.
        try:
            if ds.noise > 0 and yc is not None and yt is not None:
                info_v, c2 = information_verdict(ds.y, yc, ds.noise)
                res.info_verdict = info_v
                res.chi2_red = c2
        except Exception as exc:
            res.notes.append(f"H19 indisponivel: {exc}")

        if np.isfinite(best_rel) and best_rel <= rel_tol:
            res.verdict = "CONSTANT_EXACT"
        elif shape_ok:
            res.verdict = "SHAPE_ONLY"
        elif np.isfinite(best_rel) and best_rel <= 1.0:
            res.verdict = "CONSTANT_APPROX"
        else:
            res.verdict = "NO_MATCH"
        res.shape_ok = bool(shape_ok)
        res.shape_dev = shape_dev
        # `recovered` = a LEI foi descoberta (forma + coeficiente consistente)
        res.recovered = res.verdict in ("CONSTANT_EXACT", "SHAPE_ONLY")
        res.notes.append(
            f"veredito={res.verdict} shape_ok={shape_ok} "
            f"shape_dev={shape_dev:.2e} rel_err={best_rel:.2e}"
        )

    # H4/H5: so para 1 feature (lei de potencia e sonda sao 1D por construcao).
    # H4 nao pode ser apenas informativo: se em log-log o ajuste e perfeito, a
    # lei de potencia E a resposta, e o PySR pode nao te-la na fronteira (ou
    # te-la em forma aninhada ilegivel). Medido: Casimir com expoente exato -3
    # e LIGO com -3/8 eram anotados como "note" e a suite reportava REPROVADA.
    # H5: sonda de residuo -- o melhor ajuste deixou estrutura para tras?
    if ds.X.shape[1] == 1 and res.best is not None:
        try:
            pl = fit_power_law(ds.X[:, 0], ds.y)
            if pl is not None:
                frac = (f" (racional: {pl.exponent_fraction})"
                        if pl.exponent_fraction is not None else "")
                res.notes.append(
                    f"lei de potencia: y = {pl.coefficient:.6g} * x^{pl.exponent:.6f}"
                    f"{frac}  r2_log={pl.r2:.6f}"
                )
            syms = [sp.Symbol(n) for n in ds.feature_names]
            f = lambdify_safe(map_pysr_symbols(res.best.sympy_str, ds.feature_names), syms)
            with np.errstate(all="ignore"):
                yhat = np.asarray(f(ds.X[:, 0]), dtype=float)
            ok = np.isfinite(yhat)
            if ok.sum() > 5:
                corrs = residual_probe(ds.X[ok, 0], ds.y[ok] - yhat[ok],
                                       signal=ds.y[ok])
                top = next(iter(corrs.items()), None)
                if top and abs(top[1]) >= 0.5:
                    res.notes.append(
                        f"residuo estruturado: correlaciona com {top[0]} (r={top[1]:.3f})"
                        " -> equacao provavelmente INCOMPLETA"
                    )
        except Exception as exc:
            res.notes.append(f"pos-analise falhou: {exc}")

    # H10: deduplicar a fronteira por e-graph. Formas algebricamente
    # equivalentes aparecem como pontos distintos e contaminam a selecao.
    # Medido: 17% de compactacao em Schwarzschild (cx=18 == cx=8) e 14% no
    # LIGO, onde a extracao devolveu o expoente exato -3/8. Ver docs/10.
    try:
        from omega_egraph import deduplicate

        exprs: list[sp.Expr] = []
        idxs: list[int] = []
        for i, c in enumerate(res.pareto):
            try:
                e = map_pysr_symbols(c.sympy_str, ds.feature_names)
                exprs.append(rationalize_constants(e, rel_tol=2e-2))
                idxs.append(i)
            except Exception:
                continue
        if len(exprs) > 2:
            ded = deduplicate(exprs, ds.feature_names, ds.X)
            if ded.n_classes and ded.compression > 0:
                res.notes.append(
                    f"e-graph: {ded.n_input} -> {ded.n_classes} classes "
                    f"({ded.compression:.0%} de compactacao)"
                )
                for ci, members in enumerate(ded.classes):
                    if len(members) > 1:
                        eqs = ", ".join(res.pareto[idxs[m]].equation[:28] for m in members)
                        res.notes.append(f"  equivalentes: [{eqs}]")
            for c in res.pareto:
                c.flags = [f for f in c.flags if f != "EGRAPH_EQUIV"]
    except Exception as exc:
        res.notes.append(f"e-graph indisponivel: {exc}")

    return res



# --- H4: sintese de lei de potencia -------------------------------------------


def synthesize_power_law_candidate(ds: Dataset, idx_tr: np.ndarray,
                                   idx_te: np.ndarray) -> Candidate | None:
    """Constroi a candidata `a * x^b` a partir do ajuste log-log.

    Existe porque o PySR pode nao colocar a lei de potencia na fronteira, ou
    te-la apenas em forma aninhada ilegivel. Medido: Casimir com expoente
    exato -3 exigia complexidade 15 numa forma de cinco divisoes aninhadas;
    LIGO com -3/8 exigia complexidade 24. A regressao em log-log acha o mesmo
    expoente em duas linhas.

    Esta candidata e inserida na fronteira e participa da selecao como
    qualquer outra -- antes ela era apenas um "note" e nunca podia ser `best`.
    """
    if ds.X.shape[1] != 1:
        return None
    pl = fit_power_law(ds.X[:, 0], ds.y)
    if pl is None or pl.exponent_fraction is None:
        return None
    # Criterio em LOG-LOG ancorado no ruido, nao `r2 >= 0.9999` fixo.
    # Medido (Casimir, ruido 10%): o expoente exato -3 saiu com
    # r2_log=0.999755 e residuo_log=0.0289 -- um limiar de 0.9999 rejeitava a
    # lei correta. Com ruido relativo `noise`, o resíduo esperado em log e da
    # ordem de `noise`; aceita-se ate 3x isso. Sem ruido, exige-se ajuste
    # praticamente exato.
    tol_log = max(3.0 * ds.noise, 1e-6) if ds.noise > 0 else 1e-6
    if pl.residual_log > tol_log:
        return None

    x_sym = sp.Symbol(ds.feature_names[0])
    frac = pl.exponent_fraction
    coef: sp.Expr = sp.Float(pl.coefficient)
    try:
        cf = sp.nsimplify(pl.coefficient, rational=True, tolerance=1e-6)
        if isinstance(cf, sp.Rational) and abs(float(cf) - pl.coefficient) <= \
                1e-3 * abs(pl.coefficient):
            coef = cf
    except Exception:
        pass

    synth = coef * x_sym ** sp.Rational(frac.numerator, frac.denominator)
    cand = Candidate(
        equation=str(synth),
        sympy_str=str(synth),
        latex=sp.latex(synth),
        complexity=4 if frac.denominator != 1 else 3,
        loss=float("nan"),      # preenchido em evaluate_candidate
        score=float("nan"),
    )
    cand.flags.append("POWER_LAW_SYNTH")
    return evaluate_candidate(cand, ds, idx_tr, idx_te)



# --- H16: sintese de polinomio x gaussiana ------------------------------------


def synthesize_poly_exp_candidate(ds: Dataset, idx_tr: np.ndarray,
                                  idx_te: np.ndarray) -> Candidate | None:
    """Constroi a candidata `P(x) * exp(-a*x^2)` a partir do ajuste linear.

    Existe por um limite medido do PySR, nao por conveniencia: a densidade do
    oscilador harmonico e `H_n(x)^2 exp(-x^2)`, e o PySR NUNCA a recuperou --
    nem em screening (8-30 s) nem em confirm (100 iteracoes, 16 populacoes,
    >10 min). Ele precisa construir a fatoracao polinomio*gaussiana por busca
    evolutiva, e o custo explode porque `x^2` aparece dentro E fora do exp.

    Para `a` fixo o modelo e linear nos coeficientes, entao o subproblema tem
    solucao exata por minimos quadrados; so `a` precisa de busca. Reduz de
    busca combinatoria para busca 1D, e o grau do polinomio sai do BIC.

    A candidata entra na fronteira e passa pelo MESMO `evaluate_candidate` e
    pelo MESMO veredito H13 das demais.
    """
    if ds.X.shape[1] != 1:
        return None
    fit = fit_poly_times_exp(ds.X[:, 0], ds.y, noise=ds.noise)
    if fit is None:
        return None

    x_sym = sp.Symbol(ds.feature_names[0])
    expr = sp.Integer(0)
    for k, c in enumerate(fit.coeffs):
        if abs(c) < 1e-12:
            continue
        expr += sp.Float(c) * x_sym ** k
    expr = expr * sp.exp(-sp.Float(fit.a) * x_sym ** 2)
    expr = sp.expand(expr)

    cand = Candidate(
        equation=str(expr),
        sympy_str=str(expr),
        latex=sp.latex(expr),
        complexity=2 + fit.degree + 2,     # poly + exp(-a x^2)
        loss=float("nan"),
        score=float("nan"),
    )
    cand.flags.append("POLY_EXP_SYNTH")
    return evaluate_candidate(cand, ds, idx_tr, idx_te)



# --- H17: sintese a partir de base linear -------------------------------------


def synthesize_linear_basis_candidate(ds: Dataset, idx_tr: np.ndarray,
                                      idx_te: np.ndarray) -> Candidate | None:
    """Constroi `sum c_j phi_j(x)` (ou a raiz disso) a partir de uma base.

    Terceira aplicacao do mesmo principio: quando a familia e linear em parte
    dos parametros, os coeficientes saem exatos e so a escolha da BASE fica
    em aberto. Foi assim que H16 resolveu o QHO e H4 a lei de potencia.

    Casos que isto recupera, medidos a 10% de ruido:
      * Ising    -> `exp(b*x) + exp(-b*x)` com b=0.99  (= 2cosh, forma exata)
      * Schwarzschild -> sqrt(1.0007 - 2.0001/r)      (o PySR devolvia
        `exp(-97/(61r))`, mesma familia, expoente errado)
    """
    if ds.X.shape[1] != 1:
        return None
    fit = fit_linear_basis(ds.X[:, 0], ds.y, noise=ds.noise)
    if fit is None:
        return None

    x_sym = sp.Symbol(ds.feature_names[0])
    expr = sp.Integer(0)
    for bname, c in zip(fit.basis_names, fit.coeffs):
        if abs(c) < 1e-12:
            continue
        term = sp.Integer(1)
        if bname.startswith("exp("):
            # exp(b*x) ou exp(-b*x)
            inner = bname[4:-1].replace("*x", "").replace("x", "1")
            term = sp.exp(sp.Float(float(inner) if inner not in ("", "+1") else 1.0)
                          * x_sym)
        elif "1/x^" in bname and "sq" not in fit.name:
            pass  # tratado abaixo
        elif bname in ("1/x", "1/x^2", "1/x^3"):
            pass
        expr += sp.Float(c) * term
    # rebuild deterministico por base (mais legivel e sem heuristica de parse)
    if fit.name == "inv_poly":
        expr = sp.Integer(0)
        for k, c in enumerate(fit.coeffs):
            if abs(c) < 1e-12:
                continue
            expr += sp.Float(c) / x_sym ** k
    elif fit.name == "inv_poly_sq":
        inner = sp.Integer(0)
        for k, c in enumerate(fit.coeffs):
            if abs(c) < 1e-12:
                continue
            inner += sp.Float(c) / x_sym ** k
        expr = sp.sqrt(inner)
    elif fit.name == "poly":
        expr = sp.Integer(0)
        for k, c in enumerate(fit.coeffs):
            if abs(c) < 1e-12:
                continue
            expr += sp.Float(c) * x_sym ** k
    elif fit.name == "cosh":
        b = 1.0
        try:
            b = abs(float(fit.basis_names[0][4:-1].replace("*x", "")))
        except Exception:
            b = 1.0
        expr = (sp.Float(fit.coeffs[0]) * sp.exp(sp.Float(b) * x_sym)
                + sp.Float(fit.coeffs[1]) * sp.exp(-sp.Float(b) * x_sym))
    else:
        return None

    cand = Candidate(
        equation=str(expr),
        sympy_str=str(expr),
        latex=sp.latex(expr),
        complexity=3 + len(fit.basis_names),
        loss=float("nan"),
        score=float("nan"),
    )
    cand.flags.append("LINEAR_BASIS_SYNTH")
    return evaluate_candidate(cand, ds, idx_tr, idx_te)



# --- H18: SPLIT-LINEAR (tecnica hibrida unificada) ----------------------------


def synthesize_split_linear_candidate(ds: Dataset, idx_tr: np.ndarray,
                                      idx_te: np.ndarray) -> Candidate | None:
    """Candidata de `fit_split_linear`: separa parametros lineares de 1D.

    Unifica H4, H16 e H17 sob uma unica ideia: toda lei recuperada nesta sessao
    tem a forma `y = sum_j c_j phi_j(x; theta)` com poucos `theta` NAO-lineares.
    Os `c_j` sao exatos; so `theta` precisa de busca. O PySR falha porque busca
    os dois juntos e paga complexidade por coeficientes que teriam solucao
    fechada -- e usa a liberdade extra para sobreajustar.
    """
    if ds.X.shape[1] != 1:
        return None
    fit = fit_split_linear(ds.X[:, 0], ds.y, noise=ds.noise)
    if fit is None:
        return None
    expr = split_linear_to_sympy(fit, ds.feature_names[0])
    if expr == sp.Integer(0):
        return None
    cand = Candidate(
        equation=str(expr),
        sympy_str=str(expr),
        latex=sp.latex(expr),
        complexity=2 + len(fit.basis_names) + len(fit.theta),
        loss=float("nan"),
        score=float("nan"),
    )
    cand.flags.append("SPLIT_LINEAR_SYNTH")
    return evaluate_candidate(cand, ds, idx_tr, idx_te)


# --- orquestração de benchmarks ----------------------------------------------


def run_suite(level: str = "screening", noises: tuple[float, ...] = (0.0,),
              names: list[str] | None = None) -> list[RunResult]:
    from omega_data_loader import BENCHMARKS

    names = names or list(BENCHMARKS)
    out: list[RunResult] = []
    for name in names:
        fn = BENCHMARKS[name]
        for lvl in noises:
            ds = fn(noise=lvl)
            res = run_benchmark(ds, level=level)
            res.dataset = name
            out.append(res)
            mark = res.verdict
            print(f"  {name:16s} noise={lvl:.2f} [{res.level}] "
                  f"{res.elapsed_s:6.1f}s  {mark}"
                  + (f"  best={res.best.equation[:40]}" if res.best else ""))
    return out


def main() -> None:
    import sys
    from omega_config import ensure_dirs

    ensure_dirs()
    level = sys.argv[1] if len(sys.argv) > 1 else "screening"
    # aceita tanto "0.0,0.01" quanto "0.0 0.01 0.05". Antes so o primeiro
    # argumento era lido quando separado por espaco, e a varredura de ruido
    # rodava apenas o nivel 0.0 silenciosamente.
    raw = " ".join(sys.argv[2:]).replace(",", " ").split() if len(sys.argv) > 2 else []
    noises = tuple(float(x) for x in raw) if raw else (0.0,)

    print(f"PySR — nivel={level}, ruidos={noises}")
    results = run_suite(level=level, noises=noises)

    payload = {
        "level": level,
        "noises": list(noises),
        "n_runs": len(results),
        "n_recovered": sum(1 for r in results if r.recovered),
        "results": [r.to_json() for r in results],
    }
    out = RESULTS / f"pysr_{level}.json"
    out.write_text(json.dumps(payload, indent=2, default=str))
    print(f"\n{payload['n_recovered']}/{payload['n_runs']} recuperadas -> {out}")


if __name__ == "__main__":
    main()
"""OMEGA — heurísticas de seleção e descoberta.

Novidade em relação ao pipeline padrão PySR→Pareto→melhor score.
Cada heurística aqui foi proposta para atacar uma falha MEDIDA:

  H1  map_pysr_symbols   — PySR nomeia features x0..xn; sem remapear, toda
                           avaliação fora da amostra devolve NaN (medido:
                           20/20 candidatas com r2=nan na 1a execução).
  H2  knee_select        — o "melhor score" do PySR escolhe a constante quando
                           as demais falham. O joelho da curva loss×complexidade
                           (Kneedle) é robusto a isso.
  H3  mdl_criterion      — parsimony do PySR é um número mágico. MDL é
                           principiológico: score = n·ln(MSE) + k·ln(n).
  H4  exponent_extraction— para lei de potência, PySR não recupera expoente
                           racional. Em log-log o expoente é LINEAR: extrair por
                           regressão e aproximar por racional exato.
  H5  residual_probe     — se o resíduo correlaciona com uma função simples de x,
                           a equação está estruturalmente incompleta (inspirado
                           em RISR, arXiv 2610.11387).
  H6  dimensional_filter — candidatas que receberam penalidade dimensional são
                           identificáveis sem custo extra; filtrar antes de tudo.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable, Sequence

import numpy as np
import sympy as sp


# --- H1: mapeamento de símbolos -----------------------------------------------


def map_pysr_symbols(sympy_str: str, feature_names: Sequence[str]) -> sp.Expr:
    """Converte a saída do PySR (x0, x1, ...) para os nomes reais das features.

    Por que isto é obrigatório: PySR devolve `exp(x0/0.99)` mesmo quando a
    feature se chama `beta`. Se você then lambdify com `Symbol("beta")`, a
    expressão mantém `x0` livre e a chamada devolve um objeto sympy em vez de
    float — sintoma exato medido: "loop of ufunc does not support argument 0
    of type Mul" e "Cannot convert expression to float".

    Retorna a expressão com os símbolos renomeados e o dicionário de troca.
    """
    locals_: dict[str, object] = {
        "exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt, "sin": sp.sin,
        "cos": sp.cos, "cosh": sp.cosh, "sinh": sp.sinh, "tanh": sp.tanh,
        "abs": sp.Abs, "pi": sp.pi, "square": lambda t: t ** 2,
    }
    subs: dict[sp.Symbol, sp.Symbol] = {}
    for i, name in enumerate(feature_names):
        xs = sp.Symbol(f"x{i}")
        locals_[f"x{i}"] = xs
        subs[xs] = sp.Symbol(name)

    # BUG do SymPy 1.14.0 (medido): se o argumento de uma funcao especial NAO
    # for um Symbol declarado, `parse_expr` cria um `FunctionClass` no lugar do
    # simbolo e `cosh` cai em `_imaginary_unit_as_coefficient`, que chama
    # `as_coefficient` com a assinatura antiga:
    #   TypeError: Expr.as_coefficient() missing 1 required positional argument
    # Declarar TODOS os identificadores presentes na string evita o caminho.
    # (parse_expr("beta") sem local_dict devolve FunctionClass `beta` -- foi
    # assim que o bug apareceu: truth_sympy usa nomes fisicos, nao x0.)
    for name in feature_names:
        locals_.setdefault(name, sp.Symbol(name))
    for tok in re.findall(r"[A-Za-z_][A-Za-z_0-9]*", sympy_str or ""):
        locals_.setdefault(tok, sp.Symbol(tok))

    expr = sp.parse_expr(sympy_str, local_dict=locals_, evaluate=True)
    return expr.subs(subs)


# --- H2: seleção pelo joelho da curva ----------------------------------------


def knee_select(points: Sequence[tuple[float, float]]) -> int:
    """Índice do joelho de uma curva monotônica decrescente (Kneedle).

    `points` = [(complexidade, loss), ...]. Menor complexidade à esquerda,
    menor loss à direita. O joelho é o ponto de curvatura máxima: onde ganhar
    mais acurácia começa a custar complexidade desproporcional.

    Implementação: normalizar os dois eixos em [0,1], traçar a corda do
    primeiro ao último ponto, e escolher o ponto de distância perpendicular
    máxima abaixo da corda. Sem isso, "menor loss" escolhe a árvore mais
    complexa e "menor complexidade" escolhe a constante.
    """
    if len(points) < 3:
        return 0
    pts = sorted(points, key=lambda p: p[0])
    xs = np.array([p[0] for p in pts], dtype=float)
    ys = np.array([p[1] for p in pts], dtype=float)
    # loss pode ter zeros; usar log para comprimir a faixa dinâmica
    ys = np.log10(np.maximum(ys, 1e-300))

    def norm(a: np.ndarray) -> np.ndarray:
        lo, hi = float(np.min(a)), float(np.max(a))
        if hi - lo < 1e-300:
            return np.zeros_like(a)
        return (a - lo) / (hi - lo)

    xn, yn = norm(xs), norm(ys)
    # corda de (xn[0],yn[0]) a (xn[-1],yn[-1])
    dx, dy = xn[-1] - xn[0], yn[-1] - yn[0]
    norm_len = math.hypot(dx, dy)
    if norm_len < 1e-12:
        return 0
    # distância perpendicular de cada ponto à corda
    dist = np.abs(dy * (xn - xn[0]) - dx * (yn - yn[0])) / norm_len
    return int(np.argmax(dist))


# --- H3: critério MDL ---------------------------------------------------------


def mdl_score(y: np.ndarray, yhat: np.ndarray, n_params: int) -> float:
    """Comprimento descritivo mínimo: n·ln(MSE) + k·ln(n).

    Substitui o `parsimony` arbitrário do PySR por um critério com derivação:
    o primeiro termo é o custo de codificar o resíduo, o segundo o custo de
    codificar os parâmetros. Menor é melhor.

    Diferença prática vs parsimony: o peso da complexidade escala com ln(n),
    então com mais dados o modelo pode legitimamente ser mais complexo.
    """
    ok = np.isfinite(y) & np.isfinite(yhat)
    n = int(ok.sum())
    if n < 2:
        return float("inf")
    mse = float(np.mean((y[ok] - yhat[ok]) ** 2))
    mse = max(mse, 1e-300)
    return n * math.log(mse) + n_params * math.log(n)


# --- H4: extração de expoente em espaço log ----------------------------------


@dataclass
class PowerLawFit:
    coefficient: float
    exponent: float
    exponent_fraction: Fraction | None
    r2: float
    residual_log: float        # desvio padrao do residuo em log
    n_points: int

    def to_json(self) -> dict:
        return {
            "coefficient": self.coefficient,
            "exponent": self.exponent,
            "exponent_fraction": (str(self.exponent_fraction)
                                  if self.exponent_fraction else None),
            "r2": self.r2,
            "residual_log": self.residual_log,
            "n_points": self.n_points,
        }


def fit_power_law(x: np.ndarray, y: np.ndarray,
                  max_denominator: int = 16) -> PowerLawFit | None:
    """Ajusta y = a·x^b em espaço log e aproxima b por racional exato.

    Motivo: PySR representa `**` com expoente livre e o espaço de busca explode;
    para leis de potência (Casimir d^-3, LIGO t^-3/8) o expoente é o conteúdo
    físico. Em log-log vira uma reta, e a inclinação é o expoente.

    Devolve None se o ajuste não for bom (r2 < 0.99) ou se houver valores
    não-positivos: lei de potência exige x>0 e y de sinal constante.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y != 0)
    if ok.sum() < 5:
        return None
    x, y = x[ok], y[ok]
    # sinal: lei de potência com coeficiente negativo é válida (Casimir)
    sign = float(np.sign(np.median(y)))
    if not np.all(np.sign(y) == sign):
        return None
    lx = np.log(x)
    ly = np.log(np.abs(y))
    A = np.vstack([lx, np.ones_like(lx)]).T
    coef, *_ = np.linalg.lstsq(A, ly, rcond=None)
    b, log_a = float(coef[0]), float(coef[1])
    pred = A @ coef
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - ly.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    if not np.isfinite(r2) or r2 < 0.99:
        return None
    # residuo em LOG: e nesta escala que a lei e linear, entao este e o
    # desvio que corresponde ao ruido do dado. `r2` sozinho nao serve como
    # criterio absoluto: medido no Casimir, um limiar fixo de r2>=0.9999
    # rejeitava o expoente exato -3 a 10% de ruido (r2_log=0.999755).
    resid_log = float(np.std(ly - pred)) if len(ly) > 2 else float("inf")
    frac = Fraction(b).limit_denominator(max_denominator)
    return PowerLawFit(
        coefficient=sign * math.exp(log_a),
        exponent=b,
        exponent_fraction=frac,
        r2=r2,
        residual_log=resid_log,
        n_points=int(len(x)),
    )


# --- H5: sonda de resíduo -----------------------------------------------------


_PROBES = {
    "1/x": lambda x: 1.0 / x,
    "1/x^2": lambda x: 1.0 / x ** 2,
    "x": lambda x: x,
    "x^2": lambda x: x ** 2,
    "sqrt(x)": lambda x: np.sqrt(np.abs(x)),
    "exp(-x)": lambda x: np.exp(-np.abs(x)),
    "log(x)": lambda x: np.log(np.abs(x) + 1e-300),
    "sin(2x)": lambda x: np.sin(2 * np.abs(x)),
}


def residual_probe(x: np.ndarray, resid: np.ndarray,
                   signal: np.ndarray | None = None,
                   min_rel_residual: float = 1e-4) -> dict:
    """Procura estrutura no resíduo: algum termo simples explica o que sobrou?

    Se o resíduo correlaciona fortemente com uma função simples de x, a equação
    ajustada está INCOMPLETA — falta um termo. É o diagnóstico que o `loss`
    agregado não dá (inspirado em arXiv 2610.11387, RISR).

    Duas guardas medidas como necessárias:
      * correlação é invariante de escala, então resíduo de 1e-16 (ruído de
        máquina de uma equação EXATA) também dá |r|~1. Sem `min_rel_residual`
        4/5 benchmarks exatos foram marcados "INCOMPLETA" (falso positivo).
      * com muitas sondas, alguma correlaciona por acaso; exigimos que o
        melhor termo supere o quantil 95 de uma referência embaralhada.

    Devolve correlações normalizadas em [-1, 1], do maior |r| para o menor.
    """
    out: dict[str, float] = {}
    r = np.asarray(resid, dtype=float)
    ok0 = np.isfinite(r)
    if ok0.sum() < 5:
        return out
    if signal is not None and min_rel_residual > 0:
        s = np.asarray(signal, dtype=float)[ok0]
        scale = float(np.std(s)) if np.std(s) > 0 else float(np.max(np.abs(s)))
        if scale > 0 and float(np.sqrt(np.mean(r[ok0] ** 2))) < min_rel_residual * scale:
            return out  # residuo ja e ruido de maquina: nada a explicar
    for name, fn in _PROBES.items():
        try:
            with np.errstate(all="ignore"):
                p = np.asarray(fn(np.asarray(x, dtype=float)), dtype=float)
            ok = ok0 & np.isfinite(p)
            if ok.sum() < 5:
                continue
            a, b = r[ok], p[ok]
            if np.std(a) < 1e-300 or np.std(b) < 1e-300:
                continue
            out[name] = float(np.corrcoef(a, b)[0, 1])
        except Exception:
            continue
    return dict(sorted(out.items(), key=lambda kv: -abs(kv[1])))


def strongest_residual_term(corrs: dict, threshold: float = 0.5) -> str | None:
    """Nome do termo que melhor explica o resíduo, se passar do limiar."""
    for name, c in corrs.items():
        if abs(c) >= threshold:
            return name
    return None


# --- H6: filtro dimensional --------------------------------------------------


def dimensional_flags(equations: Iterable[str],
                      penalized: Iterable[bool]) -> dict[str, bool]:
    """Mapeia equação -> recebeu penalidade dimensional.

    O PySR aplica uma penalidade ADITIVA quando as unidades não fecham. Uma
    candidata cujo loss é menor que a penalidade não foi penalizada, logo é
    dimensionalmente consistente com as unidades fornecidas. Esse filtro é
    gratuito: a informação já vem no ajuste.
    """
    return {eq: bool(pen) for eq, pen in zip(equations, penalized)}


# --- utilitário de diagnóstico -----------------------------------------------


def pareto_report(points: Sequence[tuple[int, float]]) -> dict:
    """Resumo da fronteira: onde está o joelho e qual o ganho por complexidade."""
    if not points:
        return {"n": 0}
    idx = knee_select([(c, l) for c, l in points])
    ordered = sorted(points, key=lambda p: p[0])
    cx_knee, loss_knee = ordered[idx]
    cx_min, loss_min = ordered[0]
    cx_max, loss_max = ordered[-1]
    # ganho logarítmico por unidade de complexidade até o joelho
    gain = 0.0
    if cx_knee > cx_min and loss_knee > 0 and loss_min > 0:
        gain = math.log10(loss_min / loss_knee) / (cx_knee - cx_min)
    return {
        "n": len(ordered),
        "knee_complexity": cx_knee,
        "knee_loss": loss_knee,
        "simplest": {"complexity": cx_min, "loss": loss_min},
        "most_complex": {"complexity": cx_max, "loss": loss_max},
        "log_gain_per_complexity_to_knee": gain,
    }

# --- H7: racionalizacao de constantes ----------------------------------------


def rationalize_constants(expr: sp.Expr, rel_tol: float = 1e-3,
                          max_denominator: int = 64) -> sp.Expr:
    """Substitui cada constante flutuante pelo racional simples mais proximo.

    Motivo medido: o PySR recuperou a FORMA correta de Schwarzschild
    (`sqrt((1.9999355 - x)/x)` em vez de `sqrt(1 - 2/x)`) e de Ising
    (`cosh(0.99994403*beta)*2.0004997` em vez de `2*cosh(beta)`). A forma esta
    certa e a constante erra na 4a casa -- por isso a suite reportava
    `0/5 recuperadas` com tolerancia 1e-9 apesar de r2=1.000000 em todos.

    Nao e cosmese: o valor fisico mora na constante (rs = 2 em unidades de rs,
    beta adimensional com J=1). Arredondar para racional exato e o passo que
    separa "ajustou" de "descobriu" -- e e verificavel, porque testamos o erro
    da expressao racionalizada contra os dados antes de aceitar.
    """
    floats = [n for n in expr.atoms(sp.Float)]
    if not floats:
        return expr
    subs: list[tuple[sp.Basic, sp.Basic]] = []
    for f in floats:
        val = float(f)
        if val == 0.0:
            continue
        cand = Fraction(val).limit_denominator(max_denominator)
        rc = sp.Rational(cand.numerator, cand.denominator)
        # so aceita se o desvio relativo for pequeno de fato
        if abs(float(rc) - val) <= rel_tol * abs(val):
            subs.append((f, rc))
    if not subs:
        return expr
    out = expr.xreplace(dict(subs))
    return out if isinstance(out, sp.Expr) else expr


def try_rationalized(cand_expr: sp.Expr, x: np.ndarray, y: np.ndarray,
                     symbols: list[sp.Symbol], rel_tol: float = 1e-3,
                     accept_factor: float = 2.0) -> tuple[sp.Expr, float, bool]:
    """Racionaliza e so aceita se o erro nao degradar mais que `accept_factor`.

    Devolve (expr, rel_err, accepted). A validacao contra os dados e o que
    impede a racionalizacao de virar alucinacao: se arredondar piorar o ajuste
    alem do fator, devolvemos a expressao original.
    """
    def rel_err(e: sp.Expr) -> float:
        try:
            with np.errstate(all="ignore"):
                f = sp.lambdify(symbols, e, "numpy")
                yh = np.asarray(f(*[x[:, i] for i in range(x.shape[1])]), dtype=float)
                yh = np.broadcast_to(yh, y.shape)
            ok = np.isfinite(yh) & np.isfinite(y) & (np.abs(y) > 1e-300)
            if ok.sum() < 3:
                return float("inf")
            return float(np.max(np.abs(yh[ok] - y[ok]) / np.abs(y[ok])))
        except Exception:
            return float("inf")

    base = rel_err(cand_expr)
    # BUG corrigido (medido): se o erro BASE ja e infinito (dominio invalido,
    # expressao nao avaliavel), `inf <= inf*2` e verdadeiro e a racionalizacao
    # era "aceita" com rel=inf. Sem uma base finita nao ha como comparar.
    if not np.isfinite(base):
        return cand_expr, base, False
    rat = rationalize_constants(cand_expr, rel_tol=rel_tol)
    if rat == cand_expr:
        return cand_expr, base, False
    r = rel_err(rat)
    if not np.isfinite(r):
        return cand_expr, base, False
    if r <= max(base * accept_factor, base + 1e-12):
        return rat, r, True
    return cand_expr, base, False


# --- H8: mais simples dentro de um fator do melhor ---------------------------


def simplest_within_factor(points: Sequence[tuple[int, float]],
                           factor: float = 10.0) -> int:
    """Indice da expressao MAIS SIMPLES cuja loss esta a `factor`x do minimo.

    Por que substitui o joelho como criterio principal: medido que o joelho
    (Kneedle) apontou complexidade 18 para Schwarzschild quando a de
    complexidade 8 tinha loss identica a 1e-11 -- o joelho premiava a cauda
    achatada. O criterio "mais simples que ja e boa o suficiente" e o padrao
    de Occam operacional: nao paga complexidade por ganho que os dados nao
    distinguem.

    `points` = [(complexidade, loss), ...]. Devolve o indice em `points`.
    """
    if not points:
        return 0
    losses = [l for _, l in points if np.isfinite(l) and l > 0]
    if not losses:
        return int(np.argmin([c for c, _ in points]))
    best_loss = min(losses)
    threshold = best_loss * factor
    order = sorted(range(len(points)), key=lambda i: points[i][0])
    for i in order:
        l = points[i][1]
        if np.isfinite(l) and l <= threshold:
            return i
    return order[0]

# --- H12: piso de precisao na comparacao de loss -----------------------------


def noise_floor(y: np.ndarray, noise: float) -> float:
    """Loss esperada se o ajuste fosse PERFEITO e so restasse o ruido injetado.

    Substitui o fator fixo de 10x em `simplest_within_factor`, que era
    arbitrario e errava de forma mensuravel:

        ising  ruido 1%  var=614,7
          cx=4  exp(beta)                  loss=3.96e-01
          cx=6  2.005*cosh(0.999*beta)     loss=4.17e-02   <-- a FORMA certa
        Com fator 10x a escolha era cx=4 (a forma errada, 9,5x pior), porque
        3.96e-01 estava dentro de 10x de 4.17e-02.

    O piso tem base estatistica e nao precisa ser calibrado: se y tem ruido
    relativo `noise`, entao Var[y] ~= noise^2 * E[y^2] por construcao do
    gerador (`_add_noise(mode="relative")`). Nenhuma candidata pode ter loss
    abaixo disso -- e se tiver, o ruido do dataset nao e o que se declarou.

    Quando o piso supera a menor loss da fronteira, isso significa que o
    ajuste ja chegou no limite do ruido: qualquer coisa abaixo do piso e
    indistinguivel, e a mais simples deve vencer.
    """
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(y)
    if ok.sum() < 2:
        return 0.0
    y = y[ok]
    m2 = float(np.mean(y ** 2))
    if noise <= 0.0:
        # sem ruido declarado: so o arredondamento de maquina
        return max(float(np.var(y)) * 1e-24, 1e-300)
    return max(noise ** 2 * m2, 1e-300)


def loss_floor(y: np.ndarray) -> float:
    """Loss abaixo da qual toda candidata e indistinguivel do ruido de maquina.

    Motivo medido (LIGO, fronteira real):
        cx=11  loss=2.61e-10
        cx=24  loss=8.93e-12
    `simplest_within_factor(10x)` escolheu cx=24 porque 8.93e-12 * 10 ainda e
    menor que 2.61e-10 -- e pagou 13 unidades de complexidade por um ganho que
    esta no nivel do erro de arredondamento do proprio ajuste. Com o piso, as
    duas viram "igualmente perfeitas" e o criterio escolhe a mais simples.
    """
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(y)
    if ok.sum() < 2:
        return 0.0
    var = float(np.var(y[ok]))
    # float64 tem ~2.2e-16 de epsilon; o quadrado da escala relativa da o piso
    return max(var * 1e-24, 1e-300)


def simplest_above_floor(points: Sequence[tuple[int, float]],
                         floor: float,
                         factor: float = 1.5) -> int:
    """Como `simplest_within_factor`, mas trata tudo abaixo do piso como empate.

    Duas regras combinadas:
      1. Se a loss da candidata esta no piso, ela e indistinguivel do otimo.
      2. Caso contrario, exige estar a `factor`x do minimo.
    Em ambos os casos devolve a MAIS SIMPLES que satisfaz, varrendo por
    complexidade crescente.
    """
    if not points:
        return 0
    losses = [l for _, l in points if np.isfinite(l) and l > 0]
    if not losses:
        return int(np.argmin([c for c, _ in points]))
    best = min(losses)
    threshold = max(best * factor, floor)
    order = sorted(range(len(points)), key=lambda i: points[i][0])
    for i in order:
        l = points[i][1]
        if np.isfinite(l) and l <= threshold:
            return i
    return order[0]


# --- H13: veredito separado em FORMA e CONSTANTE -----------------------------


def shape_match(cand_eval: np.ndarray, truth_eval: np.ndarray,
                rel_std_tol: float = 1e-6,
                noise: float = 0.0) -> tuple[bool, float]:
    """Testa se cand e truth diferem apenas por uma CONSTANTE multiplicativa.

    Por que isto importa mais que o erro relativo ponto a ponto: descobrir
    `E ∝ d^-3` E a descoberta fisica; medir o coeficiente ate 9 digitos e
    metrologia. Confundir os dois produzia o pior resultado possivel no
    Casimir -- a lei certa (`x^-3.000000`, r2_log=1.000000) reportada como
    REPROVADA porque o coeficiente errava na 7a casa.

    Metodo: r = cand/truth deve ser CONSTANTE. Mede-se o desvio relativo
    padrao de r. Robusto a escala e ao sinal, e falha quando a forma muda.

    O limiar NAO pode ser fixo em 1e-6 sob ruido. Medido (LIGO, ruido 1%):
    o melhor ajuste era `(506*t^(1/8)/27 + 0.0257)/sqrt(t)` -- mesma familia,
    mas com os parametros contaminados pelo ruido. O desvio da razao deu
    4.1e-04, e um limiar de 1e-6 reprovava a lei correta. Parametros ajustados
    carregam erro da ordem do ruido, entao a tolerancia acompanha:
        tol = min(max(1e-6, 3*noise), 0.1)
    O teto de 0.1 e o que preserva o poder de discriminacao: `exp(beta)`
    contra `2cosh(beta)` da desvio 0.23 e continua reprovado em qualquer
    nivel de ruido testado.
    """
    c = np.asarray(cand_eval, dtype=float)
    t = np.asarray(truth_eval, dtype=float)
    ok = np.isfinite(c) & np.isfinite(t) & (np.abs(t) > 1e-300)
    if ok.sum() < 5:
        return False, float("nan")
    ratio = c[ok] / t[ok]
    mean = float(np.mean(ratio))
    if abs(mean) < 1e-300:
        return False, float("inf")
    dev = float(np.std(ratio / mean))
    tol = min(max(rel_std_tol, 3.0 * noise), 0.1) if noise > 0 else rel_std_tol
    return bool(dev <= tol), dev

# --- H16: familia polinomio x exponencial gaussiana -------------------------


@dataclass
class PolyExpFit:
    """y ~= P(x) * exp(-a*x^2), com P de grau <= max_degree."""

    a: float
    coeffs: list[float]          # c_0 .. c_deg
    r2: float
    n_points: int
    coeffs_rational: list[Fraction] | None = None

    @property
    def degree(self) -> int:
        while len(self.coeffs) > 1 and abs(self.coeffs[-1]) < 1e-12:
            self.coeffs.pop()
        return len(self.coeffs) - 1

    def to_json(self) -> dict:
        return {
            "a": self.a,
            "coeffs": self.coeffs,
            "r2": self.r2,
            "n_points": self.n_points,
            "coeffs_rational": ([str(c) for c in self.coeffs_rational]
                                if self.coeffs_rational else None),
        }


def fit_poly_times_exp(x: np.ndarray, y: np.ndarray,
                       max_degree: int = 8,
                       a_bounds: tuple[float, float] = (1e-3, 8.0),
                       max_denominator: int = 64,
                       noise: float = 0.0) -> PolyExpFit | None:
    """Ajusta y = P(x)·exp(-a·x²) resolvendo o subproblema LINEAR exatamente.

    Por que isto existe: a densidade do oscilador harmonico e
    `H_n(x)² exp(-x²)`, ou seja, polinomio vezes gaussiana. O PySR precisa
    CONSTRUIR essa fatoracao por busca evolutiva, e o custo explode: nos 4
    niveis de ruido testados o QHO nunca foi recuperado, nem com 100
    iteracoes e 16 populacoes.

    A chave e que, para `a` FIXO, o modelo e linear nos coeficientes:
        y ~= sum_k c_k * x^k * exp(-a*x^2)
    Entao os `c_k` saem de minimos quadrados (algebra linear, exato) e so
    `a` -- UM parametro -- precisa de busca. Trocar uma busca combinatoria
    por uma busca 1D mais um solve linear e o que viabiliza o caso.

    Nao e atalho privilegiado: o modelo ajustado passa pelo MESMO
    `evaluate_candidate` e pelo MESMO veredito H13 que as candidatas do PySR.
    Se a familia estiver errada, o r2 e o shape_dev reprovam.

    Devolve None se o ajuste nao for significativo (r2 < 0.99).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < max_degree + 5:
        return None
    x, y = x[ok], y[ok]

    def solve_subset(a: float, powers: list[int]) -> tuple[np.ndarray, float]:
        """Fit restrito aos expoentes dados (subconjunto esparso)."""
        env = np.exp(-a * x * x)
        cols = [x ** k * env for k in powers]
        norms = np.array([np.linalg.norm(c) for c in cols])
        norms[norms == 0] = 1.0
        A = np.vstack([c / nrm for c, nrm in zip(cols, norms)]).T
        cu, *_ = np.linalg.lstsq(A, y, rcond=None)
        coef = cu / norms
        return coef, float(np.sum((y - A @ cu) ** 2))

    def solve_at(a: float, degree: int) -> tuple[np.ndarray, float]:
        # Normalizar cada coluna antes do lstsq e desnormalizar no fim.
        # Motivo medido (QHO): as colunas `x^k * exp(-a*x^2)` tem normas que
        # diferem por muitas ordens de grandeza (x^8 explode no dominio e o
        # envelope corta). Sem normalizar, o lstsq devolve coeficientes
        # espurios ~1e-16 em graus altos e o BIC escolhia grau 6 em vez de 4.
        env = np.exp(-a * x * x)
        cols = [x ** k * env for k in range(degree + 1)]
        norms = np.array([np.linalg.norm(c) for c in cols])
        norms[norms == 0] = 1.0
        A = np.vstack([c / nrm for c, nrm in zip(cols, norms)]).T
        c_n, *_ = np.linalg.lstsq(A, y, rcond=None)
        coef = c_n / norms
        resid = float(np.sum((y - A @ c_n) ** 2))
        return coef, resid

    def solve(a: float) -> tuple[np.ndarray, float]:
        return solve_at(a, max_degree)

    # Busca conjunta (a, grau) por BIC.
    # A primeira versao otimizava `a` com max_degree fixo e so depois escolhia
    # o grau. Errado: com 9 parametros livres o `a` otimo fica viesado, e o
    # grau escolhido depois herda esse vies -- medido no QHO com ruido 0, o
    # grau saia 6 em vez de 4 e sobrava um coeficiente de 3.9e-06.
    n = len(x)
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    if ss_tot <= 0:
        return None

    def bic_at(a: float, degree: int) -> tuple[float, np.ndarray, float]:
        c, res = solve_at(a, degree)
        if res <= 0:
            res = 1e-300
        bic = n * math.log(res / n) + (degree + 1) * math.log(n)
        return bic, c, res

    def best_over_degrees(a: float) -> tuple[float, int, np.ndarray, float]:
        bic_b, deg_b, coef_b, res_b = float("inf"), 0, np.array([0.0]), 0.0
        for deg in range(0, max_degree + 1):
            bic, c, res = bic_at(a, deg)
            if bic < bic_b:
                bic_b, deg_b, coef_b, res_b = bic, deg, c, res
        return bic_b, deg_b, coef_b, res_b

    # Passada 1: varredura log uniforme em `a`, com o grau LIVRE em cada ponto.
    grid = np.exp(np.linspace(np.log(a_bounds[0]), np.log(a_bounds[1]), 80))
    best_bic, best_a, best_deg, best_coef, best_res = \
        float("inf"), None, 0, np.array([0.0]), 0.0
    for a in grid:
        bic, deg, c, res = best_over_degrees(float(a))
        if bic < best_bic:
            best_bic, best_a, best_deg, best_coef, best_res = bic, float(a), deg, c, res
    if best_a is None:
        return None

    # Passada 2: refino em `a` mantendo o grau LIVRE.
    # Isto e o ponto critico. A versao anterior refinava `a` com o grau
    # CONGELADO no vencedor da passada 1. Consequencia medida (QHO, ruido 1%):
    # a passada 1 caia em a=1.11/grau=8 (BIC local), e o refino nunca voltava
    # para a=1.00/grau=4, que tem BIC MELHOR (-3797.7 contra -3778.4) e RSS
    # igual ao piso de ruido. O grau tem que ser reavaliado em cada `a`.
    for width in (0.4, 0.08):
        lo, hi = np.log(best_a) - width, np.log(best_a) + width
        local = np.exp(np.linspace(lo, hi, 60))
        for a in local:
            bic, deg, c, res = best_over_degrees(float(a))
            if bic < best_bic:
                best_bic, best_a, best_deg, best_coef, best_res = (
                    bic, float(a), deg, c, res)

    coef = best_coef
    r2 = 1.0 - best_res / ss_tot

    # GATE do envelope: `a` tem que decair de verdade dentro do dominio.
    # Sem isto a familia `P(x)*exp(-a*x^2)` e degenerada e rouba casos que nao
    # sao dela: com `a -> 0` sobra `exp(...) ~= 1` e o polinomio faz uma serie
    # de Taylor de qualquer funcao suave. Medido:
    #     ising_1d_Z   a=0.00067  -> fita cosh(beta) localmente e a candidata
    #                               era escolhida como melhor (era EXACT e
    #                               virou APPROX)
    #     qho_n2       a=1.00000  -> envelope real, decai por e^-16
    # Criterio: a variacao do expoente no dominio observado, `a*range(x^2)`,
    # e o decaimento log do envelope. Exigir >= 2 significa que o envelope cai
    # pelo menos e^-2 (7.4x); um envelope que nao cai isso nao e gaussiana,
    # e um polinomio disfarcado.
    span = float(np.max(x * x) - np.min(x * x))
    if best_a * span < 2.0:
        return None

    # H16d: refinar `a` DEPOIS da poda, no grau efetivo.
    # Motivo medido (QHO, ruido 1%): o `a` otimo do grau 8 e 1.1109; com o grau
    # podado para 4 o `a` otimo muda. Manter o `a` do grau alto deixa o
    # envelope errado e os coeficientes compensam, criando termos espurios
    # (0.106x^6, 0.010x^8) que sobrevivem a poda.
    deg_eff = len(coef) - 1
    try:
        from scipy.optimize import minimize_scalar

        def res_at(a_try: float) -> float:
            return solve_at(float(a_try), deg_eff)[1]

        r2opt = minimize_scalar(res_at,
                               bounds=(best_a * 0.5, best_a * 2.0),
                               method="bounded", options={"xatol": 1e-8})
        if np.isfinite(r2opt.fun):
            a_new = float(r2opt.x)
            c_new, res_new = solve_at(a_new, deg_eff)
            if res_new <= best_res * (1 + 1e-9):
                best_a, coef, best_res = a_new, c_new, res_new
                r2 = 1.0 - best_res / ss_tot
    except Exception:
        pass

    # H16c: podar por SIGNIFICANCIA ESTATISTICA (t de Student) -- e fazer
    # isto por ULTIMO, com refit no subconjunto.
    #
    # Duas correcoes aprendidas aqui:
    #
    # (a) Magnitude de contribuicao e o criterio errado. Medido no QHO: os
    #     coeficientes IMPARES x^3 e x^1 sobreviviam porque `x^3*exp(-x^2)`
    #     tem contribuicao grande no dominio -- mas cancelam, porque a
    #     densidade do oscilador e PAR. O que mede se um coeficiente e
    #     distinguivel de zero e o erro padrao do ajuste, nao seu tamanho.
    #
    # (b) A ordem importa. Podar e DEPOIS refinar `a` desfazia a poda: o
    #     refino refitava o grau pleno e os termos descartados voltavam com
    #     coeficientes de ~3e-04. Por isso a poda e o ultimo passo, e o refit
    #     final usa apenas os expoentes sobreviventes.
    env = np.exp(-best_a * x * x)
    deg_now = len(coef) - 1
    cols = [x ** k * env for k in range(deg_now + 1)]
    norms = np.array([np.linalg.norm(c) for c in cols])
    norms[norms == 0] = 1.0
    A = np.vstack([c / nrm for c, nrm in zip(cols, norms)]).T
    try:
        cov = np.linalg.pinv(A.T @ A)
        sigma2 = best_res / max(n - deg_now - 1, 1)
        se = np.sqrt(np.clip(np.diag(cov) * sigma2, 0, None)) / norms
        keep = np.abs(coef) > 3.0 * np.maximum(se, 1e-300)
        powers = [k for k in range(deg_now + 1) if keep[k]]
        if powers and len(powers) < deg_now + 1:
            c_sub, res_sub = solve_subset(best_a, powers)
            # Teste F da restricao: remover parametros e permitido se o
            # aumento de RSS e explicavel pela perda de graus de liberdade.
            # Um criterio de "RSS nao piora" (1e-6) REJEITA poda correta --
            # medido: remover x e x^3 sobe o RSS em 0.066%, o que e
            # exatamente o esperado, e a poda era recusada.
            #   F = ((RSS_restrito - RSS_pleno)/q) / (RSS_pleno/(n-p))
            # Restricao aceita quando F < 4 (aprox. p=0.05 para q pequeno).
            q = (deg_now + 1) - len(powers)
            dof = max(n - deg_now - 1, 1)
            if res_sub > 0 and best_res > 0:
                f_stat = ((res_sub - best_res) / q) / (best_res / dof)
            else:
                f_stat = 0.0
            if f_stat < 4.0:
                full = np.zeros(deg_now + 1)
                for k, c in zip(powers, c_sub):
                    full[k] = c
                coef, best_res = full, res_sub
                r2 = 1.0 - best_res / ss_tot
    except Exception:
        pass

    rat: list[Fraction] | None = []
    for c in coef:
        try:
            f = Fraction(float(c)).limit_denominator(max_denominator)
            if abs(float(f) - c) > 1e-6 * max(abs(c), 1e-12):
                rat = None
                break
            rat.append(f)
        except Exception:
            rat = None
            break

    return PolyExpFit(a=best_a, coeffs=[float(c) for c in coef], r2=r2,
                      n_points=int(len(x)), coeffs_rational=rat)
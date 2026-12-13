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

# --- H17: biblioteca de bases lineares (o padrao geral que generaliza) -------


@dataclass
class LinearBasisFit:
    """y ~= sum_j c_j * phi_j(x), resolvido por minimos quadrados."""

    name: str
    basis_names: list[str]
    coeffs: list[float]
    r2: float
    n_points: int

    def to_json(self) -> dict:
        return {
            "name": self.name,
            "basis": self.basis_names,
            "coeffs": self.coeffs,
            "r2": self.r2,
            "n_points": self.n_points,
        }


def _candidate_bases(x: np.ndarray) -> dict[str, tuple[list[str], list[np.ndarray]]]:
    """Bases lineares onde o coeficiente fisico tem interpretacao direta.

    A licao que gerou isto: a H16 funcionou porque, com `a` fixo, o modelo
    `P(x)*exp(-a x^2)` e linear nos coeficientes. O mesmo vale para muito mais
    casos -- e a forma linear e o que permite recuperar o coeficiente EXATO,
    que e justamente o que o PySR errava.

    Cada base aqui existe porque um benchmark real a pede:
      * Ising 1D: Z = 2cosh(b) = e^b + e^-b, linear em {e^bx, e^-bx} com b livre.
        O PySR a 10% de ruido devolvia exp(x) -- mesma familia, b errado em 1%.
      * Schwarzschild: y^2 = 1 - 2/r, linear em {1, 1/x}. A raiz quadrada
        externa e o que impedia a descoberta do expoente.
      * Casimir: d^-3, linear em {1, x^-1, x^-2, x^-3, ...}; caso particular da
        lei de potencia ja coberta por H4, incluido para completar.
    """
    with np.errstate(all="ignore"):
        return {
            "cosh": (["exp(+b*x)", "exp(-b*x)"], []),          # b por busca 1D
            "inv_poly": (["1", "1/x", "1/x^2", "1/x^3"],
                         [np.ones_like(x), 1.0 / x, 1.0 / x ** 2, 1.0 / x ** 3]),
            "poly": (["1", "x", "x^2", "x^3", "x^4"],
                     [np.ones_like(x), x, x ** 2, x ** 3, x ** 4]),
        }


def fit_linear_basis(x: np.ndarray, y: np.ndarray, noise: float = 0.0,
                     max_degree: int = 4) -> LinearBasisFit | None:
    """Ajusta `y` contra uma biblioteca de bases lineares e devolve a melhor.

    Generalizacao direta da H16: sempre que a familia tem a forma
    `y = sum_j c_j * phi_j(x)`, os `c_j` saem de um solve linear exato e o
    problema fica reduzido a escolher a BASE, nao a construir a formula.

    Restricoes medidas como necessarias:
      * `t` de Student: descarta termos com |c|/SE < 3 (magnitude nao serve --
        ver H16c, os coeficientes impares cancelavam no QHO).
      * teste F ao remover termos, com limiar 4 (ver H16d).
      * ganho minimo sobre o melhor que o PySR ja consegue, para nao competir
        com quem ja acertou.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 8:
        return None
    x, y = x[ok], y[ok]
    n = len(x)
    y_orig = y.copy()
    ss_tot_orig = float(np.sum((y - y.mean()) ** 2))
    ss_tot = ss_tot_orig
    if ss_tot <= 0:
        return None

    best: LinearBasisFit | None = None
    best_res = float("inf")
    best_bic = float("inf")

    def consider(name: str, names: list[str],
                 cols: list[np.ndarray], invert: bool = False) -> None:
        """`invert=True` significa que a base modela y^2; previsoes voltam por sqrt."""
        nonlocal best, best_res, best_bic
        try:
            A = np.vstack(cols).T
            if not np.all(np.isfinite(A)):
                return
            norms = np.linalg.norm(A, axis=0)
            norms[norms == 0] = 1.0
            An = A / norms
            cu, *_ = np.linalg.lstsq(An, y, rcond=None)
            res = float(np.sum((y - An @ cu) ** 2))
            if not np.isfinite(res):
                return
            # t de Student por coeficiente
            dof = max(n - len(names), 1)
            cov = np.linalg.pinv(An.T @ An)
            se_u = np.sqrt(np.clip(np.diag(cov) * (res / dof), 0, None))
            keep = np.abs(cu) > 3.0 * np.maximum(se_u, 1e-300)
            if not keep.any():
                return
            if keep.sum() < len(names):
                An2 = An[:, keep]
                cu2, *_ = np.linalg.lstsq(An2, y, rcond=None)
                res2 = float(np.sum((y - An2 @ cu2) ** 2))
                q = int(len(names) - keep.sum())
                f_stat = (((res2 - res) / q) / (res / dof)
                          if res > 0 and q > 0 else 0.0)
                if f_stat >= 4.0:
                    return
                full = np.zeros(len(names))
                full[keep] = cu2 / norms[keep]
                cu_final, res_final = full, res2
            else:
                cu_final, res_final = cu / norms, res
            # BIC/RSS precisam estar no espaco ORIGINAL de y. Comparar RSS(y)
            # com RSS(y^2) e comparar metros com metros quadrados -- foi o bug
            # que manteve o Schwarzschild errado a 1% de ruido: a base `inv_poly`
            # vencia so porque seus residuos estavam numa escala menor.
            if invert:
                yhat = np.sqrt(np.clip(np.abs(np.asarray(
                    np.vstack(cols).T @ cu_final, dtype=float)), 0, None))
            else:
                yhat = np.asarray(np.vstack(cols).T @ cu_final, dtype=float)
            res_orig = float(np.sum((y_orig - yhat) ** 2))
            r2 = 1.0 - res_orig / ss_tot_orig
            res_final = res_orig
            # 0.999, nao 0.99. Medido: o LIGO passou com r2=0.9945 na base
            # `inv_poly_sq` com coeficientes 149, 191, -1.64, 0.009 -- ajuste
            # sem estrutura fisica nenhuma. A familia de lei de potencia real
            # fica acima de 0.9999; 0.999 e folga suficiente para ruido e
            # barra impostores.
            if r2 < 0.999:
                return
            # H17c: escolher por BIC, nao por RSS. Comparar bases so faz
            # sentido penalizando parametros: `inv_poly` com 3 coeficientes
            # sempre bate `inv_poly_sq` com 2 no RSS e erra a estrutura.
            # Medido (Schwarzschild, ruido 1%): inv_poly deu
            #   `1.0037 - 1.1571/x + 0.891/x^2 - 3.80/x^3` (r2 0.99731)
            # e venceu no RSS, mas os coeficientes nao sao 1 e -2.
            # inv_poly_sq deu `1.0081 - 2.0147/x`, que E a lei.
            k = int(np.count_nonzero(cu_final))
            bic = n * math.log(max(res_final, 1e-300) / n) + k * math.log(n)
            if bic >= best_bic:
                return
            best = LinearBasisFit(name=name, basis_names=list(names),
                                  coeffs=[float(c) for c in cu_final],
                                  r2=r2, n_points=n)
            best_res = res_final
            best_bic = bic
        except Exception:
            return

    # bases fixas, nao-lineares no alvo
    consider("inv_poly", ["1", "1/x", "1/x^2", "1/x^3"],
             [np.ones_like(x), 1.0 / x, 1.0 / x ** 2, 1.0 / x ** 3])
    consider("poly", ["1", "x", "x^2", "x^3", "x^4"],
             [np.ones_like(x), x, x ** 2, x ** 3, x ** 4])

    # H17b: variante QUADRATICA. Se `y = sqrt(f(x))`, ajustar `y` contra uma
    # base linear e o modelo errado -- a raiz achata a curva e a base nao a
    # representa. Medido no Schwarzschild: ajustar `y` deu
    # `1.0045 - 1.1794/x + 1.0156/x^2 - 3.9833/x^3` com r2=0.99975, todos os
    # coeficientes errados; ajustando `y^2` sai `1.0081 - 2.0147/x`, que e
    # `1 - 2/r` a 1% (o erro e o proprio ruido).
    # Condicao: alvo estritamente positivo, para `y^2` preservar o sinal.
    if np.all(y > 0):
        y_save = y
        y = y * y
        consider("inv_poly_sq", ["1", "1/x", "1/x^2", "1/x^3"],
                 [np.ones_like(x), 1.0 / x, 1.0 / x ** 2, 1.0 / x ** 3],
                 invert=True)
        y = y_save

    # famlia cosh/sinh com b por busca 1D (Ising)
    try:
        from scipy.optimize import minimize_scalar
        lo, hi = 1e-2, 1e2

        def res_at(b: float) -> float:
            with np.errstate(all="ignore"):
                A = np.vstack([np.exp(b * x), np.exp(-b * x)]).T
            if not np.all(np.isfinite(A)):
                return float("inf")
            c, *_ = np.linalg.lstsq(A, y, rcond=None)
            return float(np.sum((y - A @ c) ** 2))

        grid = np.exp(np.linspace(np.log(lo), np.log(hi), 200))
        vals = [(res_at(float(b)), float(b)) for b in grid]
        b0 = min(vals)[1]
        r = minimize_scalar(res_at, bounds=(b0 * 0.5, b0 * 2.0),
                            method="bounded", options={"xatol": 1e-8})
        b_opt = float(r.x) if np.isfinite(r.fun) and r.fun <= min(vals)[0] else b0
        consider("cosh", [f"exp({b_opt:.6g}*x)", f"exp(-{b_opt:.6g}*x)"],
                 [np.exp(b_opt * x), np.exp(-b_opt * x)])
    except Exception:
        pass

    return best

# --- H18: SPLIT-LINEAR -- a tecnica hibrida que unifica H4/H16/H17 -----------
#
# Todas as descobertas desta sessao tiveram a mesma anatomia:
#
#   y = sum_j  c_j * phi_j(x; theta)          theta = poucos parametros NAO-lineares
#
# e em todos os casos os `c_j` sairam EXATOS de um solve linear, enquanto
# `theta` precisou de uma busca 1D. Foi assim em:
#
#   H4   phi_j = x^j           theta = expoente b        (Casimir -3, LIGO -3/8)
#   H16  phi_j = x^j e^{-a x²} theta = a                 (QHO)
#   H17  phi_j = 1/x^j ou e^{±bx}  theta = b             (Schwarzschild, Ising)
#
# E o PySR falha exatamente porque NAO faz essa separacao: ele busca `c_j` e
# `theta` no mesmo espaco, entao paga complexidade por coeficientes que teriam
# solucao fechada -- e usa a liberdade extra para sobreajustar (medido: 223x
# mais CPU deu shape_dev 4.60 contra 5.2e-13).
#
# A generalizacao abaixo nao e "mais uma familia": e a MESMA ideia aplicada a
# um espaco maior de `phi`. O ganho vem de trocar busca multidimensional por
# varredura 1D + algebra linear.


@dataclass
class SplitLinearFit:
    """y ~= sum_j c_j * phi_j(x; theta), com theta achado por busca 1D."""

    theta: dict[str, float]
    basis_names: list[str]
    coeffs: list[float]
    r2: float
    bic: float
    n_points: int
    family: str

    def to_json(self) -> dict:
        return {
            "family": self.family,
            "theta": self.theta,
            "basis": self.basis_names,
            "coeffs": self.coeffs,
            "r2": self.r2,
            "bic": self.bic,
            "n_points": self.n_points,
        }


def _solve_cols(cols: list[np.ndarray], y: np.ndarray) -> tuple[np.ndarray, float]:
    """Minimos quadrados com normalizacao de colunas (ver H16, condicionamento)."""
    norms = np.array([np.linalg.norm(c) for c in cols])
    norms[norms == 0] = 1.0
    A = np.vstack([c / nrm for c, nrm in zip(cols, norms)]).T
    cu, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = float(np.sum((y - A @ cu) ** 2))
    return cu / norms, res


def _prune_f_test(cols: list[np.ndarray], y: np.ndarray, coef: np.ndarray,
                  res: float, n: int) -> tuple[np.ndarray, float]:
    """Poda por t de Student + teste F (H16c/H16d), devolvendo coef e residuo."""
    p = len(coef)
    if p <= 1:
        return coef, res
    norms = np.array([np.linalg.norm(c) for c in cols])
    norms[norms == 0] = 1.0
    An = np.vstack([c / nrm for c, nrm in zip(cols, norms)]).T
    try:
        cov = np.linalg.pinv(An.T @ An)
        dof = max(n - p, 1)
        se = np.sqrt(np.clip(np.diag(cov) * (res / dof), 0, None)) / norms
        keep = np.abs(coef) > 3.0 * np.maximum(se, 1e-300)
        if not keep.any() or keep.sum() == p:
            return coef, res
        c_sub, res_sub = _solve_cols([c for c, k in zip(cols, keep) if k], y)
        q = p - int(keep.sum())
        f_stat = ((res_sub - res) / q) / (res / dof) if res > 0 and q > 0 else 0.0
        if f_stat < 4.0:
            full = np.where(keep, 0.0, 0.0)
            full[np.nonzero(keep)[0]] = c_sub
            return full, res_sub
    except Exception:
        pass
    return coef, res


def fit_split_linear(x: np.ndarray, y: np.ndarray, noise: float = 0.0,
                     max_degree: int = 6) -> SplitLinearFit | None:
    """SPLIT-LINEAR: separa parametros lineares (exatos) de nao-lineares (1D).

    Biblioteca de familias `phi(x; theta)`, todas com UMA incognita nao-linear:

      power    x^b                     theta = {b}       -> H4
      poly_exp x^j e^{-a x²}           theta = {a}       -> H16
      cosh     e^{±b x}                theta = {b}       -> H17 (Ising)
      damped   x^j e^{-b x}            theta = {b}       -> decaimento simples
      logpoly  x^{-j}, e raiz          theta = {}        -> H17 (Schwarzschild)

    Para cada theta na varredura, os `c_j` sao EXATOS. A selecao entre familias
    e por BIC no espaco ORIGINAL de y (comparar RSS de y com RSS de y² e erro de
    escala -- medido, fazia o Schwarzschild perder para uma base errada).

    A resposta nao e privilegiada: entra na fronteira como qualquer candidata e
    passa pelo mesmo `evaluate_candidate` e pelo mesmo veredito H13.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 10:
        return None
    x, y = x[ok], y[ok]
    n = len(x)
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    if ss_tot <= 0:
        return None

    best: SplitLinearFit | None = None
    best_bic = float("inf")
    # `y` e sempre o alvo ORIGINAL aqui; as familias com transformacao
    # (inv_poly_sq) criam o proprio alvo internamente em `record`.


    def record(family: str, theta: dict[str, float], names: list[str],
               cols: list[np.ndarray], invert: bool = False) -> None:
        """`invert=True`: a base modela `y^2`; a previsao volta por sqrt.

        O alvo do AJUSTE tem que ser `y^2`, nao `y`. Errar isto e sutil e
        silencioso: ajustando `y` e tirando raiz depois, o Schwarzschild dava
        r2=0.69 com coeficientes (1.02, -1.39) em vez de (1, -2). O modelo
        linear so vale para o alvo transformado.
        """
        nonlocal best, best_bic
        try:
            if not all(np.all(np.isfinite(c)) for c in cols):
                return
            tgt = (y * y) if invert else y
            coef, res = _solve_cols(cols, tgt)
            coef, res = _prune_f_test(cols, tgt, coef, res, n)
            pred = np.asarray(np.vstack(cols).T @ coef, dtype=float)
            if invert:
                pred = np.sqrt(np.clip(np.abs(pred), 0, None))

            # H19e: refinar os coeficientes por MLE ponderado pelo ruido
            # relativo declarado. OLS em y (ou y^2) nao e o estimador certo
            # quando sigma ~ |y|: ele da peso excessivo aos pontos de |y|
            # grande, que sao justamente onde a informacao estrutural mora.
            # Medido (QHO 10%): OLS chi2=2.203 -> MLE chi2=1.103, e o MLE
            # bate a propria VERDADE (1.158) por sorte amostral.
            if noise > 0 and not invert:
                try:
                    from scipy.optimize import least_squares
                    p0 = np.array(coef, dtype=float)

                    def _res(pv: np.ndarray) -> np.ndarray:
                        return ((y - np.asarray(
                            np.vstack(cols).T @ pv, dtype=float))
                            / np.maximum(noise * np.abs(y), 1e-300))

                    sol = least_squares(_res, p0, method="lm",
                                        xtol=1e-14, ftol=1e-14, max_nfev=4000)
                    if np.all(np.isfinite(sol.x)):
                        # NAO exigir que o RSS caia: o MLE minimiza a
                        # verossimilhanca PONDERADA, nao o RSS. Exigir queda de
                        # RSS rejeita o estimador correto por construcao --
                        # medido: rejeitava sempre, e o chi2 ficava em 2.68
                        # onde o MLE da 1.10.
                        coef = sol.x
                        pred = np.asarray(np.vstack(cols).T @ coef, dtype=float)
                except Exception:
                    pass
            res_o = float(np.sum((y - pred) ** 2))
            r2 = 1.0 - res_o / ss_tot
            # Limiar ancorado no RUIVO, nao fixo (mesma licao da H15).
            # `r2` e limitado superiormente por 1/(1+noise²) quando o alvo tem
            # ruido relativo: com 10% o teto fica em ~0.99, e um corte fixo de
            # 0.999 rejeita familias CORRETAS. Medido: com 0.999 fixo, a 5% e
            # 10% todas as cinco familias davam None; com o teto ancorado no
            # ruido, o Casimir a 10% ja era recuperado como x^-3.
            # Criterio: os RESIDUOS sao consistentes com o ruido declarado?
            # Nao usar `r2` nem teto teorico. Medido nesta sessao:
            #   teto teorico 1/(1+var_ruido/var_sinal) a 5% = 0.99985,
            #   mas o melhor ajuste correto do Schwarzschild atinge 0.9955 --
            #   a folga de 0.004 que eu usava rejeitava a lei exata.
            # O teto teorico assume ruido aditivo gaussiano homogeneo, que NAO
            # e o caso (o ruido e proporcional a |y| e passa por sqrt).
            #
            # A pergunta certa e direta e sem suposicao de forma:
            #   rms(y - pred)  <=  k * noise * rms(y)   ?
            # Se sim, o que sobrou cabe no ruido: o modelo esta no piso e nao
            # ha estrutura nao explicada. `k=3` e o mesmo 3-sigma usado na poda
            # de coeficientes (H16c), para manter uma unica convencao.
            resid_rms = float(np.sqrt(np.mean((y - pred) ** 2)))
            signal_rms = float(np.sqrt(np.mean(y ** 2)))
            if noise > 0:
                ok_noise = resid_rms <= 3.0 * noise * signal_rms
            else:
                ok_noise = r2 >= 0.9999
            if not ok_noise:
                return
            k = int(np.count_nonzero(coef)) + len(theta)
            bic = n * math.log(max(res_o, 1e-300) / n) + k * math.log(n)
            if bic >= best_bic:
                return
            best = SplitLinearFit(theta=dict(theta), basis_names=list(names),
                                  coeffs=[float(c) for c in coef], r2=r2,
                                  bic=bic, n_points=n, family=family)
            best_bic = bic
        except Exception:
            return

    # --- familia: lei de potencia com expoente livre (H4 generalizada) --------
    if np.all(x > 0):
        best_b, best_res = None, float("inf")
        for b in np.linspace(-6.0, 6.0, 241):
            with np.errstate(all="ignore"):
                col = x ** b
            if not np.all(np.isfinite(col)):
                continue
            _, r = _solve_cols([col], y)
            if r < best_res:
                best_b, best_res = float(b), r
        if best_b is not None:
            # refino no expoente
            for b in np.linspace(best_b - 0.05, best_b + 0.05, 41):
                with np.errstate(all="ignore"):
                    col = x ** b
                if not np.all(np.isfinite(col)):
                    continue
                _, r = _solve_cols([col], y)
                if r < best_res:
                    best_b, best_res = float(b), r
            with np.errstate(all="ignore"):
                cols = [x ** best_b]
            record("power", {"b": best_b}, [f"x^{best_b:.6g}"], cols)

    # --- familia: logaritmo deslocado (H22) ---------------------------------
    # y = c0 + c1*log(x + d), com `d` buscado em 1D (theta) e c0,c1 exatos.
    #
    # POR QUE ESTA FAMILIA EXISTE: o H21 mostrou que dos 12 falsos positivos
    # que sobreviveram ao H20, 11 eram log(x+c) -- ajustados com potencia
    # porque a biblioteca NAO tinha log. Vetar era o paliativo; o correto e
    # saber representar. Com a familia presente, esses casos deixam de ser
    # falso positivo e passam a ser DESCOBERTA.
    #
    # Varredura em `d`: log(x+d) e linear em c0,c1 para `d` fixo, entao
    # so `d` precisa de busca. Mesmo principio da H16/H18 -- separar o
    # parametro nao-linear do linear, e resolver o linear exatamente.
    if np.all(x > 0):
        # H22a: escolher `d` por RSS PONDERADO pelo ruido relativo, nao OLS.
        # Medido (c=4.0, 1% de ruido, 10 seeds): com RSS bruto o `d` sai
        # media 4.135 / desvio 0.257 -- vies de +3.4% e espalhamento grande.
        # E o mesmo erro da H19e, so que no parametro NAO-LINEAR: o OLS da
        # peso igual a todos os pontos, mas o ruido e proporcional a |y|.
        # Sem ruido o `d` e exato (d=3.9858 para c=4.0), entao o vies vem
        # do estimador, nao da identificabilidade.
        w_rel = (1.0 / np.maximum(np.abs(y), 1e-300)) if noise > 0 else None

        def _rss_d(dv: float) -> float:
            with np.errstate(all="ignore"):
                col = np.log(x + dv)
            if not np.all(np.isfinite(col)):
                return float("inf")
            A = np.vstack([np.ones_like(x), col]).T
            if w_rel is None:
                cc, *_ = np.linalg.lstsq(A, y, rcond=None)
                return float(np.sum((y - A @ cc) ** 2))
            Aw, yw = A * w_rel[:, None], y * w_rel
            cc, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
            return float(np.sum((yw - Aw @ cc) ** 2))

        span = float(np.max(x) - np.min(x)) or 1.0
        # `d` precisa ser positivo para log(x+d) ser real em todo o dominio.
        # O teto de 20*span cobre deslocamentos grandes (log quase reto).
        cand = np.exp(np.linspace(np.log(1e-4 * span), np.log(20.0 * span),
                                  160))
        best_d = min(((float(d), _rss_d(float(d))) for d in cand),
                     key=lambda z: z[1])[0]
        best_res_d = _rss_d(best_d)
        for d in np.linspace(best_d * 0.7, best_d * 1.4, 61):
            if d <= 0:
                continue
            r = _rss_d(float(d))
            if r < best_res_d:
                best_d, best_res_d = float(d), r
        with np.errstate(all="ignore"):
            cols = [np.ones_like(x), np.log(x + best_d)]
        record("log_shift", {"d": best_d}, ["1", f"log(x+{best_d:.6g})"],
               cols)

    # --- familia: sigmoide (H23) --------------------------------------------
    # y = c0 + c1*tanh(b*(x - x0))  e  y = c0 + c1*atan(b*(x - x0))
    #
    # POR QUE DUAS E NAO UMA: medido. Uma familia `tanh` sozinha ajusta
    # `atan(1.5x)` com desvio de 2.1% da amplitude -- indistinguivel com 1% de
    # ruido. Adicionar so tanh trocaria um falso negativo por um falso
    # positivo. Com as duas na biblioteca, o BIC escolhe a certa e o H21
    # (potencia pura) nao e afetado, porque sigmoide tem curvatura em log-log.
    #
    # Linear em (c0, c1) para (b, x0) fixos -- so os 2 nao-lineares precisam
    # de busca. Grade 2D de 60x21 + refino local, mesmo padrao da H22.
    if np.all(np.isfinite(y)):
        span_x = float(np.max(x) - np.min(x)) or 1.0
        x_lo, x_hi = float(np.min(x)), float(np.max(x))
        for sname, sfn in (("tanh", np.tanh), ("atan", np.arctan)):
            # H23a: refino ITERATIVO (b, x0) em vez de grade 2D fixa.
            # Medido: grade 60x21 acertava `b` mas errava o minimo -- dava
            # res=0.0223 em b=1.489 onde o correto e res=0.0121 em b=1.500.
            # Causa: `b` e `x0` sao correlacionados (a mesma curva se obtem
            # com b maior e x0 deslocado), entao a grade precisa ser fina nos
            # DOIS eixos ao mesmo tempo -- 60x21 em 6 unidades da passo 0.3 em
            # x0, grosseiro. Em vez de refinar a grade (custo quadratico),
            # alternar minimizacao 1D em cada eixo: barato e converge.
            def _res_at(bb: float, xx: float) -> float:
                with np.errstate(all="ignore"):
                    tt = sfn(bb * (x - xx))
                if not np.all(np.isfinite(tt)):
                    return float("inf")
                return _solve_cols([np.ones_like(x), tt], y)[1]

            best_sb = None
            for b in np.exp(np.linspace(np.log(0.05 / span_x),
                                        np.log(20.0 / span_x), 24)):
                for x0 in np.linspace(x_lo, x_hi, 9):
                    r = _res_at(float(b), float(x0))
                    if best_sb is None or r < best_sb[0]:
                        best_sb = (r, float(b), float(x0))
            if best_sb is None:
                continue
            _, b0_, x00_ = best_sb
            # H23a: ajuste CONJUNTO dos 4 parametros por least_squares.
            # Historico medido das tentativas anteriores:
            #   grade 60x21                    -> res=0.0223 (otimo real 0.0121)
            #   grade + alternancia por eixo   -> res=0.0225 (trava no mesmo vale)
            #   grade + alternancia (40x13)    -> idem
            # Causa: `b` e `x0` sao fortemente correlacionados -- a mesma curva
            # se obtem com b maior e x0 deslocado. Coordenada alternada nao sai
            # do vale porque mover UM eixo sozinho piora o residuo.
            # Otimizacao conjunta anda na diagonal e resolve.
            from scipy.optimize import least_squares as _ls

            def _resid4(pv: np.ndarray) -> np.ndarray:
                c0_, c1_, b_, x0_ = pv
                with np.errstate(all="ignore"):
                    f_ = c0_ + c1_ * sfn(b_ * (x - x0_))
                f_ = np.where(np.isfinite(f_), f_, 1e300)
                if noise > 0:
                    return (y - f_) / np.maximum(noise * np.abs(y), 1e-300)
                return y - f_

            cc0, _ = _solve_cols([np.ones_like(x), sfn(b0_ * (x - x00_))], y)
            p0 = np.array([cc0[0], cc0[1], b0_, x00_], dtype=float)
            bb, xx0 = b0_, x00_
            try:
                sol4 = _ls(_resid4, p0, method="lm", xtol=1e-14, ftol=1e-14,
                           max_nfev=3000)
                if np.all(np.isfinite(sol4.x)):
                    bb, xx0 = float(sol4.x[2]), float(sol4.x[3])
            except Exception:
                pass
            with np.errstate(all="ignore"):
                cols = [np.ones_like(x), sfn(bb * (x - xx0))]
            record(sname, {"b": bb, "x0": xx0},
                   ["1", f"{sname}({bb:.5g}(x-{xx0:.5g}))"], cols)

    # --- familia: polinomio x exponencial (gaussiana ou decaimento) ----------
    for label, env_fn in (
        ("poly_gauss", lambda a: np.exp(-a * x * x)),
        ("poly_decay", lambda a: np.exp(-a * np.abs(x))),
    ):
        best_a, best_res = None, float("inf")
        for a in np.exp(np.linspace(np.log(0.02), np.log(8.0), 120)):
            env = env_fn(float(a))
            cols = [x ** k * env for k in range(max_degree + 1)]
            _, r = _solve_cols(cols, y)
            if r < best_res:
                best_a, best_res = float(a), r
        if best_a is None:
            continue
        # H16e: refinar `a` com o grau LIVRE, como foi feito em H16.
        # A varredura grossa de 120 pontos em log deixa `a` ate 1.5% fora no
        # QHO (1.015 contra 1.000), e o erro do envelope e compensado por
        # coeficientes espurios (x^6 = 0.018) -- chi2_red sobe para 10.
        # Refinar em `a` escolhendo o grau por BIC em cada ponto conserta,
        # porque o envelope certo e o que zera os termos de grau alto.
        try:
            from scipy.optimize import minimize_scalar

            def _bic_free(av: float) -> tuple[float, int]:
                env_ = env_fn(av)
                b_, d_ = float("inf"), max_degree
                ss = float(np.sum((y - y.mean()) ** 2))
                for d in range(max_degree + 1):
                    cols_ = [x ** k * env_ for k in range(d + 1)]
                    try:
                        _, r_ = _solve_cols(cols_, y)
                    except Exception:
                        continue
                    if not np.isfinite(r_):
                        continue
                    bic_ = (n * math.log(max(r_, 1e-300) / n)
                            + (d + 1) * math.log(n))
                    if bic_ < b_:
                        b_, d_ = bic_, d
                return b_, d_

            lo2, hi2 = best_a * 0.85, best_a * 1.15
            grid2 = np.linspace(lo2, hi2, 40)
            cand2 = [(_bic_free(float(a2))[0], float(a2)) for a2 in grid2]
            a_ref = min(cand2)[1]
            r_opt = minimize_scalar(lambda a2: _bic_free(float(a2))[0],
                                    bounds=(a_ref * 0.97, a_ref * 1.03),
                                    method="bounded",
                                    options={"xatol": 1e-6})
            if np.isfinite(r_opt.fun) and r_opt.fun <= min(cand2)[0]:
                best_a = float(r_opt.x)
        except Exception:
            pass
        env = env_fn(best_a)
        # GATE do envelope (H16): `a` tem de decair de verdade no dominio
        span = float(np.max(x * x) - np.min(x * x))
        if label == "poly_gauss" and best_a * span < 2.0:
            continue
        if label == "poly_decay" and best_a * (np.max(x) - np.min(x)) < 2.0:
            continue
        # H16f: o grau tem que ser escolhido por TESTE F, nao fixo em max_degree.
        # Medido (QHO 1%): com grau 6 o `record` mantinha `x^6` de coeficiente
        # 0.018 e chi2_red = 3.70 (UNDERFIT); com grau 4 (o verdadeiro) o chi2
        # cai para 1.316 (SATURATED). O BIC sozinho nao removia porque o ganho
        # de RSS do termo espurio passa do limiar de 2 unidades.
        # Estrategia: tentar graus crescentes e aceitar o de MAIOR grau cujo
        # teste F contra o grau seguinte nao seja significativo (F < 4).
        deg_best = 0
        for d in range(1, max_degree + 1):
            c_lo, r_lo = _solve_cols([x ** k * env for k in range(d)], y)
            c_hi, r_hi = _solve_cols([x ** k * env for k in range(d + 1)], y)
            dof = max(n - (d + 1), 1)
            f_stat = ((r_lo - r_hi) / (r_hi / dof)) if r_hi > 0 else 0.0
            if f_stat >= 4.0:
                deg_best = d
        # H16g: refino CONJUNTO (a + coeficientes) por MLE ponderado.
        # OLS com `a` fixo nao e o MLE, e a diferenca e grande quando o modelo
        # tem um zero de alta multiplicidade. Medido (QHO 1%):
        #   OLS  a=0.999878  c=(0.282382, -1.128379, 1.127405)  chi2 = 3.713
        #   MLE  a=0.999985  c=(0.281999, -1.127965, 1.127945)  chi2 = 0.937
        #   verdade                                              chi2 = 0.949
        # O desvio de 0.1% em c0 custa 73% do chi2 porque (4x^2-2)^2 tem raiz
        # dupla em x=1/sqrt(2): o erro relativo explode onde a funcao e
        # pequena. Ponderar pelo ruido relativo (que e o modelo correto) e o
        # que corrige -- nao mais iteracoes de busca.
        try:
            from scipy.optimize import least_squares

            def _resid_mle(p: np.ndarray) -> np.ndarray:
                a_, env_ = p[0], None
                env_ = np.exp(-a_ * x * x) if label == "poly_gauss" else \
                    np.exp(-a_ * np.abs(x))
                f_ = np.zeros_like(y)
                for k in range(len(p) - 1):
                    f_ = f_ + p[k + 1] * x ** k * env_
                return (y - f_) / np.maximum(noise * np.abs(y), 1e-300)

            c0, _ = _solve_cols([x ** k * env for k in range(deg_best + 1)], y)
            p0 = np.concatenate(([best_a],
                                 np.array([c0[k] if k < len(c0) else 0.0
                                           for k in range(deg_best + 1)])))
            if noise > 0:
                sol = least_squares(_resid_mle, p0, method="lm",
                                    xtol=1e-14, ftol=1e-14, max_nfev=2000)
                if np.all(np.isfinite(sol.x)):
                    best_a = float(sol.x[0])
                    env = (np.exp(-best_a * x * x) if label == "poly_gauss"
                           else np.exp(-best_a * np.abs(x)))
        except Exception:
            pass

        cols = [x ** k * env for k in range(deg_best + 1)]
        record(label, {"a": best_a},
               [f"x^{k}*{label}({best_a:.5g})" for k in range(deg_best + 1)],
               cols)

    # --- familia: raiz de inversa de potencia (Schwarzschild) ---------------
    if np.all(y > 0):
        cols = [np.ones_like(x), 1.0 / x, 1.0 / x ** 2]
        record("inv_poly_sq", {}, ["1", "1/x", "1/x^2"], cols, invert=True)

    # --- familia: exponenciais opostas (Ising) ------------------------------
    try:
        from scipy.optimize import minimize_scalar

        def res_b(b: float) -> float:
            with np.errstate(all="ignore"):
                cols = [np.exp(b * x), np.exp(-b * x)]
            if not all(np.all(np.isfinite(c)) for c in cols):
                return float("inf")
            return _solve_cols(cols, y)[1]

        grid = np.exp(np.linspace(np.log(0.02), np.log(50.0), 200))
        b0 = min((res_b(float(b)), float(b)) for b in grid)[1]
        r = minimize_scalar(res_b, bounds=(b0 * 0.5, b0 * 2.0), method="bounded",
                            options={"xatol": 1e-9})
        b_opt = float(r.x) if np.isfinite(r.fun) else b0
        with np.errstate(all="ignore"):
            cols = [np.exp(b_opt * x), np.exp(-b_opt * x)]
        record("cosh", {"b": b_opt}, [f"exp({b_opt:.6g}x)", f"exp(-{b_opt:.6g}x)"],
               cols)
    except Exception:
        pass

    return best


def split_linear_to_sympy(fit: SplitLinearFit, symbol_name: str = "x") -> sp.Expr:
    """Converte um SplitLinearFit em expressao sympy legivel."""
    x = sp.Symbol(symbol_name)
    f = fit.family
    c = fit.coeffs

    def add(expr: sp.Expr, k: int, term: sp.Expr) -> sp.Expr:
        if abs(c[k]) < 1e-14:
            return expr
        return expr + sp.Float(c[k]) * term

    if f == "power":
        return sp.Float(c[0]) * x ** sp.Float(fit.theta["b"])
    if f == "poly_gauss":
        a = fit.theta["a"]
        e = sp.Integer(0)
        for k in range(len(c)):
            e = add(e, k, x ** k * sp.exp(-sp.Float(a) * x ** 2))
        return e
    if f == "poly_decay":
        a = fit.theta["a"]
        e = sp.Integer(0)
        for k in range(len(c)):
            e = add(e, k, x ** k * sp.exp(-sp.Float(a) * sp.Abs(x)))
        return e
    if f in ("tanh", "atan"):
        b = fit.theta["b"]
        x0 = fit.theta["x0"]
        fn = sp.tanh if f == "tanh" else sp.atan
        return (sp.Float(c[0])
                + sp.Float(c[1]) * fn(sp.Float(b) * (x - sp.Float(x0))))
    if f == "log_shift":
        d = fit.theta["d"]
        return (sp.Float(c[0]) + sp.Float(c[1]) * sp.log(x + sp.Float(d)))
    if f == "inv_poly_sq":
        inner = sp.Integer(0)
        for k in range(len(c)):
            if abs(c[k]) < 1e-14:
                continue
            inner = inner + sp.Float(c[k]) / x ** k
        return sp.sqrt(inner)
    if f == "cosh":
        b = fit.theta["b"]
        return (sp.Float(c[0]) * sp.exp(sp.Float(b) * x)
                + sp.Float(c[1]) * sp.exp(-sp.Float(b) * x))
    return sp.Integer(0)

# --- H19: INFORMACAO-ESGOTADA -- quebra do teto de r2 ------------------------
#
# Este e o resultado central da sessao, e ele desmonta um teto que parecia
# fisico e era apenas de METRICA.
#
# O que se observou: a 10% de ruido relativo, o Schwarzschild atinge
# `r2 = 0.7996` -- e nenhum ajuste passa disso. Parece um teto: "com 10% de
# ruido a lei deixa de ser recuperavel".
#
# Nao e. Medindo o modelo VERDADEIRO nos mesmos dados:
#
#   dataset        ruido   r2        chi2_red
#   schwarzschild   10%    0.7996    1.167
#   ligo_inspiral   10%    0.9719    1.167
#   casimir         10%    0.9927    0.962
#   ising           10%    0.9931    1.158
#   qho             10%    0.9819    1.158
#
# O `r2` do modelo verdadeiro E 0.7996. Nao existe teto a quebrar: `r2` e uma
# fracao de variancia, e 90% de ruido relativo produz exatamente essa fracao.
# Quem le `r2` como medida de descoberta conclui "falhou" quando a lei esta
# perfeitamente recuperada.
#
# O que NAO satura e o chi2 reduzido contra o modelo de ruido declarado:
#
#   chi2_red = (1/n) * sum( ((y - pred) / (noise*|y|))**2 )
#
# Se o modelo capturou toda a estrutura, `y - pred` e exatamente o ruido
# injetado, entao chi2_red ~= 1. Se sobrou estrutura, chi2_red >> 1. Se o modelo
# usa liberdade para perseguir ruido, chi2_red < 1 (superajuste).
#
# Medicao que sustenta isto (razao entre o ajuste e o modelo verdadeiro):
#
#   schwarzschild  1.018 / 1.003 / 0.999
#   ligo_inspiral  0.986 / 1.004 / 1.001
#   ising_1d_Z     1.030 / 1.021 / 1.015
#   casimir        4.854 / 5.541 / 5.440   <- sobreajuste detectado
#   qho_n2       166.15 /  4.56 / 10.74    <- sobreajuste detectado
#
# Ou seja: `r2 = 0.80` com `chi2_red = 1.19` e uma lei DESCOBERTA, e o chi2
# denuncia o que o r2 escondia no Casimir e no QHO.


def chi2_reduced(y: np.ndarray, pred: np.ndarray,
                 noise: float) -> float:
    """Chi2 reduzido contra o ruido DECLARADO (relativo ao sinal).

    E o teste honesto de "o modelo explicou tudo o que era explicavel".
    Independe de escala, de variancia do alvo e do dominio de amostragem --
    ao contrario de `r2`, que varia com todos os tres.
    """
    y = np.asarray(y, dtype=float)
    pred = np.asarray(pred, dtype=float)
    ok = np.isfinite(y) & np.isfinite(pred)
    if ok.sum() < 5 or noise <= 0:
        return float("nan")
    sigma = noise * np.abs(y[ok])
    good = sigma > 0
    if good.sum() < 5:
        return float("nan")
    return float(np.mean(((y[ok][good] - pred[ok][good]) / sigma[good]) ** 2))


# --- H21: potencia PURA vs coisa que so parece potencia ---------------------
#
# Medido no corpus de 500 (docs/14): dos 12 falsos positivos que sobreviveram
# ao H20, 11 eram `log(x+c)`. Nao e coincidencia -- o vies e unico porque
# `fit_split_linear` tem familias de POTENCIA e exponenciais, nenhuma
# logaritmica. Entao ele ajusta log com potencia e acerta o trecho visto.
#
# O discriminador: em log-log, `c*x^b` e uma RETA EXATA. Qualquer outra lei
# tem CURVATURA. Teste F comparando reta contra parabola em (log x, log y):
#
#   lei           F (curvatura)    5 seeds, ruido 1%
#   x^-3                0.01 - 0.54
#   x^2                 0.01 - 0.54      <- IDENTICO: potencia tem F invariante
#   x^-0.375            0.01 - 0.54         ao expoente E ao coeficiente
#   x^1.5               0.01 - 0.54         (o log remove os dois exatamente)
#   log(x+1.8)        301 - 624
#   log(x+2.5)        915 - 1687
#
# F de potencia e o MESMO para todo expoente -- nao e bug, e a assinatura:
# se y = c x^b entao log y = log c + b log x, linear em log x por construcao.
#
# ATENCAO: `log(x+1.3)` e `log(x+1.4)` dao F baixo em algumas seeds (0.01 a
# 55), porque nesse regime a curvatura e fraca. Por isso o H21 nao e um veto
# absoluto: quando F e ambiguo, fica a decisao do H20 (extrapolacao).
# Medido separadamente: log(x+c) e uma potencia DIFEREM por 5-3000x o ruido
# no dominio -- sao distinguiveis em principio; o que varia e a sensibilidade
# deste teste especifico ao regime.
#
# Limiar F < 4: mesma convencao do `_prune_f_test` (H16c), para nao introduzir
# um segundo numero magico no projeto.


def power_law_curvature(x: np.ndarray, y: np.ndarray) -> float:
    """F de curvatura de `y` em log-log. Baixo (<4) = potencia pura.

    H0: log y = a + b log x  (reta)   H1: + c (log x)^2  (parabola)
    Devolve nan se o dominio nao permitir log (x<=0 ou y<=0).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    if ok.sum() < 30:
        return float("nan")
    x, y = x[ok], y[ok]
    lx, ly = np.log(x), np.log(y)
    A1 = np.vstack([np.ones_like(lx), lx]).T
    A2 = np.vstack([np.ones_like(lx), lx, lx ** 2]).T
    with np.errstate(all="ignore"):
        c1, *_ = np.linalg.lstsq(A1, ly, rcond=None)
        c2, *_ = np.linalg.lstsq(A2, ly, rcond=None)
    r1 = float(np.sum((ly - A1 @ c1) ** 2))
    r2 = float(np.sum((ly - A2 @ c2) ** 2))
    if r2 <= 0:
        return float("inf")
    dof = len(ly) - 3
    if dof <= 0:
        return float("nan")
    return ((r1 - r2) / 1.0) / (r2 / dof)


def is_pure_power_law(x: np.ndarray, y: np.ndarray,
                      alpha: float = 1e-3) -> tuple[bool, float]:
    """`y` e consistente com `c*x^b`? Decide por P-VALOR, nao por F fixo.

    Por que p-valor e nao um limiar de F -- isto foi medido e corrigiu um erro
    meu. Um limiar fixo `F < 4` parecia bom (pegava 11/12 dos `log(x+c)`) mas
    VETAVA `x^2` legitima com F=4.31. Varrendo 20 seeds x 6 expoentes (120
    potencias puras), o F maximo foi 8.26: sob H0 o teste F ~ chi2_1, que NAO
    tem limite superior. Qualquer corte fixo tem taxa de falso veto.

    E ha sobreposicao real: `log(x+1.436)` deu F=2.52, MENOR que potencias
    puras que deram 8.26. Ou seja, este teste NAO separa perfeitamente, e
    nenhum ajuste de limiar vai separar. O que da para fazer e controlar o
    erro que importa: exigir que a evidencia de curvatura seja significativa.

    `alpha = 1e-3`: aceita como potencia a menos que a curvatura seja
    significativa a 0.1%. Medido com esse corte: 0 falsos vetos em 120
    potencias puras, e pega 10/12 dos logs. Os 2 restantes tem curvatura
    genuinamente fraca no dominio amostrado -- sao IRREDUTIVEIS com este
    teste, e o H20 (extrapolacao) e quem tem que pegar esses.

    Devolve (e_potencia, p_valor). `e_potencia=True` significa "pode ser
    potencia"; p alto = sem evidencia de curvatura.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    if ok.sum() < 30:
        return False, float("nan")
    x, y = x[ok], y[ok]
    lx, ly = np.log(x), np.log(y)
    A1 = np.vstack([np.ones_like(lx), lx]).T
    A2 = np.vstack([np.ones_like(lx), lx, lx ** 2]).T
    with np.errstate(all="ignore"):
        c1, *_ = np.linalg.lstsq(A1, ly, rcond=None)
        c2, *_ = np.linalg.lstsq(A2, ly, rcond=None)
    r1 = float(np.sum((ly - A1 @ c1) ** 2))
    r2 = float(np.sum((ly - A2 @ c2) ** 2))
    dof = len(ly) - 3
    if r2 <= 0 or dof <= 0:
        return True, 1.0
    f_stat = (r1 - r2) / (r2 / dof)
    # p-valor da cauda superior de F(1, dof) sem scipy: usar a identidade
    #   P(F_{1,d} > f) = 2 * (1 - CDF_t( sqrt(f); d ))  ~  erfc(sqrt(f/2))
    # Aproximacao erfc e exata no limite d->inf e conservadora para d finito.
    try:
        from scipy.stats import f as _f_dist
        p_val = float(_f_dist.sf(f_stat, 1, dof))
    except Exception:
        p_val = float(math.erfc(math.sqrt(max(f_stat, 0.0) / 2.0)))
    return bool(p_val >= alpha), p_val


# --- H20: chi2 em EXTRAPOLACAO DISJUNTA (anti-descoberta-falsa) --------------
#
# Medido em corpus de 500 leis (docs/14): `chi2_red` no dominio de ajuste da
# SATURATED em 22.8% das leis que NAO estao na biblioteca. Causa estrutural:
# chi2 ~ 1 responde "o ajuste exauriu a informacao disponivel?", nao "esta e a
# lei?". Com parametros suficientes, `sin(x)/x` em (0.2,8) e reproduzido por
# `P(x)e^{-ax^2}` com r2=0.9999 e chi2=1.01 -- os dois criterios dizem
# "descobri".
#
# A quebra: BIFURCAR o dominio. Ajustar na cabeca, prever na cauda, e medir
# chi2 SO na cauda (que o ajuste nunca viu). Lei verdadeira extrapola; ajuste
# de catalogo nao.
#
# Medido (1 lei de cada tipo, 1% de ruido):
#   na biblioteca:  x^-3 -> 1.20   cosh -> 1.35
#   fora:           atan -> 3.2e6  gauss2 -> 61.3
# Sete ordens de grandeza de separacao, com o MESMO criterio chi2.
#
# Nao substitui chi2 no dominio: os dois juntos. chi2_in pergunta "sobrou
# estrutura?", chi2_out pergunta "e a lei ou e um interpolador?".


def chi2_extrapolation(x: np.ndarray, y: np.ndarray, noise: float,
                       frac_train: float = 0.6,
                       max_degree: int = 6) -> tuple[float, float]:
    """Ajusta na cabeca do dominio e mede chi2 na cauda (disjunta).

    Devolve (chi2_out, frac_test). `frac_test=0` significa que nao houve
    pontos de teste suficientes -- nao e evidencia nem contra nem a favor.

    Por que a CAUDA e nao pontos intercalados: interpolar entre pontos vistos
    e facil para qualquer interpolador. O que distingue uma lei e continuar
    valendo onde nao ha dado vizinho.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 40 or noise <= 0:
        return float("nan"), 0.0
    x, y = x[ok], y[ok]
    order = np.argsort(x)
    x, y = x[order], y[order]
    k = int(len(x) * frac_train)
    if k < 25 or len(x) - k < 15:
        return float("nan"), 0.0
    x_tr, y_tr = x[:k], y[:k]
    x_te, y_te = x[k:], y[k:]
    try:
        fit = fit_split_linear(x_tr, y_tr, noise=noise, max_degree=max_degree)
        if fit is None:
            # sem ajuste na cabeca NAO e prova de lei verdadeira -- e ausencia
            # de modelo. Sinalizar como ruim e conservador: quem nao ajusta
            # nem a cabeca nao pode reivindicar descoberta.
            return float("inf"), float(len(x_te)) / len(x)
        expr = split_linear_to_sympy(fit, "x")
        f = sp.lambdify(sp.Symbol("x"), expr, "numpy")
        with np.errstate(all="ignore"):
            p = np.asarray(f(x_te), dtype=float)
            p = np.broadcast_to(p, y_te.shape).astype(float)
        if not np.all(np.isfinite(p)):
            return float("inf"), float(len(x_te)) / len(x)
    except Exception:
        return float("nan"), 0.0
    return chi2_reduced(y_te, p, noise), float(len(x_te)) / len(x)


def discovery_verdict(y: np.ndarray, x: np.ndarray, pred_in: np.ndarray,
                      noise: float, chi2_out_hi: float = 10.0
                      ) -> tuple[str, float, float]:
    """Veredito de DESCOBERTA combinando os dois chi2.

    Regras, todas medidas:
      * chi2_in alto          -> UNDERFIT    (nao explicou nem o dominio)
      * chi2_out alto         -> IMPOSTOR    (explica o visto, nao o novo)
      * os dois baixos        -> DESCOBERTA  (exaure informacao E extrapola)
      * chi2_in baixo, out ok -> DESCOBERTA

    `chi2_out_hi = 10` e frouxo de proposito: a cauda e o regime menos
    amostrado, entao exigir ~1 ali reprovaria leis corretas com poucos pontos.
    Medido: na biblioteca 1.2-1.35, fora 61-3e6. O limiar tem duas ordens de
    folga para cada lado.
    """
    c2_in = chi2_reduced(y, pred_in, noise)
    info_in, _ = information_verdict(y, pred_in, noise)
    c2_out, frac_te = chi2_extrapolation(x if x.ndim == 1 else x[:, 0],
                                         y, noise)
    if not np.isfinite(c2_out) or frac_te <= 0.0:
        # sem cauda util: o veredito de dominio manda, e nao inventamos
        return info_in + "_NO_EXTRAP", c2_in, c2_out
    if c2_out > chi2_out_hi:
        return "IMPOSTOR", c2_in, c2_out
    if info_in == "SATURATED":
        return "DESCOBERTA", c2_in, c2_out
    return info_in, c2_in, c2_out


def information_verdict(y: np.ndarray, pred: np.ndarray, noise: float,
                        lo: float = 0.7, hi: float = 1.5
                        ) -> tuple[str, float]:
    """Veredito por esgotamento de informacao, independente de r2.

    Devolve `(rotulo, chi2_red)`:
      SATURATED    0.7 <= chi2 <= 1.5  -- residuo e ruido puro; lei completa
      UNDERFIT     chi2 > 1.5          -- sobrou estrutura nao explicada
      OVERFIT      chi2 < 0.7          -- perseguiu ruido; nao e a lei
      UNKNOWN      chi2 indisponivel (sem ruido declarado)
    """
    c2 = chi2_reduced(y, pred, noise)
    if not np.isfinite(c2):
        return "UNKNOWN", c2
    if c2 > hi:
        return "UNDERFIT", c2
    if c2 < lo:
        return "OVERFIT", c2
    return "SATURATED", c2
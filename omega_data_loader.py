"""OMEGA — gerador de dados de benchmark.

Cada benchmark é uma lei física conhecida, amostrada em domínio fisicamente válido.
Sem isso, PySR "falha" por dados inválidos, não por incapacidade.

Regras (ver docs/02):
  * Schwarzschild: r > rs sempre. Amostrar abaixo de rs gera NaN (doc 02, erro silencioso).
  * LIGO: usar a forma CORRETA com chirp mass (doc 02, erro 4).
  * Oscilador: n deve ser FIXO. Tratar n como contínuo pede H_n de ordem não-inteira (doc 05 §5).
  * Casimir: d > 0.
  * Ising: usar N=1 e descobrir Z=2cosh(bJ); Z^N explode e vira ajuste numérico trivial.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from typing import Callable

import numpy as np
import sympy as sp

from omega_config import CONST, REL_TOL_BY_NOISE, RESULTS

# --- estrutura ----------------------------------------------------------------


@dataclass
class Dataset:
    """Um benchmark amostrado, pronto para regressão simbólica."""

    name: str
    feature_names: list[str]
    X: np.ndarray            # (n, d)
    y: np.ndarray            # (n,)
    truth_sympy: str         # expressão exata em sympy
    truth_latex: str
    units: list[str]         # unidade de cada feature
    target_unit: str
    domain_note: str
    noise: float = 0.0
    seed: int | None = None

    def split(self, frac: float = 0.2) -> tuple[np.ndarray, np.ndarray]:
        """Índices de treino/teste. Teste fica no extremo do domínio (extrapolação)."""
        n = len(self.y)
        k = int(n * (1.0 - frac))
        order = np.argsort(self.X[:, 0])
        return order[:k], order[k:]

    def to_json(self) -> dict:
        return {
            "name": self.name,
            "feature_names": self.feature_names,
            "truth_sympy": self.truth_sympy,
            "truth_latex": self.truth_latex,
            "units": self.units,
            "target_unit": self.target_unit,
            "domain_note": self.domain_note,
            "noise": self.noise,
            "n_points": int(len(self.y)),
        }


# --- benchmarks ---------------------------------------------------------------


def bench_schwarzschild(n: int = 400, noise: float = 0.0,
                        seed: int = 0, rs: float = 2.0) -> Dataset:
    """Dilatação temporal de Schwarzschild: f(r) = sqrt(1 - rs/r).

    Domínio: r ∈ (1.05 rs, 30 rs). Amostragem log-espaçada porque o sinal
    varia rápido perto do horizonte e é plano no infinito -- malha uniforme
    desperdiça pontos no regime trivial.
    """
    rng = np.random.default_rng(seed)
    r = np.exp(rng.uniform(np.log(1.05 * rs), np.log(30.0 * rs), n))
    y = np.sqrt(1.0 - rs / r)
    y = _add_noise(y, noise, rng, mode="relative")

    rs_sym = sp.Rational(rs).limit_denominator(1)
    expr = sp.sqrt(1 - sp.Integer(int(rs)) / sp.Symbol("r"))
    return Dataset(
        name="schwarzschild",
        feature_names=["r"],
        X=r[:, None],
        y=y,
        truth_sympy=str(expr),
        truth_latex=sp.latex(expr),
        units=["m"],
        target_unit="1",
        domain_note=f"r > rs = {rs} (unidades arbitrárias). Abaixo do horizonte a raiz é imaginária.",
        noise=noise,
        seed=seed,
    )


def bench_ligo(n: int = 400, noise: float = 0.0, seed: int = 0,
               m1: float = 36.0, m2: float = 29.0) -> Dataset:
    """Frequência de onda gravitacional no inspiral (quadrupolo dominante).

    f_GW(t) = (1/pi) (5/256)^(3/8) (G M_chirp / c^3)^(-5/8) t_c^(-3/8)

    Forma do doc 02 (corrigida). O prompt original usava massa total e expoente
    de G/c^3 errado, o que tornava o benchmark impossível de recuperar.
    """
    rng = np.random.default_rng(seed)
    chirp = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2      # massas solares
    t_c = np.exp(rng.uniform(np.log(0.01), np.log(10.0), n))   # segundos

    # unidades geometrizadas: G M/c^3 tem dimensão de tempo
    GM_c3 = (CONST.G * chirp * CONST.M_sun) / CONST.c ** 3
    pref = (1.0 / np.pi) * (5.0 / 256.0) ** (3.0 / 8.0)
    y = pref * GM_c3 ** (-5.0 / 8.0) * t_c ** (-3.0 / 8.0)
    y = _add_noise(y, noise, rng, mode="relative")

    t = sp.Symbol("t_c")
    expr = pref * GM_c3 ** (-sp.Rational(5, 8)) * t ** (-sp.Rational(3, 8))
    return Dataset(
        name="ligo_inspiral",
        feature_names=["t_c"],
        X=t_c[:, None],
        y=y,
        truth_sympy=str(expr),
        truth_latex=sp.latex(expr),
        units=["s"],
        target_unit="Hz",
        domain_note=(
            f"t_c em (0.01, 10) s, chirp mass = {chirp:.3f} M_sun. "
            "Expoente -3/8 em t_c. Regime de inspiral apenas."
        ),
        noise=noise,
        seed=seed,
    )


def bench_casimir(n: int = 300, noise: float = 0.0, seed: int = 0) -> Dataset:
    """Energia de Casimir por área: E/A = -pi^2 hbar c / (720 d^3).

    O conteúdo físico recuperável é o expoente -3 e o sinal negativo.
    A constante pi^2/720 fica absorvida no coeficiente ajustado.
    """
    rng = np.random.default_rng(seed)
    d = np.exp(rng.uniform(np.log(1e-9), np.log(1e-6), n))    # metros
    coeff = -(np.pi ** 2) * CONST.hbar * CONST.c / 720.0
    y = coeff / d ** 3
    # mode="relative" OBRIGATÓRIO aqui. Medido com mode="scale" e ruído 1%:
    # 109 dos 300 pontos trocavam de sinal. Causa: y varia por 3 ordens de
    # grandeza em d^-3, então std(y) é dominado pelos maiores |y| e o sigma
    # resultante é enorme comparado aos menores |y|. A energia de Casimir é
    # negativa em TODO o domínio; um alvo positivo é fisicamente impossível.
    y = _add_noise(y, noise, rng, mode="relative")

    dd = sp.Symbol("d")
    expr = coeff / dd ** 3
    return Dataset(
        name="casimir",
        feature_names=["d"],
        X=d[:, None],
        y=y,
        truth_sympy=str(expr),
        truth_latex=sp.latex(sp.simplify(expr)),
        units=["m"],
        target_unit="J/m^2",
        domain_note="d em (1nm, 1um). Fora desse regime o modelo de placa ideal não vale.",
        noise=noise,
        seed=seed,
    )


def bench_ising(n: int = 300, noise: float = 0.0, seed: int = 0) -> Dataset:
    """Função de partição de Ising 1D com N=1: Z = 2 cosh(beta J).

    N fica FIXO em 1 por decisão de projeto (doc 05 §4): com N livre, Z^N vira
    um ajuste numérico trivial e a estrutura física (o cosh) se perde.
    """
    rng = np.random.default_rng(seed)
    beta = np.exp(rng.uniform(np.log(0.05), np.log(5.0), n))
    J = 1.0
    y = 2.0 * np.cosh(beta * J)
    y = _add_noise(y, noise, rng, mode="relative")

    b = sp.Symbol("beta")
    expr = 2 * sp.cosh(b * sp.Integer(1))
    return Dataset(
        name="ising_1d_Z",
        feature_names=["beta"],
        X=beta[:, None],
        y=y,
        truth_sympy=str(expr),
        truth_latex=sp.latex(expr),
        units=["1/J"],
        target_unit="1",
        domain_note="N=1 fixo, J=1. beta em (0.05, 5).",
        noise=noise,
        seed=seed,
    )


def bench_oscillator(n: int = 300, noise: float = 0.0, seed: int = 0,
                     level: int = 2) -> Dataset:
    """Densidade de probabilidade do oscilador harmônico quântico, nível n fixo.

    |psi_n(x)|^2 = (alpha/sqrt(pi)) / (2^n n!) H_n(alpha x)^2 exp(-alpha^2 x^2)

    n é FIXO por decisão de projeto (doc 05 §5): H_n(x) não existe para n
    não-inteiro, então tratar n como feature contínua é um benchmark mal-posto.
    """
    rng = np.random.default_rng(seed)
    alpha = 1.0
    x = rng.uniform(-4.0, 4.0, n)
    Hn = _hermite_poly(level)
    norm = alpha / np.sqrt(np.pi) / (2 ** level * float(np.math.factorial(level)) if hasattr(np, "math") else 1.0)
    import math
    norm = alpha / np.sqrt(np.pi) / (2 ** level * math.factorial(level))
    y = norm * Hn(alpha * x) ** 2 * np.exp(-(alpha * x) ** 2)
    y = _add_noise(y, noise, rng, mode="relative")

    xs = sp.Symbol("x")
    expr = norm * sp.hermite(level, alpha * xs) ** 2 * sp.exp(-(alpha * xs) ** 2)
    return Dataset(
        name=f"qho_n{level}",
        feature_names=["x"],
        X=x[:, None],
        y=y,
        truth_sympy=str(expr),
        truth_latex=sp.latex(expr),
        units=["1"],
        target_unit="1",
        domain_note=f"n={level} fixo, alpha=1. x em (-4, 4).",
        noise=noise,
        seed=seed,
    )


# --- utilidades ---------------------------------------------------------------


def _hermite_poly(n: int) -> Callable[[np.ndarray], np.ndarray]:
    """Polinômio de Hermite físicos H_n via recorrência. Sem scipy.special."""
    def H(x: np.ndarray) -> np.ndarray:
        if n == 0:
            return np.ones_like(x)
        if n == 1:
            return 2.0 * x
        h0, h1 = np.ones_like(x), 2.0 * x
        for k in range(1, n):
            h0, h1 = h1, 2.0 * x * h1 - 2.0 * k * h0
        return h1
    return H


def _add_noise(y: np.ndarray, level: float, rng: np.random.Generator,
               mode: str = "scale") -> np.ndarray:
    """Ruído gaussiano controlado.

    mode="scale": sigma = level * std(y). Padrão em benchmarks de SR.
        Problema: para grandezas intrinsecamente positivas, cria alvos negativos
        fisicamente impossíveis (densidade de probabilidade < 0).
    mode="relative": sigma = level * |y| ponto a ponto. Preserva o sinal e a
        ordem de grandeza; é o que usamos para densidades e energias positivas.

    Não aplicamos clip: truncar em zero enviesa a média e o PySR ajusta o viés.
    """
    if level <= 0.0:
        return y.copy()
    if mode == "relative":
        return y + rng.normal(0.0, 1.0, size=y.shape) * level * np.abs(y)
    return y + rng.normal(0.0, level * np.std(y), size=y.shape)


_SYMPY_LOCALS = {
    "cosh": sp.cosh, "sinh": sp.sinh, "exp": sp.exp, "sqrt": sp.sqrt,
    "sin": sp.sin, "cos": sp.cos, "log": sp.log, "pi": sp.pi,
}


def sympify_truth(s: str, symbols: list[str] | None = None) -> sp.Expr:
    """sympify com namespace explícito de funções e símbolos.

    Dois motivos, ambos medidos:

    1. `sp.sympify("2*cosh(beta)")` não conhece `cosh` e o trata como símbolo.
    2. Bug do SymPy 1.14.0: se o ARGUMENTO de uma função especial é um `Function`
       auto-criado (em vez de um `Symbol` declarado), `cosh` cai em
       `_imaginary_unit_as_coefficient` -> `Expr.as_coefficient() missing 1
       required positional argument`. Declarar os símbolos evita o caminho.
    """
    local = dict(_SYMPY_LOCALS)
    for name in (symbols or []):
        local[name] = sp.Symbol(name)
    return sp.sympify(s, locals=local)  # type: ignore[arg-type]


# --- registro e exportação ----------------------------------------------------

BENCHMARKS: dict[str, Callable[..., Dataset]] = {
    "schwarzschild": bench_schwarzschild,
    "ligo_inspiral": bench_ligo,
    "casimir": bench_casimir,
    "ising_1d_Z": bench_ising,
    "qho_n2": bench_oscillator,
}


def build_all(noises: tuple[float, ...] = (0.0, 0.01, 0.05, 0.10),
              seed: int = 0) -> list[Dataset]:
    """Todos os benchmarks em todos os níveis de ruído."""
    out: list[Dataset] = []
    for name, fn in BENCHMARKS.items():
        for lvl in noises:
            out.append(fn(noise=lvl, seed=seed))
    return out


def check_domain(ds: Dataset) -> dict:
    """Verificação dimensional e de domínio, executada antes da regressão.

    Não é decorativa: se o domínio estiver errado, PySR recebe NaN ou um
    alvo que não é a lei física, e o resultado é um falso negativo.
    """
    report: dict = {"name": ds.name, "noise": ds.noise, "issues": []}
    if not np.all(np.isfinite(ds.X)):
        report["issues"].append("X contém NaN/Inf")
    if not np.all(np.isfinite(ds.y)):
        report["issues"].append("y contém NaN/Inf")
    if len(ds.units) != ds.X.shape[1]:
        report["issues"].append("número de unidades != número de features")

    # checagem simbolica: avaliar a verdade nos pontos amostrados e comparar
    try:
        expr = sympify_truth(ds.truth_sympy, ds.feature_names)
        syms = [sp.Symbol(n) for n in ds.feature_names]
        if len(syms) == 1:
            f = sp.lambdify(syms[0], expr, "numpy")
            pred = np.asarray(f(ds.X[:, 0]), dtype=float)
            pred = np.broadcast_to(pred, ds.y.shape)
            if ds.noise == 0.0:
                rel = np.max(np.abs(pred - ds.y) / np.maximum(np.abs(ds.y), 1e-300))
                report["truth_roundtrip_rel_err"] = float(rel)
                if rel > 1e-8:
                    report["issues"].append(f"y nao bate com truth_sympy (rel={rel:.2e})")
    except Exception as exc:                      # pragma: no cover
        report["issues"].append(f"falha ao validar truth_sympy: {exc}")

    report["ok"] = not report["issues"]
    return report


def main() -> None:
    from omega_config import ensure_dirs
    ensure_dirs()

    reports = []
    for ds in build_all():
        rep = check_domain(ds)
        reports.append(rep)
        status = "OK " if rep["ok"] else "FAIL"
        print(f"[{status}] {ds.name:16s} noise={ds.noise:.2f} "
              f"n={len(ds.y):4d} y=[{ds.y.min():.3e}, {ds.y.max():.3e}]")
        for iss in rep["issues"]:
            print(f"        ! {iss}")

    (RESULTS / "domains.json").write_text(json.dumps(reports, indent=2))
    n_bad = sum(1 for r in reports if not r["ok"])
    print(f"\n{len(reports)} datasets, {n_bad} com problema.")
    if n_bad:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
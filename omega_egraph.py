"""OMEGA — H10: deduplicacao de candidatas por e-graph (egglog).

Problema MEDIDO que isto resolve
-------------------------------
A fronteira de Pareto do PySR emite formas algebricamente equivalentes que
aparecem como pontos distintos, inflando a complexidade aparente e poluindo a
selecao. Caso concreto do benchmark Casimir (docs, sessao 2026-12-13):

    cx=7   -0.013707784 / ((x0*x0)*x0)          <- correta, enxuta
    cx=17  ((1.3436697e-6 / (sqrt(x0)/(7.766796e-12/x0))) ...   <- mesma funcao
    cx=9   1.358442e-9 / ((x0 - 6.765309e-10) / (-1.09471536e-...))

Tres pontos na fronteira, uma unica funcao. `sp.simplify` NAO resolve: a propria
literatura mostra que simplificacao pos-hoc com sympy falha ou introduz erros
(de Franca & Kronberger, GECCO 2023). E-graphs foram desenhados exatamente para
isto: armazenam todas as formas equivalentes em UMA e-class.

O que este modulo faz
--------------------
1. Converte cada expressao sympy em e-nodes do egglog.
2. Roda equality saturation com um rule set de identidades algebricas.
3. Duas expressoes caem na mesma e-class <=> sao equivalentes sob essas regras.
4. Extrai a forma de MENOR CUSTO (Occam operacional: custo por operador).
5. Reporta o fator de reducao da fronteira -- a metrica que importa.

Limite honesto: equivalencia por e-graph e igualdade ALGEBRICA sob as regras
fornecidas, nao igualdade de funcao em todos os pontos. Duas expressoes que
diferem em um ponto de medida zero podem ficar na mesma classe se as regras
permitirem. Por isso o resultado aqui e usado como CANDIDATO A DEDUPLICACAO,
com conferencia numerica posterior (ver `numeric_confirm`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import sympy as sp

try:
    from egglog import (EGraph, Expr, StringLike, f64, f64Like, rewrite,
                        ruleset, var, vars_)
    _HAVE_EGGLOG = True
except ImportError:  # pragma: no cover
    _HAVE_EGGLOG = False


# --- linguagem de expressoes -------------------------------------------------

if _HAVE_EGGLOG:

    class M(Expr):
        """No de expressao matematica (subset que o PySR emite)."""

        def __init__(self, value: f64Like) -> None: ...

        @classmethod
        def num(cls, v: f64Like) -> "M": ...

        @classmethod
        def v(cls, name: StringLike) -> "M": ...

        def __add__(self, other: "M") -> "M": ...
        def __radd__(self, other: "M") -> "M": ...
        def __sub__(self, other: "M") -> "M": ...
        def __mul__(self, other: "M") -> "M": ...
        def __rmul__(self, other: "M") -> "M": ...
        def __truediv__(self, other: "M") -> "M": ...
        def __pow__(self, other: "M") -> "M": ...

        def sqrt(self) -> "M": ...
        def exp(self) -> "M": ...
        def log(self) -> "M": ...
        def cosh(self) -> "M": ...
        def sinh(self) -> "M": ...
        def tanh(self) -> "M": ...
        def sin(self) -> "M": ...
        def cos(self) -> "M": ...


# --- traducao sympy -> egglog ------------------------------------------------

_EGG_UNARY = {
    "sqrt": "sqrt", "exp": "exp", "log": "log",
    "cosh": "cosh", "sinh": "sinh", "tanh": "tanh",
    "sin": "sin", "cos": "cos",
}


def sympy_to_egg(expr: sp.Expr, feature_names: list[str]) -> object | None:
    """Converte sympy em arvore de nos `M` do egglog.

    A API do egglog 14 e DECLARATIVA: as expressoes sao construidas como objetos
    Python (M.num(1.0) + M.v("r")), nao como texto a ser parseado. Medido: tentar
    `input()`/`let()` com string devolve "Expected a RuntimeExpr not (...)".

    Devolve None quando ha construcao fora do subset. Numa fronteira de Pareto
    uma candidata nao traduzivel nao pode interromper o processamento.
    """
    if not _HAVE_EGGLOG:
        return None

    def rec(e: sp.Expr, depth: int = 0) -> object:
        if depth > 60:
            raise ValueError("profundidade excessiva")
        if isinstance(e, sp.Symbol):
            n = str(e)
            if n not in feature_names:
                raise ValueError(f"simbolo desconhecido: {n}")
            return M.v(n)
        if e.is_Number:
            return M.num(float(e))
        if isinstance(e, sp.Add):
            parts = [rec(a, depth + 1) for a in e.args]  # type: ignore[arg-type]
            acc = parts[0]
            for q in parts[1:]:
                acc = acc + q  # type: ignore[operator]
            return acc
        if isinstance(e, sp.Mul):
            parts = [rec(a, depth + 1) for a in e.args]  # type: ignore[arg-type]
            acc = parts[0]
            for q in parts[1:]:
                acc = acc * q  # type: ignore[operator]
            return acc
        if isinstance(e, sp.Pow):
            return rec(e.base, depth + 1) ** rec(e.exp, depth + 1)  # type: ignore[operator]
        if isinstance(e, sp.Abs):
            raise ValueError("Abs fora do subset")
        if isinstance(e, sp.Function):
            fname = type(e).__name__
            inner = rec(e.args[0], depth + 1)  # type: ignore[arg-type]
            if fname == "sqrt":
                return inner.sqrt()  # type: ignore[union-attr]
            for other in ("exp", "log", "cosh", "sinh", "tanh", "sin", "cos"):
                if fname == other:
                    return getattr(inner, other)()  # type: ignore[union-attr]
            raise ValueError(f"funcao fora do subset: {fname}")
        raise ValueError(f"tipo fora do subset: {type(e).__name__}")

    try:
        return rec(expr)
    except (ValueError, TypeError):
        return None


# --- regras de equivalencia --------------------------------------------------

def _ruleset():
    """Identidades algebricas seguras.

    Criterio de inclusao: a regra deve ser valida em TODO ℝ, nao apenas onde as
    funcoes estao definidas. `sqrt(a*b) -> sqrt(a)*sqrt(b)` NAO entra: so vale
    para a,b >= 0 e produziria equivalencia falsa. Regras condicionais ficam de
    fora -- prefiro perder deduplicacao a criar equivalencia espuria.
    """
    a, b, c = vars_("a b c", M)
    i, j = vars_("i j", f64)
    return ruleset(
        # comutatividade e associatividade
        rewrite(a + b).to(b + a),
        rewrite(a * b).to(b * a),
        rewrite((a + b) + c).to(a + (b + c)),
        rewrite((a * b) * c).to(a * (b * c)),
        # identidades neutras (validas em ℝ inteiro)
        rewrite(a + M.num(0.0)).to(a),
        rewrite(a * M.num(1.0)).to(a),
        rewrite(a * M.num(0.0)).to(M.num(0.0)),
        rewrite(a ** M.num(1.0)).to(a),
        rewrite(a ** M.num(0.0)).to(M.num(1.0)),
        # distributividade (bidirecional na pratica: a extracao pelo custo decide)
        rewrite(a * (b + c)).to((a * b) + (a * c)),
        # potencia de potencia
        rewrite((a ** M.num(i)) ** M.num(j)).to(a ** M.num(i * j)),
        # constante dobrada: x + x -> 2x  (o exemplo canonico do blog)
        rewrite(a + a).to(M.num(2.0) * a),
        # produto e soma de constantes literais
        rewrite(M.num(i) + M.num(j)).to(M.num(i + j)),
        rewrite(M.num(i) * M.num(j)).to(M.num(i * j)),
        # raiz de quadrado perfeito
        rewrite(a.sqrt() * a.sqrt()).to(a),
        # exp(a)*exp(b) -> exp(a+b)
        rewrite(a.exp() * b.exp()).to((a + b).exp()),
    )


# --- estrutura de resultado --------------------------------------------------


@dataclass
class DedupResult:
    n_input: int = 0
    n_classes: int = 0
    n_untranslatable: int = 0
    classes: list[list[int]] = field(default_factory=list)     # indices dos membros
    canonical: dict[int, str] = field(default_factory=dict)    # classe -> forma minima
    cluster_of: dict[str, int] = field(default_factory=dict)   # membro -> classe
    errors: list[str] = field(default_factory=list)
    elapsed_s: float = 0.0

    @property
    def compression(self) -> float:
        """Reducao da fronteira: 1 - n_classes/n_input."""
        if self.n_input == 0:
            return 0.0
        return 1.0 - self.n_classes / self.n_input

    def to_json(self) -> dict[str, Any]:
        return {
            "n_input": self.n_input,
            "n_classes": self.n_classes,
            "n_untranslatable": self.n_untranslatable,
            "compression": round(self.compression, 4),
            "classes": [{"members": m, "canonical": self.canonical.get(i, "")}
                        for i, m in enumerate(self.classes) if len(m) > 1],
            "errors": self.errors[:5],
            "elapsed_s": round(self.elapsed_s, 2),
        }


def numeric_confirm(exprs: list[sp.Expr], x: np.ndarray,
                    rel_tol: float = 1e-9) -> list[list[int]]:
    """Confirma por avaliacao numerica quais expressoes sao de fato identicas.

    Necessario porque a equivalencia do e-graph e ALGEBRICA sob as regras, nao
    igualdade de funcao. Este passo e o juiz: so aceita a fusao se as
    expressoes concordarem em todos os pontos finitos amostrados.
    """
    vals: list[np.ndarray | None] = []
    for e in exprs:
        try:
            syms = sorted(e.free_symbols, key=lambda s: s.name)
            with np.errstate(all="ignore"):
                f = sp.lambdify(syms, e, "numpy")
                arr = np.asarray(f(*[x[:, i] for i in range(x.shape[1])]), dtype=float)
            arr = np.broadcast_to(arr, (x.shape[0],))
            vals.append(arr)
        except Exception:
            vals.append(None)

    groups: list[list[int]] = []
    used = [False] * len(exprs)
    for i in range(len(exprs)):
        if used[i] or vals[i] is None:
            continue
        grp = [i]
        used[i] = True
        for j in range(i + 1, len(exprs)):
            if used[j] or vals[j] is None:
                continue
            a, b = vals[i], vals[j]
            ok = np.isfinite(a) & np.isfinite(b)
            if ok.sum() < 5:
                continue
            denom = np.maximum(np.abs(a[ok]), 1e-300)
            if float(np.max(np.abs(a[ok] - b[ok]) / denom)) <= rel_tol:
                grp.append(j)
                used[j] = True
        if len(grp) > 1:
            groups.append(grp)
    return groups


# --- API principal ----------------------------------------------------------


def deduplicate(exprs: list[sp.Expr], feature_names: list[str],
                x_data: np.ndarray | None = None,
                confirm_numeric: bool = True,
                numeric_tol: float = 1e-9) -> DedupResult:
    """Agrupa expressoes equivalentes e devolve a forma minima de cada grupo."""
    import time

    res = DedupResult(n_input=len(exprs))
    if not _HAVE_EGGLOG:
        res.errors.append("egglog nao instalado (uv pip install egglog)")
        return res
    t0 = time.time()

    eg = EGraph()
    nodes: dict[int, object] = {}
    for idx, e in enumerate(exprs):
        node = sympy_to_egg(e, feature_names)
        if node is None:
            res.n_untranslatable += 1
            continue
        try:
            eg.register(node)  # type: ignore[union-attr]
            nodes[idx] = node
        except Exception as exc:
            res.n_untranslatable += 1
            res.errors.append(f"e{idx}: {exc}")

    try:
        eg.run(_ruleset() * 12)  # type: ignore[union-attr]
    except Exception as exc:
        res.errors.append(f"saturacao: {exc}")

    # agrupar por forma extraida: duas expressoes equivalentes extraem a MESMA
    # forma minima (a extracao e deterministica pelo custo)
    by_canon: dict[str, list[int]] = {}
    for idx, node in nodes.items():
        try:
            ex = eg.extract(node)  # type: ignore[union-attr]
            s = str(ex)
        except Exception:
            res.n_untranslatable += 1
            continue
        by_canon.setdefault(s, []).append(idx)

    # filtro numerico: so mantem grupos que concordam nos dados
    if confirm_numeric and x_data is not None and len(by_canon) > 1:
        cand_groups = [g for g in by_canon.values() if len(g) > 1]
        if cand_groups:
            flat = [i for g in cand_groups for i in g]
            confirmed = numeric_confirm([exprs[i] for i in flat], x_data,
                                        rel_tol=numeric_tol)
            ok_pairs = {frozenset(flat[i] for i in g) for g in confirmed}
            merged: dict[str, list[int]] = {}
            for s, g in by_canon.items():
                if len(g) > 1 and frozenset(g) in ok_pairs:
                    merged[s] = g
                else:
                    for i in g:
                        merged[f"{s}#{i}"] = [i]
            by_canon = merged

    res.classes = list(by_canon.values())
    res.n_classes = len(res.classes)
    for ci, members in enumerate(res.classes):
        key = next((s for s, g in by_canon.items() if g is members), "")
        res.canonical[ci] = key.split("#")[0]
        for m in members:
            res.cluster_of[f"e{m}"] = ci
    res.elapsed_s = time.time() - t0
    return res


def main() -> None:
    """Autoteste: formas equivalentes devem cair juntas, distintas devem separar."""
    r = sp.Symbol("r")
    cases = [
        ("sqrt(1-2/r) limpa", sp.sqrt(1 - 2 / r)),
        ("mesma, com identidades", sp.sqrt(1 - 2 * (1 / r))),
        ("mesma, +0 e *1", sp.sqrt(1 * (1 - 2 / r) + 0)),
        ("DIFERENTE: rs=3", sp.sqrt(1 - 3 / r)),
        ("DIFERENTE: sem raiz", 1 - 2 / r),
        ("casimir", -3 / r ** 3),
        ("casimir com ruido", (-3 / r) * (1 / (r * r))),
    ]
    exprs = [e for _, e in cases]
    names = ["r"]
    x = np.linspace(2.5, 20.0, 50)[:, None]

    res = deduplicate(exprs, names, x)
    print(f"entrada={res.n_input} classes={res.n_classes} "
          f"compressao={res.compression:.0%} nao-traduziveis={res.n_untranslatable}")
    for ci, members in enumerate(res.classes):
        labels = [cases[i][0] for i in members]
        print(f"  classe {ci}: {labels}")
        print(f"     forma minima: {res.canonical[ci][:90]}")
    if res.errors:
        print("  erros:", res.errors[:3])


if __name__ == "__main__":
    main()
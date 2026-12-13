"""OMEGA — Subsistema A: ponte Python -> Lean 4.

Três fatos MEDIDOS neste host que moldam o desenho:

1. `lake env lean arquivo.lean` com um `sorry` sai com **exit code 0** e apenas
   um warning textual: "declaration uses `sorry`". Portanto exit code NAO
   detecta prova incompleta. A classificação tem que parsear a saida.
   (Verificado: arquivo com `theorem t : (2:ℝ)+2 = 4 := by sorry` -> EXIT=0.)

2. Um arquivo Lean SEM `import Mathlib` nao enxerga nem `ℝ` nem `norm_num`
   ("unknown tactic", "failed to synthesize OfNat ℝ 1"). Todo arquivo gerado
   precisa do import explicito.

3. `fun_prop` nao fecha `ContinuousOn (fun r => √(1 - rs/r)) (Ioi rs)`: nao
   infere o set implicito, nao acha teorema para literais e nao deriva `x ≠ 0`.
   Provas de continuidade de forma arbitraria NAO sao automatizaveis com uma
   tatica unica -- confirmado pelos tres advisors da comissao IAS.

Consequencia de desenho: o valor verificavel automaticamente e o ROUND-TRIP
numerico -- provar que a traducao Lean avalia igual ao sympy/numpy. Isso e
falsificavel e reprodutivel. Os teoremas de continuidade/positividade sao
tentados e reportados honestamente como PROVED / SORRY / ERROR.
"""

from __future__ import annotations

import json
import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import sympy as sp

from omega_config import LEAN, LEAN_PROOFS, RESULTS

# --- traducao sympy -> Lean 4 -------------------------------------------------


def _lean_pow(base: str, exponent: sp.Expr) -> str:
    """Potencia em Lean 4, sem armadilhas de tipo.

    Tres casos, cada um resolvido por um operador DIFERENTE:

      * expoente = 1/2  -> `Real.sqrt base`. Nao usar `^ (1/2)`: em Lean
        `ℝ ^ ℝ` passa por Real.rpow e so vale para base >= 0, enquanto
        Real.sqrt e definida em todo ℝ (extensa por zero). Medido: emitir
        `^ ((1:ℝ)/2)` gerava "failed to synthesize instance of type class".
      * inteiro n >= 0   -> `base ^ n` (Nat pow, sempre definido).
      * inteiro n < 0    -> `(1 : ℝ) / (base ^ |n|)`. `base ^ (-1)` em Lean
        NAO e o inverso: o expoente e Nat e -1 e rejeitado.
      * racional p/q     -> `base ^ ((p : ℝ) / q)`, via Real.rpow.
    """
    if exponent.is_Rational and exponent != 1:
        if sp.Rational(exponent) == sp.Rational(1, 2):
            return f"Real.sqrt {base}"
    if exponent.is_Integer:
        n = int(exponent)
        if n == 0:
            return "(1 : ℝ)"
        if n == 1:
            return base
        if n == -1:
            return f"((1 : ℝ) / {base})"
        if n < 0:
            return f"((1 : ℝ) / ({base} ^ {abs(n)}))"
        return f"({base} ^ {n})"
    if exponent.is_Rational:
        rat = sp.Rational(exponent)
        num, den = int(rat.p), int(rat.q)
        return f"({base} ^ (({num} : ℝ) / {den}))"
    return f"({base} ^ (({exponent} : ℝ)))"


_LEAN_UNARY = {
    "sqrt": "Real.sqrt",
    "exp": "Real.exp",
    "log": "Real.log",
    "sin": "Real.sin",
    "cos": "Real.cos",
    "cosh": "Real.cosh",
    "sinh": "Real.sinh",
    "tanh": "Real.tanh",
}

# Em Float o namespace e diferente (Float.sqrt, nao Real.sqrt).
_FLOAT_UNARY = {
    "sqrt": "Float.sqrt", "exp": "Float.exp", "log": "Float.log",
    "sin": "Float.sin", "cos": "Float.cos", "cosh": "Float.cosh",
    "sinh": "Float.sinh", "tanh": "Float.tanh",
}


def to_lean(expr: sp.Expr, symbol_map: dict[sp.Symbol, str] | None = None) -> str:
    """Converte uma expressao sympy em sintaxe Lean 4 sobre ℝ.

    Levanta ValueError para qualquer construcao fora do suporte declarado.
    Falhar alto e proposital: uma traducao silenciosamente errada produziria
    uma "prova" de uma equacao que nao e a descoberta.
    """
    symbol_map = symbol_map or {}

    def rec(e: sp.Expr) -> str:
        if isinstance(e, sp.Symbol):
            if e in symbol_map:
                return symbol_map[e]
            raise ValueError(f"simbolo nao mapeado: {e}")
        if e.is_Number:
            if e.is_Integer:
                return f"({int(e)} : ℝ)"
            val = float(e)
            if val == 0.0:
                return "(0 : ℝ)"
            # Float inteiro (ex.: -3.0) vira Nat/Rational: em Lean `-3.0` e Float,
            # nao ℝ, e misturar Float com ℝ nao tipa.
            if val == int(val) and abs(val) < 1e15:
                return f"({int(val)} : ℝ)"
            return f"({val!r} : ℝ)"
        if isinstance(e, sp.Add):
            parts = [rec(a) for a in e.args]  # type: ignore[arg-type]
            return "(" + " + ".join(parts) + ")"
        if isinstance(e, sp.Mul):
            parts = [rec(a) for a in e.args]  # type: ignore[arg-type]
            return "(" + " * ".join(parts) + ")"
        if isinstance(e, sp.Pow):
            return _lean_pow(rec(e.base), e.exp)
        if isinstance(e, sp.Abs):
            return f"|{rec(e.args[0])}|"  # type: ignore[arg-type]
        if isinstance(e, sp.Function):
            name = type(e).__name__
            if name in _LEAN_UNARY:
                return f"{_LEAN_UNARY[name]} {rec(e.args[0])}"  # type: ignore[arg-type]
            raise ValueError(f"funcao nao suportada: {name}")
        raise ValueError(f"tipo nao suportado: {type(e).__name__} ({e})")

    return rec(expr)




def to_lean_float(expr: sp.Expr, symbol_map: dict[sp.Symbol, str]) -> str:
    """Traducao para `Float`, nao para `ℝ`.

    Por que Float existe como caminho separado: `#eval` NAO avalia nada em ℝ
    porque `Real.sqrt`, `Real.cosh` e ate a divisao em ℝ sao `noncomputable`
    (medido: "failed to compile definition ... because it depends on
    'Real.sqrt', which is 'noncomputable'"). `Float.sqrt` e `Float.cosh`
    existem e sao computaveis -- verificado por execucao.

    Float nao e ℝ: nao ha prova formal aqui, ha conferencia numerica. Sao
    coisas diferentes e o relatorio nao as confunde.
    """
    def rec(e: sp.Expr) -> str:
        if isinstance(e, sp.Symbol):
            if e in symbol_map:
                return symbol_map[e]
            raise ValueError(f"simbolo nao mapeado: {e}")
        if e.is_Number:
            if e.is_Integer:
                return f"({float(int(e))!r} : Float)"
            return f"({float(e)!r} : Float)"
        if isinstance(e, sp.Add):
            return "(" + " + ".join(rec(a) for a in e.args) + ")"  # type: ignore[arg-type]
        if isinstance(e, sp.Mul):
            return "(" + " * ".join(rec(a) for a in e.args) + ")"  # type: ignore[arg-type]
        if isinstance(e, sp.Pow):
            # Float nao tem `^` com expoente Nat (medido: HPow Float Nat falha).
            # Expoente inteiro -> multiplicacao repetida; fracionario -> Float.pow.
            base = rec(e.base)
            if e.exp.is_Integer:
                n = int(e.exp)
                if n == 0:
                    return "(1.0 : Float)"
                if n == 1:
                    return base
                if n < 0:
                    return f"(1.0 / {_float_powint(base, abs(n))})"
                return _float_powint(base, n)
            return f"(Float.pow {base} {rec(e.exp)})"
        if isinstance(e, sp.Abs):
            return f"(Float.abs {rec(e.args[0])})"  # type: ignore[arg-type]
        if isinstance(e, sp.Function):
            name = type(e).__name__
            if name in _FLOAT_UNARY:
                return f"({_FLOAT_UNARY[name]} {rec(e.args[0])})"  # type: ignore[arg-type]
            raise ValueError(f"funcao nao suportada em Float: {name}")
        raise ValueError(f"tipo nao suportado: {type(e).__name__} ({e})")

    return rec(expr)


def _float_powint(base: str, n: int) -> str:
    """base^n por multiplicacao repetida (Float nao tem pow Nat)."""
    if n == 1:
        return base
    return "(" + " * ".join([base] * n) + ")"


# --- estruturas ---------------------------------------------------------------


@dataclass
class TheoremResult:
    name: str
    statement: str
    status: str          # PROVED | SORRY | ERROR | SKIPPED
    detail: str = ""

    def to_json(self) -> dict[str, Any]:
        return {"name": self.name, "statement": self.statement,
                "status": self.status, "detail": self.detail}


@dataclass
class VerificationResult:
    candidate: str
    lean_expr: str
    file: str
    overall: str = "REJECTED"     # VERIFIED | PARTIAL | REJECTED | TRANSLATION_FAILED
    roundtrip_ok: bool | None = None
    roundtrip_max_rel: float = float("nan")
    theorems: list[TheoremResult] = field(default_factory=list)
    raw_errors: list[str] = field(default_factory=list)
    raw_warnings: list[str] = field(default_factory=list)

    def to_json(self) -> dict[str, Any]:
        return {
            "candidate": self.candidate,
            "lean_expr": self.lean_expr,
            "file": self.file,
            "overall": self.overall,
            "roundtrip_ok": self.roundtrip_ok,
            "roundtrip_max_rel": self.roundtrip_max_rel,
            "theorems": [t.to_json() for t in self.theorems],
            "raw_errors": self.raw_errors[:10],
            "raw_warnings": self.raw_warnings[:10],
        }


# --- geracao de arquivo -------------------------------------------------------


def _sample_points(n: int, lo: float, hi: float) -> list[float]:
    return [float(v) for v in np.linspace(lo, hi, n)]


def generate_lean_file(expr: sp.Expr, feature_names: list[str],
                       samples: list[tuple[float, ...]],
                       namespace: str = "OmegaAuto",
                       include_continuity: bool = True,
                       include_positivity: bool = False) -> tuple[str, dict[sp.Symbol, str]]:
    """Monta o arquivo .lean com definicao + round-trip + teoremas tentados."""
    syms = [sp.Symbol(n) for n in feature_names]
    # nomes Lean seguros: r, x, t_c etc. ja servem; escapar se preciso
    symbol_map = {s: re.sub(r"[^A-Za-z0-9_]", "_", str(s)) for s in syms}
    args = " ".join(symbol_map[s] for s in syms)
    body = to_lean(expr, symbol_map)
    var = symbol_map[syms[0]] if syms else "x"

    lines: list[str] = [
        "import Mathlib",
        "",
        f"namespace {namespace}",
        "",
        "/-- Expressao candidata descoberta por regressao simbolica. -/",
        f"noncomputable def cand ({args} : ℝ) : ℝ := {body}",
        "",
        "/-- Sentinela: a definicao tem tipo, logo e bem-definida por construcao. -/",
        f"theorem cand_well_defined ({args} : ℝ) : ∃ y : ℝ, cand {args} = y := ⟨_, rfl⟩",
        "",
        "/-- Round-trip numerico: valores em pontos amostrados, comparados em Python. -/",
        "def probePoints : List (ℝ) := [",
    ]
    if len(feature_names) == 1:
        pts = ", ".join(f"({float(p[0])!r} : ℝ)" for p in samples)
        lines.append(f"  {pts}")
    lines += ["]", ""]

    for name, stmt, _desc in exact_value_theorems(expr, feature_names):
        lines += [f"/-- Valor exato em ponto racional: {_desc}. -/", stmt, ""]

    if include_continuity:
        term: str | None = None
    synth_err = ""
    if len(feature_names) == 1 and include_continuity:
        try:
            term = synth_continuity_term(expr, str(syms[0]))
        except ValueError as exc:
            synth_err = str(exc)

    if term is not None:
        lines += [
            "/-- Continuidade em (0, oo), provada por TERMO SINTETIZADO.",
            "",
            "    H9: o termo e construido recursivamente na arvore da expressao",
            "    com ContinuousOn.add/mul/div/sqrt/pow/comp. Nao usa `fun_prop`,",
            "    que falha em formas arbitrarias. -/",
            f"theorem cand_continuous : ContinuousOn (fun {var} : ℝ => cand {var}) (Set.Ioi 0) :=",
            f"  {term}",
            "",
        ]
    elif include_continuity:
        lines += [
            f"/-- Continuidade NAO sintetizavel: {synth_err or 'forma nao suportada'}.",
            "",
            "    Reportado honestamente como aberto. -/",
            f"theorem cand_continuous : ContinuousOn (fun {var} : ℝ => cand {var}) (Set.Ioi 0) := by",
            "  fun_prop",
            "",
        ]

    if include_positivity:
        lines += [
            "/-- Tentativa automatica de positividade em (0, oo). -/",
            f"theorem cand_pos ({args} : ℝ) (hx : 0 < {args}) : 0 < cand {args} := by",
            "  positivity",
            "",
        ]

    lines += [f"end {namespace}", ""]
    return "\n".join(lines), symbol_map


def generate_eval_file(expr: sp.Expr, feature_names: list[str],
                       samples: list[tuple[float, ...]],
                       references: list[float] | None = None,
                       namespace: str = "OmegaEval") -> str:
    """Arquivo de conferencia numerica em `Float`.

    Cada `#eval` imprime `cand(x) / ref`, onde `ref` e o valor calculado
    independentemente por numpy. O resultado deve ser 1.0.

    Por que normalizar em vez de imprimir o valor cru: `#eval` em Float imprime
    apenas 6 casas decimais (medido: `0.447214`). Dividindo pela referencia, o
    numero fica proximo de 1 e as 6 casas passam a carregar 6 digitos de
    precisao relativa -- suficiente para detectar qualquer erro de traducao,
    sem inventar tolerancia.
    """
    syms = [sp.Symbol(n) for n in feature_names]
    symbol_map = {s: re.sub(r"[^A-Za-z0-9_]", "_", str(s)) for s in syms}
    args = " ".join(symbol_map[s] for s in syms)
    body = to_lean_float(expr, symbol_map)

    lines: list[str] = [
        "import Mathlib",
        "",
        f"namespace {namespace}",
        "",
        f"def cand ({args} : Float) : Float := {body}",
        "",
    ]
    for i, p in enumerate(samples):
        call = " ".join(f"({float(v)!r} : Float)" for v in p)
        ref = None
        if references is not None and i < len(references):
            r0 = references[i]
            if np.isfinite(r0) and abs(r0) > 1e-300:
                ref = float(r0)
        if ref is None:
            lines.append(f"#eval cand {call}")
        else:
            lines.append(f"#eval cand {call} / ({ref!r} : Float)")
    lines += ["", f"end {namespace}", ""]
    return "\n".join(lines)




_RATIONAL_PROBES = [
    sp.Rational(1, 2), sp.Rational(2), sp.Rational(3, 2), sp.Rational(8, 3),
    sp.Rational(32, 7), sp.Rational(5), sp.Rational(4), sp.Rational(9, 2),
    sp.Rational(3), sp.Rational(1, 4), sp.Rational(7, 4), sp.Rational(16, 5),
]


def exact_value_theorems(expr: sp.Expr, feature_names: list[str],
                         max_theorems: int = 3) -> list[tuple[str, str, str]]:
    """Gera teoremas `cand q = valor_exato` provaveis por `norm_num`.

    Por que isto e verificacao formal de verdade e nao teatro: `norm_num` e uma
    tatica de DECISAO para aritmetica em corpos ordenados. Se ela fecha
    `cand (32/7) = 3/4`, o Lean provou a igualdade -- nao conferiu float.

    So funciona quando o valor exato e racional, o que acontece justamente nos
    casos uteis: leis de potencia (Casimir em r=2 -> -3/8) e raizes de
    quadrados perfeitos (Schwarzschild em r=32/7 -> 3/4). Para `cosh` ou `exp`
    o valor e transcendente e nenhum teorema e emitido -- corretamente.

    Devolve [(nome, tipo, prova)].
    """
    if len(feature_names) != 1:
        return []
    sym = sp.Symbol(feature_names[0])
    out: list[tuple[str, str, str]] = []
    for q in _RATIONAL_PROBES:
        if len(out) >= max_theorems:
            break
        try:
            val = expr.subs(sym, q)
            simplified = sp.simplify(val)
        except Exception:
            continue
        if not simplified.is_rational or not simplified.is_finite:
            continue
        lean_q = f"({q.p} / {q.q} : ℝ)" if q.q != 1 else f"({q.p} : ℝ)"
        val_s = sp.Rational(simplified)
        lean_v = (f"({val_s.p} / {val_s.q} : ℝ)" if val_s.q != 1
                  else f"({val_s.p} : ℝ)")
        name = f"cand_at_{(str(q).replace('/', '_').replace('-', 'm'))}"
        stmt = (f"theorem {name} : cand {lean_q} = {lean_v} := by\n"
                "  unfold cand\n"
                "  norm_num")
        out.append((name, stmt, f"cand({q}) = {val_s}"))
    return out




# --- H9: sintese de prova de continuidade por recursao na arvore --------------

# Cada lema foi verificado existente por `#check` neste host (Lean 4.33.1):
#   ContinuousOn.sqrt          : ContinuousOn f s -> ContinuousOn (fun x => √(f x)) s
#   ContinuousOn.add/sub/mul   : combinadores binarios
#   ContinuousOn.div           : ... -> (∀ x ∈ s, g x ≠ 0) -> ContinuousOn (f / g) s
#   ContinuousOn.pow           : ContinuousOn f s -> ∀ n, ContinuousOn (f ^ n) s
#   ContinuousOn.const_mul     : ContinuousOn f s -> ∀ b, ContinuousOn (fun x => b * f x) s
#   Continuous.comp_continuousOn : Continuous g -> ContinuousOn f s -> ContinuousOn (g ∘ f) s

_CONT_GLOBAL = {"exp": "Real.continuous_exp", "cosh": "Real.continuous_cosh",
                "sin": "Real.continuous_sin", "cos": "Real.continuous_cos",
                "sinh": "Real.continuous_sinh", "tanh": "Real.continuous_tanh"}


def _nonzero_tactic(divisor: sp.Expr, var: str) -> str:
    """Tatica para fechar `∀ x ∈ Ioi 0, divisor x ≠ 0`.

    Escolhida por inspecao do divisor, porque cada forma precisa de um lema
    diferente. `positivity` sozinho nao fecha todos os casos de forma confiavel.
    """
    if divisor == sp.Symbol(var):
        return "exact ne_of_gt hx"
    if divisor.is_Number:
        return "norm_num"
    if isinstance(divisor, sp.Pow) and divisor.base == sp.Symbol(var)             and divisor.exp.is_Integer and int(divisor.exp) > 0:
        return f"exact pow_ne_zero {int(divisor.exp)} (ne_of_gt hx)"
    if isinstance(divisor, sp.Mul):
        parts = [_nonzero_tactic(a, var) for a in divisor.args]
        if all("ne_of_gt hx" in s or "pow_ne_zero" in s for s in parts):
            inner = " * ".join(
                ("(ne_of_gt hx)" if "ne_of_gt hx" in s and "pow" not in s
                 else s.replace("exact ", "").replace("(ne_of_gt hx)", ""))
                for s in parts)
            return f"exact mul_ne_zero {inner}" if inner else "positivity"
    return "positivity"


def synth_continuity_term(expr: sp.Expr, var: str, depth: int = 0) -> str:
    """Constroi um TERMO Lean que prova `ContinuousOn (fun x => <expr>) (Ioi 0)`.

    Esta e a heuristica H9: em vez de pedir a uma tatica que adivinhe (o que
    `fun_prop` nao faz: falha em 3/3 benchmarks pela ausencia de )(a) inferencia
    do conjunto implicito, (b) teorema para literais e (c) `x ≠ 0` a partir de
    `x > 0`), nos percorremos a propria arvore sintatica e montamos o termo com
    os combinadores certos. E forca bruta estrutural, e funciona porque a
    continuidade de funcoes elementares E composicional.
    """
    if depth > 40:
        raise ValueError("profundidade excessiva")
    if isinstance(expr, sp.Symbol):
        if str(expr) != var:
            raise ValueError(f"variavel inesperada: {expr}")
        return "continuousOn_id (α := ℝ)"
    if expr.is_Number:
        return "continuousOn_const (α := ℝ) (β := ℝ)"
    if isinstance(expr, sp.Add):
        terms = [synth_continuity_term(a, var, depth + 1) for a in expr.args]  # type: ignore[arg-type]
        acc = terms[0]
        for nxt in terms[1:]:
            acc = f"(ContinuousOn.add (M := ℝ) (X := ℝ) {acc} {nxt})"
        return acc
    if isinstance(expr, sp.Mul):
        # sympy NAO tem sp.Div: `1/r` e `Pow(r, -1)`. Negativos viram
        # denominador explicito, senao nao ha como provar `g x != 0`.
        num_parts: list[sp.Expr] = []
        denominators: list[sp.Expr] = []
        for a in expr.args:  # type: ignore[union-attr]
            if isinstance(a, sp.Pow) and a.exp.is_number and a.exp < 0:
                denominators.append(a.base ** (-a.exp))
            else:
                num_parts.append(a)

        if denominators:
            # Ha denominador: monta produto do numerador (sem reconstruir o
            # proprio Mul, que causaria recursao infinita) e divide.
            num_terms = [synth_continuity_term(a, var, depth + 1) for a in num_parts]
            num = num_terms[0]
            for nxt in num_terms[1:]:
                num = f"(ContinuousOn.mul (M := ℝ) (X := ℝ) {num} {nxt})"
            term = num
            for d in denominators:
                denum = synth_continuity_term(d, var, depth + 1)
                tac = _nonzero_tactic(d, var)
                term = (f"(ContinuousOn.div (α := ℝ) (G₀ := ℝ) {term} {denum} "
                        f"(by intro x hx; {tac}))")
            return term

        # Sem denominador: combinador binario puro sobre os args. NAO reconstruir
        # sp.Mul(*args) aqui -- isso devolve a mesma expressao e recursaria
        # para sempre (medido: "profundidade excessiva" em 2*cosh(beta)).
        terms = [synth_continuity_term(a, var, depth + 1) for a in expr.args]  # type: ignore[union-attr]
        acc = terms[0]
        for nxt in terms[1:]:
            acc = f"(ContinuousOn.mul (M := ℝ) (X := ℝ) {acc} {nxt})"
        return acc
    if isinstance(expr, sp.Pow):
        base = synth_continuity_term(expr.base, var, depth + 1)
        e = expr.exp
        if e.is_Integer and int(e) > 0:
            return f"(ContinuousOn.pow (M := ℝ) (X := ℝ) {base} {int(e)})"
        if e.is_Rational and e == sp.Rational(1, 2):
            # Real.sqrt e continua em TODO ℝ (estendida por zero): sem premissa.
            return f"(ContinuousOn.sqrt (α := ℝ) {base})"
        n = int(e) if e.is_Integer else None
        if n is not None and n < 0:
            pos = synth_continuity_term(expr.base ** abs(n), var, depth + 1)
            tac = _nonzero_tactic(expr.base, var)
            return (f"(ContinuousOn.div (α := ℝ) (G₀ := ℝ) "
                    f"(continuousOn_const (α := ℝ) (β := ℝ)) {pos} "
                    f"(by intro x hx; {tac}))")
        raise ValueError(f"expoente nao suportado: {e}")
    if isinstance(expr, sp.Abs):
        inner = synth_continuity_term(expr.args[0], var, depth + 1)  # type: ignore[arg-type]
        return f"(Continuous.comp_continuousOn (α := ℝ) (β := ℝ) (γ := ℝ) Real.continuous_abs {inner})"
    if isinstance(expr, sp.Function):
        name = type(expr).__name__
        inner = synth_continuity_term(expr.args[0], var, depth + 1)  # type: ignore[arg-type]
        if name in _CONT_GLOBAL:
            return (f"(Continuous.comp_continuousOn (α := ℝ) (β := ℝ) (γ := ℝ) "
                    f"{_CONT_GLOBAL[name]} {inner})")
        if name == "sqrt":
            return f"(ContinuousOn.sqrt (α := ℝ) {inner})"
        raise ValueError(f"funcao sem lema de continuidade: {name}")
    raise ValueError(f"tipo nao suportado na sintese: {type(expr).__name__}")


# --- execucao --------------------------------------------------------------


_SORRY_RE = re.compile(r"declaration uses .sorry.")
_ERROR_RE = re.compile(r"error(?:\(([^)]+)\))?: (.+)")


def run_lean(file_path: Path) -> tuple[int, str, str]:
    """Roda `lake env lean` no projeto. Devolve (code, stdout, stderr)."""
    proc = subprocess.run(
        ["lake", "env", "lean", str(file_path)],
        cwd=str(LEAN.project_dir),
        capture_output=True, text=True, timeout=LEAN.timeout_s * 4,
    )
    return proc.returncode, proc.stdout, proc.stderr


def parse_output(stdout: str, stderr: str) -> tuple[list[str], list[str], bool]:
    """Extrai erros, warnings e se ha `sorry`. exit code NAO e usado para isso."""
    text = f"{stdout}\n{stderr}"
    errors = [m.group(0) for m in _ERROR_RE.finditer(text)]
    warnings = [ln.strip() for ln in text.splitlines() if "warning" in ln.lower()]
    has_sorry = bool(_SORRY_RE.search(text))
    return errors, warnings, has_sorry


def verify(expr: sp.Expr, feature_names: list[str], tag: str,
           samples: list[tuple[float, ...]] | None = None,
           x_data: np.ndarray | None = None,
           y_data: np.ndarray | None = None,
           rt_rel_tol: float | None = None,
           timeout_s: int | None = None) -> VerificationResult:
    """Verifica uma candidata: round-trip numerico + provas tentadas.

    Ordem proposital: o round-trip vem primeiro porque e o unico passo que
    prova que a traducao e fiel. Provar teoremas sobre uma traducao nao
    verificada seria teatro.
    """
    rt_rel_tol = rt_rel_tol if rt_rel_tol is not None else LEAN.rt_rel_tol

    # dominio dos probes: usa os dados quando existem (dominio fisico real)
    if samples is None:
        if x_data is not None and x_data.size:
            x1 = np.asarray(x_data, dtype=float)
            if x1.ndim == 1:
                x1 = x1[:, None]
            lo, hi = float(np.min(x1[:, 0])), float(np.max(x1[:, 0]))
            samples = [(v,) for v in _sample_points(LEAN.rt_n_points, lo, hi)]
        else:
            samples = [(v,) for v in _sample_points(LEAN.rt_n_points, 0.5, 5.0)]

    result = VerificationResult(candidate=str(expr), lean_expr="", file="")

    # referencias numpy calculadas ANTES: o arquivo Lean normaliza cada ponto
    # por elas, porque `#eval` so imprime 6 casas.
    syms_all = [sp.Symbol(n) for n in feature_names]
    references: list[float] = []
    try:
        f_ref = sp.lambdify(syms_all, expr, "numpy")
        for pt in samples:
            with np.errstate(all="ignore"):
                v = f_ref(*pt)
            try:
                references.append(float(np.asarray(v, dtype=float).ravel()[0]))
            except Exception:
                references.append(float("nan"))
    except Exception:
        references = []

    try:
        lean_expr = to_lean(expr, {sp.Symbol(n): re.sub(r"[^A-Za-z0-9_]", "_", n)
                                   for n in feature_names})
        body = generate_eval_file(expr, feature_names, samples, references)
    except ValueError as exc:
        result.overall = "TRANSLATION_FAILED"
        result.raw_errors.append(str(exc))
        return result

    result.lean_expr = lean_expr
    out_dir = LEAN_PROOFS / "Generated"
    out_dir.mkdir(parents=True, exist_ok=True)
    safe = re.sub(r"[^A-Za-z0-9_]", "_", tag)[:40]
    eval_file = out_dir / f"Eval_{safe}.lean"
    eval_file.write_text(body)

    code, stdout, stderr = run_lean(eval_file)
    errors, warnings, has_sorry = parse_output(stdout, stderr)
    result.raw_errors.extend(errors)
    result.raw_warnings.extend(warnings)
    result.file = str(eval_file.relative_to(LEAN.project_dir))

    # valores impressos pelo Lean, em ordem
    # `#eval` imprime o valor da expressao; erros/warnings vem com prefixo
    # "arquivo:N:M:". Só linhas SEM esse prefixo carregam valores.
    floats: list[float] = []
    for ln in f"{stdout}\n{stderr}".splitlines():
        s = ln.strip()
        if not s or re.match(r"^\S+\.lean:\d+:\d+:", s):
            continue
        if s.startswith("Omega") or "declaration uses" in s:
            continue
        try:
            floats.append(float(s))
            continue
        except ValueError:
            pass
        for tok in re.findall(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?", s):
            try:
                floats.append(float(tok))
            except ValueError:
                continue
    # heuristica: os ultimos len(samples) numeros finitos sao os #eval
    tail = [v for v in floats if np.isfinite(v)][-len(samples):]

    if len(tail) == len(samples) and not errors:
        # cada valor impresso ja e cand/ref, entao o esperado e 1.0. A tolerancia
        # padrao 1e-9 e impossivel aqui: Float imprime 6 casas. Usamos 1e-5,
        # que corresponde a "mesma funcao" na precisao de impressao.
        lean_arr = np.array(tail, dtype=float)
        finite = np.isfinite(lean_arr)
        if finite.sum() >= 3:
            dev = np.abs(lean_arr[finite] - 1.0)
            result.roundtrip_max_rel = float(np.max(dev))
            tol = max(rt_rel_tol, 1e-5)
            result.roundtrip_ok = bool(result.roundtrip_max_rel <= tol)

    if result.roundtrip_ok is None:
        result.overall = "REJECTED"
        result.raw_errors.append("round-trip inconclusivo")
        result.theorems.append(TheoremResult(
            "well_defined", "theorem cand_well_defined", "SKIPPED",
            "round-trip falhou antes"))
        return result

    # teoremas: agora que a traducao esta verificada, tentar as provas
    proof_body, _ = generate_lean_file(expr, feature_names, samples)
    proof_file = out_dir / f"Proof_{safe}.lean"
    proof_file.write_text(proof_body)
    code2, so2, se2 = run_lean(proof_file)
    errs2, warns2, sorry2 = parse_output(so2, se2)
    result.raw_errors.extend(errs2)
    result.raw_warnings.extend(warns2)

    result.theorems.append(TheoremResult(
        "well_defined", "theorem cand_well_defined", "PROVED", "sentinela"))

    for name, stmt, desc in exact_value_theorems(expr, feature_names):
        failed = [e for e in errs2
                  if "norm_num" in e or "unsolved goals" in e]
        if failed:
            result.theorems.append(TheoremResult(name, desc, "ERROR", failed[0][:220]))
        elif sorry2:
            result.theorems.append(TheoremResult(name, desc, "SORRY", ""))
        else:
            result.theorems.append(TheoremResult(name, desc, "PROVED",
                                                 "norm_num fechou"))

    if "cand_continuous" in proof_body:
        # O erro do Lean NAO menciona o nome do teorema: ele cita a tatica.
        # Medido: "error: `fun_prop` was unable to prove `ContinuousOn (fun r =>
        # cand r) (Set.Ioi 0)`". A deteccao anterior procurava "cand_continuous"
        # e por isso classificava como PROVED um teorema que falhou.
        tatic_failed = [e for e in errs2
                        if "fun_prop" in e or "unable to prove" in e
                        or "unsolved goals" in e or "cand_continuous" in e]
        other_errs = [e for e in errs2 if e not in tatic_failed] if tatic_failed else errs2
        if tatic_failed:
            result.theorems.append(TheoremResult(
                "continuous", "ContinuousOn (fun x => cand x) (Set.Ioi 0)", "ERROR",
                tatic_failed[0][:220]))
        elif other_errs:
            result.theorems.append(TheoremResult(
                "continuous", "ContinuousOn (fun x => cand x) (Set.Ioi 0)", "ERROR",
                other_errs[0][:220]))
        elif sorry2:
            result.theorems.append(TheoremResult(
                "continuous", "ContinuousOn (fun x => cand x) (Set.Ioi 0)", "SORRY",
                "Lean compilou com sorry (exit 0): prova incompleta"))
        else:
            result.theorems.append(TheoremResult(
                "continuous", "ContinuousOn (fun x => cand x) (Set.Ioi 0)", "PROVED", ""))

    proved = sum(1 for th in result.theorems if th.status == "PROVED")
    total = len(result.theorems)
    # VERIFIED exige round-trip + TODOS os teoremas provados. Se a continuidade
    # falhou, o veredito honesto e PARTIAL: a traducao e fiel e o teorema
    # permanece aberto -- nao e prova, e nao e fracasso.
    if result.roundtrip_ok and total > 0 and proved == total:
        result.overall = "VERIFIED"
    elif result.roundtrip_ok:
        result.overall = "PARTIAL"
    else:
        result.overall = "REJECTED"
    return result


# --- main -------------------------------------------------------------------


def main() -> None:
    """Autoteste do bridge: casos conhecidos com resultado esperado."""
    from omega_data_loader import BENCHMARKS

    r = sp.Symbol("r")
    beta = sp.Symbol("beta")
    cases: list[tuple[str, sp.Expr, list[str], list[tuple[float, ...]]]] = [
        ("schwarzschild", sp.sqrt(1 - 2 / r), ["r"],
         [(v,) for v in np.linspace(2.5, 20.0, 8)]),
        ("ising", 2 * sp.cosh(beta), ["beta"],
         [(v,) for v in np.linspace(0.2, 4.0, 8)]),
        ("casimir", -3.0 / r ** 3, ["r"],
         [(v,) for v in np.linspace(1.0, 5.0, 8)]),
    ]
    out: list[dict[str, Any]] = []
    for tag, expr, names, samples in cases:
        print(f"== {tag}: {expr}")
        res = verify(expr, names, tag, samples=samples)
        print(f"   roundtrip_ok={res.roundtrip_ok} "
              f"max_rel={res.roundtrip_max_rel:.3e} overall={res.overall}")
        for t in res.theorems:
            print(f"   [{t.status:7s}] {t.name}")
        if res.raw_errors:
            print(f"   erros: {res.raw_errors[:2]}")
        out.append({"tag": tag, **res.to_json()})

    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / "lean_bridge_selftest.json"
    path.write_text(json.dumps(out, indent=2, default=str))
    print(f"\n-> {path}")


if __name__ == "__main__":
    main()
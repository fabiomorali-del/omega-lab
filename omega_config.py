"""OMEGA — configuração global.

Constantes físicas CODATA 2018 (SI). Nenhum número mágico solto no código:
tudo que entra em cálculo físico vem daqui.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

# --- caminhos -----------------------------------------------------------------

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
LEAN_DIR = ROOT / "lean"
LEAN_PROOFS = LEAN_DIR / "OmegaLeanProofs"
FIGS = RESULTS / "figs"


# --- constantes físicas (CODATA 2018, SI) -------------------------------------

@dataclass(frozen=True)
class PhysicalConstants:
    """Constantes fundamentais. Unidades SI, exatas onde a definição manda."""

    c: float = 299_792_458.0            # velocidade da luz, m/s (exata)
    G: float = 6.674_30e-11             # constante gravitacional, m^3 kg^-1 s^-2
    h: float = 6.626_070_15e-34         # Planck, J s (exata)
    hbar: float = 1.054_571_817e-34     # hbar, J s
    kB: float = 1.380_649e-23           # Boltzmann, J/K (exata)
    e: float = 1.602_176_634e-19        # carga elementar, C (exata)
    m_e: float = 9.109_383_701_5e-31    # massa do elétron, kg
    m_p: float = 1.672_621_923_69e-27   # massa do próton, kg
    eps0: float = 8.854_187_812_8e-12   # permitividade do vácuo, F/m
    M_sun: float = 1.988_92e30          # massa solar, kg

    @property
    def l_planck(self) -> float:
        """Comprimento de Planck, m."""
        return (self.hbar * self.G / self.c ** 3) ** 0.5

    @property
    def t_planck(self) -> float:
        """Tempo de Planck, s."""
        return (self.hbar * self.G / self.c ** 5) ** 0.5

    @property
    def m_planck(self) -> float:
        """Massa de Planck, kg."""
        return (self.hbar * self.c / self.G) ** 0.5

    @property
    def landauer_300K(self) -> float:
        """Energia mínima de Landauer por bit a 300 K, J."""
        import math
        return self.kB * 300.0 * math.log(2)

    def schwarzschild_radius(self, mass_kg: float) -> float:
        """Raio de Schwarzschild r_s = 2GM/c^2, m."""
        return 2.0 * self.G * mass_kg / self.c ** 2

    def hawking_temperature(self, mass_kg: float) -> float:
        """Temperatura de Hawking T_H = hbar c^3 / (8 pi G M kB), K."""
        import math
        return (self.hbar * self.c ** 3) / (8.0 * math.pi * self.G * mass_kg * self.kB)

    def bekenstein_hawking_entropy(self, area_m2: float) -> float:
        """Entropia S = kB A / (4 l_P^2), J/K."""
        return self.kB * area_m2 / (4.0 * self.l_planck ** 2)

    def landauer_heat(self, temperature: float) -> float:
        """Calor mínimo de apagamento kT ln2, J."""
        import math
        return self.kB * temperature * math.log(2)


CONST = PhysicalConstants()


# --- configuração de busca simbólica ------------------------------------------

@dataclass
class SRConfig:
    """Parâmetros de regressão simbólica, em dois níveis.

    screening: resolve benchmarks simples em ~10-20 s (medido).
    confirm:   promoção só para o que passou no screening.
    """

    # operadores mínimos: `square` foi removido porque duplica `x*x` e infla a
    # complexidade aparente da fronteira de Pareto. Ver docs/07 ADR-2.
    binary_operators: tuple[str, ...] = ("+", "-", "*", "/")
    unary_operators: tuple[str, ...] = ("sqrt", "exp", "log", "cosh", "sin", "cos")

    maxsize: int = 25
    maxdepth: int = 10

    # nível 1
    scr_populations: int = 8
    scr_population_size: int = 200
    scr_niterations: int = 20

    # nível 2
    conf_populations: int = 16
    conf_population_size: int = 1000
    conf_niterations: int = 100

    # reprodutibilidade real: random_state sozinho não garante nada
    deterministic: bool = True
    parallelism: str = "serial"
    random_state: int = 0

    # penalidade de complexidade. 0.01 com maxsize=30 era incoerente (doc 02).
    parsimony: float = 0.0032

    # fração de dados reservada para teste de extrapolação
    extrapolation_frac: float = 0.2


SR = SRConfig()


# --- ruído dos benchmarks -----------------------------------------------------

NOISE_LEVELS = (0.0, 0.01, 0.05, 0.10)

# tolerância para considerar uma equação "recuperada"
# justificativa: com 5% de ruído, erro relativo do melhor ajuste não desce
# abaixo de ~2% por construção. Fixar 2% para 0 e 1% de ruído; escalar acima.
REL_TOL_BY_NOISE = {0.0: 1e-9, 0.01: 0.02, 0.05: 0.10, 0.10: 0.20}


# --- verificação Lean ---------------------------------------------------------

@dataclass
class LeanConfig:
    project_dir: Path = LEAN_DIR
    # round-trip: ADR-6. Falha aqui = REJEITADA_POR_TRADUCAO
    rt_n_points: int = 200
    rt_rel_tol: float = 1e-9
    timeout_s: int = 120


LEAN = LeanConfig()


# --- simulação numérica -------------------------------------------------------

@dataclass
class SimConfig:
    seed: int = 20261213
    # Langevin: dt deve satisfazer dt < 2/gamma e dt << relaxamento
    langevin_dt: float = 1e-4
    langevin_steps: int = 1_000_000
    langevin_gamma: float = 1.0
    langevin_mass: float = 1.0


SIM = SimConfig()


def ensure_dirs() -> None:
    for d in (RESULTS, FIGS, LEAN_PROOFS):
        d.mkdir(parents=True, exist_ok=True)

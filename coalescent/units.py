"""Display units.

The fitting core works throughout in kJ/mol and J/(mol K); nothing below this
module ever sees another unit.  This is purely a presentation layer, applied
at the moment numbers are written to a report, a plot or the web interface.
"""

from __future__ import annotations

from dataclasses import dataclass

CAL = 4.184          # J per thermochemical calorie, exact by definition


@dataclass(frozen=True)
class UnitSystem:
    name: str
    energy: str          # label for dH, dG
    entropy: str         # label for dS
    e_factor: float      # multiply a kJ/mol value by this
    s_factor: float      # multiply a J/(mol K) value by this
    e_dp: int            # decimal places
    s_dp: int

    def e(self, kj):
        """Energy from kJ/mol into this system."""
        return None if kj is None else kj * self.e_factor

    def s(self, j):
        """Entropy from J/(mol K) into this system."""
        return None if j is None else j * self.s_factor

    def fe(self, kj, dp=None):
        v = self.e(kj)
        return "--" if v is None else f"{v:.{self.e_dp if dp is None else dp}f}"

    def fs(self, j, dp=None):
        v = self.s(j)
        return "--" if v is None else f"{v:.{self.s_dp if dp is None else dp}f}"

    @staticmethod
    def _err(v, dp):
        """Uncertainties get enough decimals to stay visible.

        Converting kJ -> kcal shrinks numbers by 4.184, so an error that read
        '0.01' in kJ/mol would print as '0.00'. Widen the format instead.
        """
        if v is None:
            return "--"
        v = abs(v)
        while dp < 5 and 0 < v < 0.5 * 10 ** (-dp):
            dp += 1
        return f"{v:.{dp}f}"

    def ee(self, kj):
        """Format an energy *uncertainty*."""
        return self._err(self.e(kj), self.e_dp)

    def se(self, j):
        """Format an entropy *uncertainty*."""
        return self._err(self.s(j), self.s_dp)


KCAL = UnitSystem("kcal", "kcal/mol", "cal/mol/K", 1.0 / CAL, 1.0 / CAL, 2, 2)
KJ = UnitSystem("kJ", "kJ/mol", "J/mol/K", 1.0, 1.0, 2, 1)

DEFAULT = KCAL
_TABLE = {"kcal": KCAL, "kcal/mol": KCAL, "cal": KCAL,
          "kj": KJ, "kj/mol": KJ, "si": KJ}


def get(name) -> UnitSystem:
    if isinstance(name, UnitSystem):
        return name
    if not name:
        return DEFAULT
    try:
        return _TABLE[str(name).strip().lower()]
    except KeyError:
        raise SystemExit(
            f"unknown units {name!r}; use 'kcal' (kcal/mol and cal/mol/K) "
            "or 'kJ' (kJ/mol and J/mol/K)")

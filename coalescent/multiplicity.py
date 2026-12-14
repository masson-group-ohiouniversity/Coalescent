"""Multiplicity patterns written the way chemists write them: d, t, dt, ...

The pattern says how many lines a signal has; the J values say how far apart
they are.  Splitting the two matters: the number of lines is discrete, is
hard to count from a noisy or partly coalesced signal, and is something the
chemist normally knows in advance, whereas J is continuous and easy to
measure once you know how many lines to look for.  So a pattern supplied here
turns multiplet detection from a model-selection problem into a measurement.
"""

from __future__ import annotations

import re

# token -> number of lines it contributes
TOKENS = {
    "s": 1, "singlet": 1,
    "d": 2, "doublet": 2,
    "t": 3, "triplet": 3,
    "q": 4, "quartet": 4, "quart": 4,
    "p": 5, "quintet": 5, "quint": 5, "pentet": 5, "pent": 5,
    "sext": 6, "sextet": 6, "h": 6, "hextet": 6,
    "sept": 7, "septet": 7, "heptet": 7, "hept": 7,
    "oct": 8, "octet": 8,
    "non": 9, "nonet": 9,
    "m": 0,                     # unresolved: nothing first-order to model
}
_ORDER = sorted(TOKENS, key=len, reverse=True)      # longest match first


def parse_multiplicity(text):
    """'dt' -> [2, 3]  (a doublet of triplets: 2 lines x 3 lines).

    Returns a list of line counts, one per splitting.  A singlet gives [],
    and so does an empty string -- the difference is that an explicit 's'
    means "I know it is a singlet" while empty means "work it out".
    Raises ValueError on anything unrecognised.
    """
    if text is None:
        return []
    t = str(text).strip().lower()
    t = re.sub(r"\bbr(oad)?\b", " ", t)             # 'br s', 'broad d'
    t = re.sub(r"[\s,;.\-_]+", "", t)
    if not t:
        return []

    out, i = [], 0
    while i < len(t):
        for tok in _ORDER:
            if t.startswith(tok, i):
                n = TOKENS[tok]
                if n == 0:
                    raise ValueError(
                        "'m' (unresolved multiplet) cannot be modelled "
                        "first-order; give the actual pattern, e.g. 'dd'")
                if n > 1:
                    out.append(n)
                i += len(tok)
                break
        else:
            raise ValueError(
                f"unrecognised multiplicity {text!r} at {t[i:]!r}; use "
                "s, d, t, q, p, sext, sept, oct, non, or combinations "
                "like 'dd', 'dt', 'tt'")
    return out


def n_lines(pattern) -> int:
    """Total number of lines a pattern produces (1 for a singlet)."""
    n = 1
    for k in pattern:
        n *= k
    return n


def couplings_from(pattern, js):
    """Flat J list for the lineshape engine.

    One J per splitting, in the order written: a splitting into n lines
    contributes n-1 equal couplings, so 'dt' with J = [6.8, 7.2] gives
    [6.8, 7.2, 7.2].
    """
    js = list(js or [])
    if len(js) != len(pattern):
        raise ValueError(
            f"pattern needs {len(pattern)} J value(s) "
            f"({'x'.join(str(n) for n in pattern)} lines), got {len(js)}")
    out = []
    for n, j in zip(pattern, js):
        out.extend([float(j)] * (n - 1))
    return out


def describe(pattern) -> str:
    names = {2: "doublet", 3: "triplet", 4: "quartet", 5: "quintet",
             6: "sextet", 7: "septet", 8: "octet", 9: "nonet"}
    if not pattern:
        return "singlet"
    return " of ".join(names.get(n, f"{n} lines") + "s" * (i > 0)
                       for i, n in enumerate(pattern)).replace("ss", "s")

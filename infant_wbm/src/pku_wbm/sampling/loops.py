"""Which reactions can turn in a circle, and the least equivalent flux of every draw.
"""

from __future__ import annotations

def loop_reactions(S, lb, ub, exchange):
    "Positions of the reactions that can carry flux with every exchange shut."
    raise NotImplementedError


def remove_loops(S, lb, ub, v, reactions, threads=3):
    "v (reactions x draws) with the loop reactions remade, in 64 fixed blocks; values below 1e-9 are exact zeros."
    raise NotImplementedError

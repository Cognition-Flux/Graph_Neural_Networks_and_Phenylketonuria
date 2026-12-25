"""Map a function over a list with separate processes, started clean: HiGHS and Numba leave threads that a fork would copy."""

from __future__ import annotations

import multiprocessing as mp
from typing import Any, Callable, Iterable

_FUNCTION: Callable[[Any], Any] | None = None


def _start(function: Callable[[Any], Any]) -> None:
    global _FUNCTION
    _FUNCTION = function


def _call(item: Any) -> Any:
    return _FUNCTION(item)


def run(function: Callable[[Any], Any], items: Iterable[Any], processes: int) -> list[Any]:
    """[function(x) for x in items], in order; the function is sent once to each process."""
    items = list(items)
    if processes <= 1 or len(items) <= 1:
        return [function(x) for x in items]
    with mp.get_context("spawn").Pool(min(processes, len(items)), _start, (function,)) as pool:
        return pool.map(_call, items, chunksize=1)

"""The two kernels of _sweeps.cpp: compiled with g++ at first use, with Numba versions as fallback.

The library goes to ~/.cache/pku_wbm/ (or $PKU_WBM_CACHE), one file per source, compiler and processor. It is written aside and
renamed, so several processes may compile at the same time. PKU_WBM_KERNEL=numba forces the fallback, which gives the same bits
and is about 2 to 3 times slower."""

from __future__ import annotations

import ctypes
import functools
import hashlib
import os
import platform
import shutil
import subprocess
import tempfile
import warnings
from pathlib import Path
from typing import Callable, NamedTuple

import numba as nb
import numpy as np
from numba.extending import intrinsic

SOURCE = Path(__file__).with_name("_sweeps.cpp")
FLAGS = "-O3 -march=native -std=c++20 -fPIC -shared -ffp-contract=off -fno-exceptions".split()


class Kernel(NamedTuple):
    name: str
    sweeps: Callable
    sweeps_capped: Callable


def _processor() -> str:
    try:
        text = Path("/proc/cpuinfo").read_text()
        return "\n".join(sorted({x for x in text.splitlines() if x.startswith(("model name", "flags"))}))
    except OSError:
        return platform.machine() + platform.processor()


def library() -> Path:
    "Path of the compiled kernel; compiles it when it is missing."
    compiler = shutil.which(os.environ.get("CXX", "g++"))
    if compiler is None:
        raise FileNotFoundError("no C++ compiler")
    version = subprocess.run([compiler, "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0]
    key = hashlib.sha256("\0".join([SOURCE.read_text(), version, " ".join(FLAGS), _processor()]).encode()).hexdigest()[:20]
    folder = Path(os.environ.get("PKU_WBM_CACHE", Path.home() / ".cache" / "pku_wbm"))
    target = folder / f"sweeps-{key}.so"
    if not target.exists():
        folder.mkdir(parents=True, exist_ok=True)
        fd, part = tempfile.mkstemp(prefix="part-", suffix=".so", dir=folder)
        os.close(fd)
        try:
            subprocess.run([compiler, *FLAGS, "-o", part, str(SOURCE)], capture_output=True, text=True, check=True)
            os.replace(part, target)
        except subprocess.CalledProcessError as e:
            raise RuntimeError(f"{compiler} failed: {e.stderr[:1000]}") from None
        finally:
            Path(part).unlink(missing_ok=True)
    return target


@functools.lru_cache(maxsize=1)
def compiled() -> Kernel:
    lib = ctypes.CDLL(str(library()))
    lib.kernel_version.restype = ctypes.c_int64
    if lib.kernel_version() != 2:
        raise RuntimeError("the compiled kernel does not answer")
    p, i = ctypes.c_void_p, ctypes.c_int64
    lib.sweeps.argtypes, lib.sweeps.restype = [p, p, i, i, p, p, p, p, p, p, p], None
    lib.sweeps_capped.argtypes, lib.sweeps_capped.restype = [p, p, i, i, p, p, p, p, p, p, p, p, ctypes.c_double, i], None
    at = lambda a: a.ctypes.data

    def sweeps(x, seq, d, ptr, mid, idx, val, lu, st):
        order = np.empty(d, dtype=np.int64)
        lib.sweeps(at(x), at(seq), len(seq), d, at(ptr), at(mid), at(idx), at(val), at(lu), at(st), at(order))

    def sweeps_capped(x, seq, d, ptr, mid, idx, val, lu, st, weight, cap):
        order = np.empty(d, dtype=np.int64)
        lib.sweeps_capped(at(x), at(seq), len(seq), d, at(ptr), at(mid), at(idx), at(val), at(lu), at(st), at(order), at(weight), cap,
                          len(weight))

    return Kernel("c++", sweeps, sweeps_capped)


# ---------------------------------------------------------------- fallback

@intrinsic
def _fma(typingctx, a, b, c):
    "a * b + c with one rounding, as the C++ kernel does it."
    def codegen(context, builder, sig, args):
        return builder.fma(*args)
    return nb.float64(nb.float64, nb.float64, nb.float64), codegen


@nb.njit(nogil=True)
def _uniform(st, k):
    z = st[k]
    z ^= z >> np.uint64(12)
    z ^= z << np.uint64(25)
    z ^= z >> np.uint64(27)
    st[k] = z
    return np.float64((z * np.uint64(2685821657736338717)) >> np.uint64(11)) * (1.0 / 9007199254740992.0)


@nb.njit(nogil=True)
def _shuffle(order, st):
    for i in range(len(order) - 1, 0, -1):
        j = min(int(_uniform(st, 8) * (i + 1)), i)
        order[i], order[j] = order[j], order[i]


@nb.njit(nogil=True, error_model="numpy", cache=True)
def _sweeps(x, seq, d, ptr, mid, idx, val, lu, st):
    hi, lo, t = np.empty(8), np.empty(8), np.empty(8)
    order = np.arange(d)
    for q in range(len(seq)):
        _shuffle(order, st)
        for j in seq[q] * d + order:
            hi[:] = 1e300
            lo[:] = -1e300
            for p in range(ptr[j], ptr[j + 1]):
                i = idx[p]
                inverse = 1.0 / val[p]
                far, near = (lu[i, 0], lu[i, 1]) if p >= mid[j] else (lu[i, 1], lu[i, 0])
                for k in range(8):
                    a = (far - x[i, k]) * inverse
                    b = (near - x[i, k]) * inverse
                    hi[k] = a if a < hi[k] else hi[k]
                    lo[k] = b if b > lo[k] else lo[k]
            for k in range(8):
                r = _uniform(st, k)
                t[k] = lo[k] + (hi[k] - lo[k]) * r if hi[k] > lo[k] else 0.0
            for p in range(ptr[j], ptr[j + 1]):
                i = idx[p]
                for k in range(8):
                    x[i, k] = _fma(t[k], val[p], x[i, k])


@nb.njit(nogil=True, error_model="numpy", cache=True)
def chord_end(x, k, a0, a1, idx, val, weight, t, room):
    "Newton steps from the end t of the chord of chain k towards the point where the total has grown by `room`."
    for _ in range(200):
        f = slope = size = 0.0
        for p in range(a0, a1):
            i = idx[p]
            y0 = x[i, k]
            y = _fma(t, val[p], y0)
            f = _fma(weight[i], abs(y) - abs(y0), f)
            slope += np.copysign(1.0, y) * weight[i] * val[p]
            size = _fma(weight[i], abs(y0), size)
        if not (f > room + _fma(1e-13, size, 1e-11 * room)) or t == 0.0:
            break
        new = t - (f - room) / slope
        t = max(0.0, new) if t > 0 else min(0.0, new)
    return t


@nb.njit(nogil=True, error_model="numpy", cache=True)
def _sweeps_capped(x, seq, d, ptr, mid, idx, val, lu, st, weight, cap):
    total = np.zeros(8)
    for i in range(len(weight)):
        for k in range(8):
            total[k] += weight[i] * abs(x[i, k])
    order = np.arange(d)
    for q in range(len(seq)):
        _shuffle(order, st)
        for j in seq[q] * d + order:
            a0, a1 = ptr[j], ptr[j + 1]
            for k in range(8):
                hi, lo = 1e300, -1e300
                for p in range(a0, a1):
                    i = idx[p]
                    inverse = 1.0 / val[p]
                    far, near = (lu[i, 0], lu[i, 1]) if p >= mid[j] else (lu[i, 1], lu[i, 0])
                    a = (far - x[i, k]) * inverse
                    b = (near - x[i, k]) * inverse
                    hi = a if a < hi else hi
                    lo = b if b > lo else lo
                r = _uniform(st, k)
                room = cap - total[k] if cap - total[k] > 0 else 0.0
                hi = chord_end(x, k, a0, a1, idx, val, weight, hi, room)
                lo = chord_end(x, k, a0, a1, idx, val, weight, lo, room)
                t = lo + (hi - lo) * r if hi > lo else 0.0
                f = 0.0
                for p in range(a0, a1):
                    i = idx[p]
                    old = x[i, k]
                    x[i, k] = _fma(t, val[p], old)
                    f = _fma(weight[i], abs(x[i, k]) - abs(old), f)
                total[k] += f


@functools.lru_cache(maxsize=1)
def fallback() -> Kernel:
    return Kernel("numba", _sweeps, _sweeps_capped)


@functools.lru_cache(maxsize=1)
def get_kernel() -> Kernel:
    if os.environ.get("PKU_WBM_KERNEL", "").lower() == "numba":
        return fallback()
    try:
        return compiled()
    except (OSError, RuntimeError, subprocess.SubprocessError) as e:
        warnings.warn(f"the C++ kernel is not available ({e}); using the slower Numba version", RuntimeWarning, stacklevel=2)
        return fallback()

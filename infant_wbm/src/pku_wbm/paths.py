"""Locations of the project's data tree (outside git)."""

from __future__ import annotations

import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = PROJECT_ROOT / "config"


def data_root() -> Path:
    """Root of inputs, models and results: $PKU_WBM_DATA or ~/data/pku_infant_wbm."""
    return Path(os.environ.get("PKU_WBM_DATA", Path.home() / "data" / "pku_infant_wbm")).expanduser()


def raw_dir() -> Path:
    return data_root() / "raw"


def interim_dir() -> Path:
    return data_root() / "interim"


def models_dir() -> Path:
    return data_root() / "models"


def results_dir() -> Path:
    return data_root() / "results"

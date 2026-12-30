"""CMM public package interface."""

from importlib.metadata import PackageNotFoundError, version as _version

from cmm.core.condition import Condition, ObjectiveSpec, ReactionBound
from cmm.core.media import Medium, MediumApplication
from cmm.core.simulation import FluxRange, FluxSolution, FvaResult, fba, fva, pfba
from cmm.features.response import ResponseLimit, ResponsePhase

#: Re-export result types here for callers that need type annotations.
__all__ = [
    "Condition",
    "FluxRange",
    "FluxSolution",
    "FvaResult",
    "Medium",
    "MediumApplication",
    "ObjectiveSpec",
    "ReactionBound",
    "ResponseLimit",
    "ResponsePhase",
    "fba",
    "fva",
    "pfba",
]

# Single source of truth is pyproject.toml; read it from the installed package metadata so the
# version never drifts from the release. The literal fallback is only used when running from a
# source tree that was never installed (no dist metadata to read).
try:
    __version__ = _version("cmm")
except PackageNotFoundError:  # pragma: no cover - source tree without an install
    __version__ = "0.5.0"

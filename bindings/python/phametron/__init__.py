"""Python bindings for Phametron.

The package is a thin, dependency-free wrapper over the shared library
``_phametron`` built from the C ABI in ``bindings/python/phametron_capi.h``.
It works with the Python standard library only (ctypes); NumPy arrays can be
obtained by passing the returned lists through ``numpy.asarray``.

Quick start::

    import phametron

    s = phametron.load_session("pulsar.par", "pulsar.tim")
    s.compute_residuals()
    print(s.residuals().mean_us, s.residuals().rms_us)
    result = s.fit()
    print(result.updates, result.uncertainties, result.chi_squared)
    s.write_par("postfit.par")

Set ``PHAMETRON`` to the runtime data tree (the same variable the CLI uses;
``phametron.set_runtime_data(path)`` is a convenience wrapper). Set
``PHAMETRON_PYTHON_LIBRARY`` when loading the shared library from a
non-standard location.
"""

from __future__ import annotations

import ctypes
import json
import os
import shlex
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Union

__all__ = [
    "PhametronError",
    "Parameter",
    "Residuals",
    "DesignMatrix",
    "FitResult",
    "GlobalFitResult",
    "Session",
    "GlobalSession",
    "load_session",
    "load_global_session",
    "list_plugins",
    "set_runtime_data",
    "version",
]

_ERR_LEN = 2048


class PhametronError(RuntimeError):
    """Error raised by the Phametron library."""


def _candidate_libraries() -> List[str]:
    env = os.environ.get("PHAMETRON_PYTHON_LIBRARY") or os.environ.get(
        "PHAMETRON_LIBRARY"
    )
    candidates: List[str] = []
    if env:
        candidates.append(env)
    here = Path(__file__).resolve().parent
    for name in (
        "_phametron.so",
        "_phametron.dylib",
        "_phametron.dll",
        "libphametron_python.so",
        "libphametron_python.dylib",
        "phametron_python.dll",
    ):
        candidates.append(str(here / name))
    return candidates


def _load_library() -> ctypes.CDLL:
    errors: List[str] = []
    for candidate in _candidate_libraries():
        try:
            return ctypes.CDLL(candidate)
        except OSError as exc:
            errors.append(f"{candidate}: {exc}")
    raise PhametronError(
        "cannot load the Phametron Python shared library; build with "
        "-DPHAMETRON_BUILD_PYTHON=ON or set PHAMETRON_PYTHON_LIBRARY. Tried:\n"
        + "\n".join(errors)
    )


_lib = _load_library()

# ctypes signatures.
_lib.pham_session_new.restype = ctypes.c_void_p
_lib.pham_session_new.argtypes = []
_lib.pham_session_free.restype = None
_lib.pham_session_free.argtypes = [ctypes.c_void_p]
_lib.pham_version.restype = ctypes.c_char_p
_lib.pham_version.argtypes = []
_lib.pham_set_runtime_data.restype = None
_lib.pham_set_runtime_data.argtypes = [ctypes.c_char_p]

_lib.pham_session_load_par.restype = ctypes.c_int
_lib.pham_session_load_par.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_load_tim.restype = ctypes.c_int
_lib.pham_session_load_tim.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_open_ephemeris.restype = ctypes.c_int
_lib.pham_session_open_ephemeris.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_compute_residuals.restype = ctypes.c_int
_lib.pham_session_compute_residuals.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_num_toas.restype = ctypes.c_uint32
_lib.pham_session_num_toas.argtypes = [ctypes.c_void_p]
_lib.pham_session_pulsar_name.restype = ctypes.c_char_p
_lib.pham_session_pulsar_name.argtypes = [ctypes.c_void_p]
_lib.pham_session_toa_site.restype = ctypes.c_char_p
_lib.pham_session_toa_site.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_session_get_results.restype = ctypes.c_int
_lib.pham_session_get_results.argtypes = [
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_num_parameters.restype = ctypes.c_uint32
_lib.pham_session_num_parameters.argtypes = [ctypes.c_void_p]
_lib.pham_session_parameter_name.restype = ctypes.c_char_p
_lib.pham_session_parameter_name.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_session_get_parameter.restype = ctypes.c_int
_lib.pham_session_get_parameter.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_set_parameter_value.restype = ctypes.c_int
_lib.pham_session_set_parameter_value.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_double,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_set_parameter_fit_flag.restype = ctypes.c_int
_lib.pham_session_set_parameter_fit_flag.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_set_weighted_fit.restype = ctypes.c_int
_lib.pham_session_set_weighted_fit.argtypes = [
    ctypes.c_void_p,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_clear_fit_flags.restype = None
_lib.pham_session_clear_fit_flags.argtypes = [ctypes.c_void_p]
_lib.pham_session_set_toa_deleted.restype = ctypes.c_int
_lib.pham_session_set_toa_deleted.argtypes = [
    ctypes.c_void_p,
    ctypes.c_uint32,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_build_design.restype = ctypes.c_int
_lib.pham_session_build_design.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_design_shape.restype = ctypes.c_int
_lib.pham_session_design_shape.argtypes = [
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_uint32),
    ctypes.POINTER(ctypes.c_uint32),
    ctypes.POINTER(ctypes.c_uint32),
]
_lib.pham_session_design_label.restype = ctypes.c_char_p
_lib.pham_session_design_label.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_session_design_counter.restype = ctypes.c_int32
_lib.pham_session_design_counter.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_session_get_design_column.restype = ctypes.c_int
_lib.pham_session_get_design_column.argtypes = [
    ctypes.c_void_p,
    ctypes.c_uint32,
    ctypes.POINTER(ctypes.c_double),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_get_design_residuals.restype = ctypes.c_int
_lib.pham_session_get_design_residuals.argtypes = [
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_double),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_get_design_errors.restype = ctypes.c_int
_lib.pham_session_get_design_errors.argtypes = [
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_double),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_fit.restype = ctypes.c_int
_lib.pham_session_fit.argtypes = [
    ctypes.c_void_p,
    ctypes.c_int32,
    ctypes.c_int32,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_fit_gls.restype = ctypes.c_int
_lib.pham_session_fit_gls.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_int32,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_fit_nparams.restype = ctypes.c_uint32
_lib.pham_session_fit_nparams.argtypes = [ctypes.c_void_p]
_lib.pham_session_fit_chi_squared.restype = ctypes.c_double
_lib.pham_session_fit_chi_squared.argtypes = [ctypes.c_void_p]
_lib.pham_session_fit_update.restype = ctypes.c_double
_lib.pham_session_fit_update.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_session_fit_uncertainty.restype = ctypes.c_double
_lib.pham_session_fit_uncertainty.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_session_get_covariance.restype = ctypes.c_int
_lib.pham_session_get_covariance.argtypes = [
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_double),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_write_par.restype = ctypes.c_int
_lib.pham_session_write_par.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_write_residuals.restype = ctypes.c_int
_lib.pham_session_write_residuals.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_write_tim.restype = ctypes.c_int
_lib.pham_session_write_tim.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_write_polyco.restype = ctypes.c_int
_lib.pham_session_write_polyco.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_write_predictor.restype = ctypes.c_int
_lib.pham_session_write_predictor.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_write_side_outputs.restype = ctypes.c_int
_lib.pham_session_write_side_outputs.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]


_lib.pham_session_filter_flags.restype = ctypes.c_int
_lib.pham_session_filter_flags.argtypes = [
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_char_p),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_pass_flags.restype = ctypes.c_int
_lib.pham_session_pass_flags.argtypes = [
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_char_p),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
for _name in (
    "pham_session_delete_file",
    "pham_session_modify_file",
    "pham_session_select_file",
):
    _fn = getattr(_lib, _name)
    _fn.restype = ctypes.c_int
    _fn.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t]
_lib.pham_session_set_dm_file.restype = ctypes.c_int
_lib.pham_session_set_dm_file.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_simulate.restype = ctypes.c_int
_lib.pham_session_simulate.argtypes = [
    ctypes.c_void_p,
    ctypes.c_double,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_set_start_last.restype = ctypes.c_int
_lib.pham_session_set_start_last.argtypes = [
    ctypes.c_void_p,
    ctypes.c_double,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_set_epoch.restype = ctypes.c_int
_lib.pham_session_set_epoch.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_clear_jumps.restype = None
_lib.pham_session_clear_jumps.argtypes = [ctypes.c_void_p]
_lib.pham_session_run_plugin.restype = ctypes.c_int
_lib.pham_session_run_plugin.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.POINTER(ctypes.c_char_p),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_session_run_plugin_ex.restype = ctypes.c_int
_lib.pham_session_run_plugin_ex.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.POINTER(ctypes.c_char_p),
    ctypes.c_uint32,
    ctypes.POINTER(ctypes.c_char_p),
    ctypes.c_uint32,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
    ctypes.POINTER(ctypes.c_size_t),
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_global_session_new.restype = ctypes.c_void_p
_lib.pham_global_session_new.argtypes = []
_lib.pham_global_session_free.restype = None
_lib.pham_global_session_free.argtypes = [ctypes.c_void_p]
_lib.pham_global_session_add_pulsar.restype = ctypes.c_int
_lib.pham_global_session_add_pulsar.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_global_session_load_global_par.restype = ctypes.c_int
_lib.pham_global_session_load_global_par.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_global_session_compute_residuals.restype = ctypes.c_int
_lib.pham_global_session_compute_residuals.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_global_session_fit.restype = ctypes.c_int
_lib.pham_global_session_fit.argtypes = [
    ctypes.c_void_p,
    ctypes.c_int32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_global_session_num_pulsars.restype = ctypes.c_uint32
_lib.pham_global_session_num_pulsars.argtypes = [ctypes.c_void_p]
_lib.pham_global_session_pulsar_name.restype = ctypes.c_char_p
_lib.pham_global_session_pulsar_name.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_global_session_fit_nparams.restype = ctypes.c_uint32
_lib.pham_global_session_fit_nparams.argtypes = [ctypes.c_void_p]
_lib.pham_global_session_fit_label.restype = ctypes.c_char_p
_lib.pham_global_session_fit_label.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_global_session_fit_is_global.restype = ctypes.c_int32
_lib.pham_global_session_fit_is_global.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_global_session_fit_update.restype = ctypes.c_double
_lib.pham_global_session_fit_update.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_global_session_fit_uncertainty.restype = ctypes.c_double
_lib.pham_global_session_fit_uncertainty.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_global_session_fit_chi_squared.restype = ctypes.c_double
_lib.pham_global_session_fit_chi_squared.argtypes = [ctypes.c_void_p]
_lib.pham_global_session_get_covariance.restype = ctypes.c_int
_lib.pham_global_session_get_covariance.argtypes = [
    ctypes.c_void_p,
    ctypes.POINTER(ctypes.c_double),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_global_session_num_parameters.restype = ctypes.c_uint32
_lib.pham_global_session_num_parameters.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_global_session_parameter_name.restype = ctypes.c_char_p
_lib.pham_global_session_parameter_name.argtypes = [
    ctypes.c_void_p,
    ctypes.c_uint32,
    ctypes.c_uint32,
]
_lib.pham_global_session_toa_site.restype = ctypes.c_char_p
_lib.pham_global_session_toa_site.argtypes = [
    ctypes.c_void_p,
    ctypes.c_uint32,
    ctypes.c_uint32,
]
_lib.pham_global_session_get_parameter.restype = ctypes.c_int
_lib.pham_global_session_get_parameter.argtypes = [
    ctypes.c_void_p,
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_global_session_write_par.restype = ctypes.c_int
_lib.pham_global_session_write_par.argtypes = [
    ctypes.c_void_p,
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_global_session_num_toas.restype = ctypes.c_uint32
_lib.pham_global_session_num_toas.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
_lib.pham_global_session_get_results.restype = ctypes.c_int
_lib.pham_global_session_get_results.argtypes = [
    ctypes.c_void_p,
    ctypes.c_uint32,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.c_char_p,
    ctypes.c_size_t,
]
_lib.pham_list_plugins_json.restype = ctypes.c_char_p
_lib.pham_list_plugins_json.argtypes = [
    ctypes.POINTER(ctypes.c_char_p),
    ctypes.c_uint32,
    ctypes.c_char_p,
    ctypes.c_size_t,
]


def _string_array(values: Sequence[str]):
    if not values:
        return None, []
    encoded = [str(v).encode("utf-8") for v in values]
    array = (ctypes.c_char_p * len(encoded))()
    for i, item in enumerate(encoded):
        array[i] = item
    return array, encoded


def _normalize_flag_tokens(tokens: Sequence[Union[str, Sequence[str]]]) -> List[str]:
    result: List[str] = []
    for token in tokens:
        if isinstance(token, (list, tuple)):
            result.extend(str(item) for item in token)
        elif isinstance(token, os.PathLike):
            result.append(os.fspath(token))
        else:
            result.append(str(token))
    if len(result) == 1 and any(ch.isspace() for ch in result[0]):
        return shlex.split(result[0])
    return result


def _error_buffer() -> ctypes.Array:
    return ctypes.create_string_buffer(_ERR_LEN)


def _check(status: int, err: ctypes.Array) -> None:
    if status != 0:
        text = err.value.decode("utf-8", errors="replace")
        raise PhametronError(text or f"Phametron error (status {status})")


def version() -> str:
    """Return the Phametron library version."""
    raw = _lib.pham_version()
    return raw.decode("utf-8") if raw else ""


def set_runtime_data(path: str) -> None:
    """Set the PHAMETRON runtime data root (observatory/clock/ephemeris)."""
    _lib.pham_set_runtime_data(os.fspath(path).encode("utf-8"))


def list_plugins(
    plugin_dirs: Optional[Sequence[str]] = None,
) -> List[Dict[str, Any]]:
    """Return built-in and discoverable runtime analysis plugins."""
    dirs = [os.fspath(directory) for directory in (plugin_dirs or [])]
    array, keep = _string_array(dirs)
    err = _error_buffer()
    raw = _lib.pham_list_plugins_json(array, len(dirs), err, _ERR_LEN)
    if not raw:
        _check(1, err)
        return []
    return json.loads(raw.decode("utf-8"))


@dataclass
class Parameter:
    name: str
    value: float
    uncertainty: float
    fit_flag: int
    is_set: bool
    is_fitted: bool


@dataclass
class Residuals:
    sat_mjd: List[float]
    bat_mjd: List[float]
    residual_seconds: List[float]
    error_seconds: List[float]
    freq_mhz: List[float]
    deleted: List[bool]
    sites: List[str]
    pulsar_name: str = ""

    @property
    def mean_us(self) -> float:
        vals = [r * 1e6 for r, d in zip(self.residual_seconds, self.deleted) if not d]
        return sum(vals) / len(vals) if vals else 0.0

    @property
    def rms_us(self) -> float:
        vals = [r * 1e6 for r, d in zip(self.residual_seconds, self.deleted) if not d]
        if not vals:
            return 0.0
        mean = sum(vals) / len(vals)
        var = sum((v - mean) ** 2 for v in vals) / len(vals)
        return var ** 0.5 if var > 0.0 else 0.0


@dataclass
class DesignMatrix:
    rows: int
    data_rows: int
    columns: List[List[float]]
    labels: List[str]
    counters: List[int]
    residuals: List[float]
    errors: List[float]


@dataclass
class FitResult:
    labels: List[str]
    counters: List[int]
    updates: List[float]
    uncertainties: List[float]
    chi_squared: float
    covariance: Optional[List[List[float]]] = None
    nparams: int = field(init=False)

    def __post_init__(self) -> None:
        self.nparams = len(self.updates)


class Session:
    """One pulsar timing session (model + TOAs + derived fit state)."""

    def __init__(self) -> None:
        self._handle = _lib.pham_session_new()
        if not self._handle:
            raise PhametronError("failed to allocate a Phametron session")

    def close(self) -> None:
        if getattr(self, "_handle", None):
            _lib.pham_session_free(self._handle)
            self._handle = None

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def __enter__(self) -> "Session":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def _require(self) -> ctypes.c_void_p:
        if not getattr(self, "_handle", None):
            raise PhametronError("session is closed")
        return self._handle

    def load_par(self, path: str) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_load_par(
            self._require(), os.fspath(path).encode("utf-8"), err, _ERR_LEN
        )
        _check(status, err)
        return self

    def load_tim(self, path: str, jbo: bool = False) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_load_tim(
            self._require(),
            os.fspath(path).encode("utf-8"),
            1 if jbo else 0,
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return self

    def open_ephemeris(self, override: Optional[str] = None) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_open_ephemeris(
            self._require(),
            None if override is None else os.fspath(override).encode("utf-8"),
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return self

    def compute_residuals(self) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_compute_residuals(self._require(), err, _ERR_LEN)
        _check(status, err)
        return self

    def pulsar_name(self) -> str:
        raw = _lib.pham_session_pulsar_name(self._require())
        return raw.decode("utf-8") if raw else ""

    def residuals(self) -> Residuals:
        handle = self._require()
        n = int(_lib.pham_session_num_toas(handle))
        sat = (ctypes.c_double * n)()
        bat = (ctypes.c_double * n)()
        res = (ctypes.c_double * n)()
        errs = (ctypes.c_double * n)()
        freq = (ctypes.c_double * n)()
        deleted = (ctypes.c_int32 * n)()
        err = _error_buffer()
        status = _lib.pham_session_get_results(
            handle, sat, bat, res, errs, freq, deleted, err, _ERR_LEN
        )
        _check(status, err)
        sites: List[str] = []
        for i in range(n):
            raw = _lib.pham_session_toa_site(handle, i)
            sites.append(raw.decode("utf-8") if raw else "")
        return Residuals(
            sat_mjd=list(sat),
            bat_mjd=list(bat),
            residual_seconds=list(res),
            error_seconds=list(errs),
            freq_mhz=list(freq),
            deleted=[int(v) != 0 for v in deleted],
            sites=sites,
            pulsar_name=self.pulsar_name(),
        )

    def parameters(self) -> Dict[str, Parameter]:
        handle = self._require()
        result: Dict[str, Parameter] = {}
        count = int(_lib.pham_session_num_parameters(handle))
        for i in range(count):
            raw = _lib.pham_session_parameter_name(handle, i)
            if not raw:
                continue
            name = raw.decode("utf-8")
            result[name] = self.parameter(name)
        return result

    def parameter(self, name: str) -> Parameter:
        handle = self._require()
        value = ctypes.c_double()
        uncertainty = ctypes.c_double()
        fit_flag = ctypes.c_int32()
        is_set = ctypes.c_int32()
        is_fitted = ctypes.c_int32()
        err = _error_buffer()
        status = _lib.pham_session_get_parameter(
            handle,
            name.encode("utf-8"),
            ctypes.byref(value),
            ctypes.byref(uncertainty),
            ctypes.byref(fit_flag),
            ctypes.byref(is_set),
            ctypes.byref(is_fitted),
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return Parameter(
            name=name,
            value=value.value,
            uncertainty=uncertainty.value,
            fit_flag=int(fit_flag.value),
            is_set=bool(is_set.value),
            is_fitted=bool(is_fitted.value),
        )

    def set_parameter(
        self,
        name: str,
        value: Optional[float] = None,
        fit: Optional[bool] = None,
    ) -> "Session":
        handle = self._require()
        if value is not None:
            err = _error_buffer()
            status = _lib.pham_session_set_parameter_value(
                handle,
                name.encode("utf-8"),
                float(value),
                err,
                _ERR_LEN,
            )
            _check(status, err)
        if fit is not None:
            err = _error_buffer()
            status = _lib.pham_session_set_parameter_fit_flag(
                handle,
                name.encode("utf-8"),
                1 if bool(fit) else 0,
                err,
                _ERR_LEN,
            )
            _check(status, err)
        return self

    def set_weighted_fit(self, weighted: bool = True) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_set_weighted_fit(
            self._require(), 1 if weighted else 0, err, _ERR_LEN
        )
        _check(status, err)
        return self

    def clear_fit_flags(self) -> "Session":
        _lib.pham_session_clear_fit_flags(self._require())
        return self

    def set_toa_deleted(self, index: int, deleted: bool = True) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_set_toa_deleted(
            self._require(), int(index), 1 if deleted else 0, err, _ERR_LEN
        )
        _check(status, err)
        return self

    def build_design_matrix(self) -> DesignMatrix:
        handle = self._require()
        err = _error_buffer()
        status = _lib.pham_session_build_design(handle, err, _ERR_LEN)
        _check(status, err)
        nrows = ctypes.c_uint32()
        data_rows = ctypes.c_uint32()
        ncols = ctypes.c_uint32()
        status = _lib.pham_session_design_shape(
            handle, ctypes.byref(nrows), ctypes.byref(data_rows), ctypes.byref(ncols)
        )
        if status != 0:
            raise PhametronError("design matrix is not available")
        rows = int(nrows.value)
        n_data = int(data_rows.value)
        cols = int(ncols.value)

        def read_vector(length: int, fn) -> List[float]:
            buf = (ctypes.c_double * length)()
            err_buf = _error_buffer()
            status_buf = fn(handle, buf, length, err_buf, _ERR_LEN)
            _check(status_buf, err_buf)
            return list(buf)

        residuals = read_vector(rows, _lib.pham_session_get_design_residuals)
        errors = read_vector(rows, _lib.pham_session_get_design_errors)
        columns: List[List[float]] = []
        labels: List[str] = []
        counters: List[int] = []
        for j in range(cols):
            buf = (ctypes.c_double * rows)()
            err_buf = _error_buffer()
            status_col = _lib.pham_session_get_design_column(
                handle, j, buf, rows, err_buf, _ERR_LEN
            )
            _check(status_col, err_buf)
            columns.append(list(buf))
            raw_label = _lib.pham_session_design_label(handle, j)
            labels.append(raw_label.decode("utf-8") if raw_label else "")
            counters.append(int(_lib.pham_session_design_counter(handle, j)))
        return DesignMatrix(
            rows=rows,
            data_rows=n_data,
            columns=columns,
            labels=labels,
            counters=counters,
            residuals=residuals,
            errors=errors,
        )

    def fit(
        self,
        method: str = "qr",
        rescale: bool = True,
        apply: bool = True,
    ) -> FitResult:
        method_name = method.lower()
        if method_name not in ("qr", "svd"):
            raise ValueError("method must be 'qr' or 'svd'")
        handle = self._require()
        err = _error_buffer()
        status = _lib.pham_session_fit(
            handle,
            1 if method_name == "svd" else 0,
            1 if rescale else 0,
            1 if apply else 0,
            err,
            _ERR_LEN,
        )
        _check(status, err)
        nparams = int(_lib.pham_session_fit_nparams(handle))
        updates = [float(_lib.pham_session_fit_update(handle, j)) for j in range(nparams)]
        uncertainties = [
            float(_lib.pham_session_fit_uncertainty(handle, j)) for j in range(nparams)
        ]
        labels = [
            (_lib.pham_session_design_label(handle, j) or b"").decode("utf-8")
            for j in range(nparams)
        ]
        counters = [
            int(_lib.pham_session_design_counter(handle, j)) for j in range(nparams)
        ]
        covariance: Optional[List[List[float]]] = None
        if nparams > 0:
            err_cov = _error_buffer()
            flat = (ctypes.c_double * (nparams * nparams))()
            status_cov = _lib.pham_session_get_covariance(
                handle, flat, nparams * nparams, err_cov, _ERR_LEN
            )
            if status_cov == 0:
                covariance = [
                    list(flat[i * nparams : (i + 1) * nparams])
                    for i in range(nparams)
                ]
        chi_squared = float(_lib.pham_session_fit_chi_squared(handle))
        return FitResult(
            labels=labels,
            counters=counters,
            updates=updates,
            uncertainties=uncertainties,
            chi_squared=chi_squared,
            covariance=covariance,
        )

    def fit_gls(
        self,
        covariance_file: str,
        rescale: bool = True,
        apply: bool = True,
    ) -> FitResult:
        """Generalised least squares fit using a -dcf/-chol covariance file."""
        handle = self._require()
        err = _error_buffer()
        status = _lib.pham_session_fit_gls(
            handle,
            os.fspath(covariance_file).encode("utf-8"),
            1 if rescale else 0,
            1 if apply else 0,
            err,
            _ERR_LEN,
        )
        _check(status, err)
        nparams = int(_lib.pham_session_fit_nparams(handle))
        labels: List[str] = []
        counters: List[int] = []
        for j in range(nparams):
            raw = _lib.pham_session_design_label(handle, j)
            labels.append(raw.decode("utf-8") if raw else "")
            counters.append(int(_lib.pham_session_design_counter(handle, j)))
        updates = [
            float(_lib.pham_session_fit_update(handle, j)) for j in range(nparams)
        ]
        uncertainties = [
            float(_lib.pham_session_fit_uncertainty(handle, j))
            for j in range(nparams)
        ]
        covariance: Optional[List[List[float]]] = None
        if nparams > 0:
            err_cov = _error_buffer()
            flat = (ctypes.c_double * (nparams * nparams))()
            status_cov = _lib.pham_session_get_covariance(
                handle, flat, nparams * nparams, err_cov, _ERR_LEN
            )
            if status_cov == 0:
                covariance = [
                    list(flat[i * nparams : (i + 1) * nparams])
                    for i in range(nparams)
                ]
        chi_squared = float(_lib.pham_session_fit_chi_squared(handle))
        return FitResult(
            labels=labels,
            counters=counters,
            updates=updates,
            uncertainties=uncertainties,
            chi_squared=chi_squared,
            covariance=covariance,
        )

    # --- preprocessing (library toa_selection / update_epoch) ------------
    def _token_preprocess(self, fn, tokens: Sequence[object]) -> "Session":
        values = _normalize_flag_tokens(tokens)
        array, keep = _string_array(values)
        err = _error_buffer()
        status = fn(self._require(), array, len(values), err, _ERR_LEN)
        _check(status, err)
        return self

    def filter(self, *tokens: Union[str, Sequence[str]]) -> "Session":
        """Delete TOAs matching any `-flag value` pair (CLI -filter)."""
        return self._token_preprocess(_lib.pham_session_filter_flags, tokens)

    def pass_toas(self, *tokens: Union[str, Sequence[str]]) -> "Session":
        """Keep only TOAs matching one of the `-flag value` pairs (CLI -pass)."""
        return self._token_preprocess(_lib.pham_session_pass_flags, tokens)

    def _path_preprocess(self, fn, path: str) -> "Session":
        err = _error_buffer()
        status = fn(
            self._require(),
            os.fspath(path).encode("utf-8"),
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return self

    def delete_from_file(self, path: str) -> "Session":
        """Delete TOAs listed by SAT MJD in a file (CLI -del)."""
        return self._path_preprocess(_lib.pham_session_delete_file, path)

    def modify_file(self, path: str) -> "Session":
        """Rewrite flags from a modify file (CLI -modify)."""
        return self._path_preprocess(_lib.pham_session_modify_file, path)

    def select_file(self, path: str) -> "Session":
        """Apply a PASS/REJECT selection file (CLI -select)."""
        return self._path_preprocess(_lib.pham_session_select_file, path)

    def set_dm_file(self, path: str, trim_only: bool = False) -> "Session":
        """Apply -setdm: add per-TOA -dm flags / trim from an MJD DM table."""
        err = _error_buffer()
        status = _lib.pham_session_set_dm_file(
            self._require(),
            os.fspath(path).encode("utf-8"),
            1 if trim_only else 0,
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return self

    def simulate(self, amplitude: float) -> "Session":
        """Add amplitude/86400*sin(0.003*SAT) days to every TOA SAT."""
        err = _error_buffer()
        status = _lib.pham_session_simulate(
            self._require(), float(amplitude), err, _ERR_LEN
        )
        _check(status, err)
        return self

    def set_start_last(self, days: float) -> "Session":
        """Set START = last TOA SAT - days (CLI -last)."""
        err = _error_buffer()
        status = _lib.pham_session_set_start_last(
            self._require(), float(days), err, _ERR_LEN
        )
        _check(status, err)
        return self

    def set_epoch(self, spec: str) -> "Session":
        """Re-reference the model: `centre`, `left`, `right` or an MJD."""
        err = _error_buffer()
        status = _lib.pham_session_set_epoch(
            self._require(), str(spec).encode("utf-8"), err, _ERR_LEN
        )
        _check(status, err)
        return self

    def clear_jumps(self) -> "Session":
        """Remove every JUMP from the model (CLI -nojump)."""
        _lib.pham_session_clear_jumps(self._require())
        return self

    # --- plugins ----------------------------------------------------------
    def _run_plugin_common(
        self,
        name: str,
        args: Optional[Sequence[str]],
        output_dir: str,
        plugin_dirs: Optional[Sequence[str]],
        capture: bool,
    ):
        values = [str(arg) for arg in (args or [])]
        array, keep = _string_array(values)
        dirs = [os.fspath(directory) for directory in (plugin_dirs or [])]
        dir_array, keep_dirs = _string_array(dirs)
        err = _error_buffer()
        out_len = ctypes.c_size_t(0)
        if capture:
            capacity = 4 * 1024 * 1024
            buffer = ctypes.create_string_buffer(capacity)
            status = _lib.pham_session_run_plugin_ex(
                self._require(),
                name.encode("utf-8"),
                os.fspath(output_dir).encode("utf-8"),
                array,
                len(values),
                dir_array,
                len(dirs),
                1,
                ctypes.cast(buffer, ctypes.c_char_p),
                capacity,
                ctypes.byref(out_len),
                err,
                _ERR_LEN,
            )
            _check(status, err)
            return buffer.value.decode("utf-8", errors="replace")
        status = _lib.pham_session_run_plugin_ex(
            self._require(),
            name.encode("utf-8"),
            os.fspath(output_dir).encode("utf-8"),
            array,
            len(values),
            dir_array,
            len(dirs),
            0,
            None,
            0,
            ctypes.byref(out_len),
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return None

    def run_plugin(
        self,
        name: str,
        args: Optional[Sequence[str]] = None,
        output_dir: str = ".",
        plugin_dirs: Optional[Sequence[str]] = None,
    ) -> "Session":
        """Run an analysis plugin (built-in name or shared-library path).

        The plugin receives the session's current model/TOA/residual snapshot
        and writes its files into `output_dir`; `args` are raw plugin tokens
        (for example ``["-s", "{SAT} {post}\\n", "-outfile", "out.txt"]``).
        `plugin_dirs` adds search directories (like --plugin-dir).
        """
        self._run_plugin_common(name, args, output_dir, plugin_dirs, False)
        return self

    def run_plugin_capture(
        self,
        name: str,
        args: Optional[Sequence[str]] = None,
        output_dir: str = ".",
        plugin_dirs: Optional[Sequence[str]] = None,
    ) -> str:
        """Like run_plugin, returning the plugin's captured stdout text."""
        return str(
            self._run_plugin_common(name, args, output_dir, plugin_dirs, True)
        )

    def write_par(self, path: str) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_write_par(
            self._require(), os.fspath(path).encode("utf-8"), err, _ERR_LEN
        )
        _check(status, err)
        return self

    def write_residuals(
        self, path: str, classic: bool = True
    ) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_write_residuals(
            self._require(),
            os.fspath(path).encode("utf-8"),
            1 if classic else 0,
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return self

    def write_tim(self, path: str) -> "Session":
        err = _error_buffer()
        status = _lib.pham_session_write_tim(
            self._require(), os.fspath(path).encode("utf-8"), err, _ERR_LEN
        )
        _check(status, err)
        return self

    def write_polyco(
        self,
        spec: str,
        file_prefix: str = "",
        output_dir: Optional[str] = None,
    ) -> "Session":
        """Generate polycos (-polyco \"MJD1 MJD2 NSPAN NCOEFF MAXHA SITE FREQ\")."""
        old_cwd: Optional[str] = None
        if output_dir is not None:
            old_cwd = os.getcwd()
            os.chdir(os.fspath(output_dir))
        try:
            err = _error_buffer()
            status = _lib.pham_session_write_polyco(
                self._require(),
                str(spec).encode("utf-8"),
                str(file_prefix).encode("utf-8"),
                err,
                _ERR_LEN,
            )
            _check(status, err)
        finally:
            if old_cwd is not None:
                os.chdir(old_cwd)
        return self

    def write_predictor(
        self, spec: str, output_dir: Optional[str] = None
    ) -> "Session":
        """Build the 2D Chebyshev predictor and write t2pred.dat."""
        old_cwd: Optional[str] = None
        if output_dir is not None:
            old_cwd = os.getcwd()
            os.chdir(os.fspath(output_dir))
        try:
            err = _error_buffer()
            status = _lib.pham_session_write_predictor(
                self._require(),
                str(spec).encode("utf-8"),
                err,
                _ERR_LEN,
            )
            _check(status, err)
        finally:
            if old_cwd is not None:
                os.chdir(old_cwd)
        return self

    def write_side_outputs(self, output_dir: Optional[str] = None) -> "Session":
        old_cwd: Optional[str] = None
        if output_dir is not None:
            old_cwd = os.getcwd()
            os.chdir(os.fspath(output_dir))
        try:
            err = _error_buffer()
            status = _lib.pham_session_write_side_outputs(
                self._require(), err, _ERR_LEN
            )
            _check(status, err)
        finally:
            if old_cwd is not None:
                os.chdir(old_cwd)
        return self


@dataclass
class GlobalFitResult:
    labels: List[str]
    is_global: List[bool]
    updates: List[float]
    uncertainties: List[float]
    chi_squared: float
    covariance: Optional[List[List[float]]] = None
    nparams: int = field(init=False)

    def __post_init__(self) -> None:
        self.nparams = len(self.labels)


class GlobalSession:
    """Multi-pulsar global fit session (-global semantics)."""

    def __init__(self) -> None:
        self._handle = _lib.pham_global_session_new()
        if not self._handle:
            raise PhametronError("failed to allocate a Phametron global session")

    def close(self) -> None:
        if getattr(self, "_handle", None):
            _lib.pham_global_session_free(self._handle)
            self._handle = None

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def __enter__(self) -> "GlobalSession":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def _require(self) -> ctypes.c_void_p:
        if not getattr(self, "_handle", None):
            raise PhametronError("global session is closed")
        return self._handle

    def add_pulsar(self, par_path: str, tim_path: str) -> "GlobalSession":
        err = _error_buffer()
        status = _lib.pham_global_session_add_pulsar(
            self._require(),
            os.fspath(par_path).encode("utf-8"),
            os.fspath(tim_path).encode("utf-8"),
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return self

    def load_global_par(self, path: str) -> "GlobalSession":
        err = _error_buffer()
        status = _lib.pham_global_session_load_global_par(
            self._require(), os.fspath(path).encode("utf-8"), err, _ERR_LEN
        )
        _check(status, err)
        return self

    def compute_residuals(self) -> "GlobalSession":
        err = _error_buffer()
        status = _lib.pham_global_session_compute_residuals(
            self._require(), err, _ERR_LEN
        )
        _check(status, err)
        return self

    def num_pulsars(self) -> int:
        return int(_lib.pham_global_session_num_pulsars(self._require()))

    def pulsar_name(self, index: int) -> str:
        raw = _lib.pham_global_session_pulsar_name(self._require(), int(index))
        return raw.decode("utf-8") if raw else ""

    def fit(self, rescale: bool = True) -> GlobalFitResult:
        handle = self._require()
        err = _error_buffer()
        status = _lib.pham_global_session_fit(
            handle, 1 if rescale else 0, err, _ERR_LEN
        )
        _check(status, err)
        nparams = int(_lib.pham_global_session_fit_nparams(handle))
        labels: List[str] = []
        is_global: List[bool] = []
        updates: List[float] = []
        uncertainties: List[float] = []
        for j in range(nparams):
            raw = _lib.pham_global_session_fit_label(handle, j)
            labels.append(raw.decode("utf-8") if raw else "")
            is_global.append(
                bool(_lib.pham_global_session_fit_is_global(handle, j))
            )
            updates.append(
                float(_lib.pham_global_session_fit_update(handle, j))
            )
            uncertainties.append(
                float(_lib.pham_global_session_fit_uncertainty(handle, j))
            )
        covariance: Optional[List[List[float]]] = None
        if nparams > 0:
            err_cov = _error_buffer()
            flat = (ctypes.c_double * (nparams * nparams))()
            status_cov = _lib.pham_global_session_get_covariance(
                handle, flat, nparams * nparams, err_cov, _ERR_LEN
            )
            if status_cov == 0:
                covariance = [
                    list(flat[i * nparams : (i + 1) * nparams])
                    for i in range(nparams)
                ]
        return GlobalFitResult(
            labels=labels,
            is_global=is_global,
            updates=updates,
            uncertainties=uncertainties,
            chi_squared=float(_lib.pham_global_session_fit_chi_squared(handle)),
            covariance=covariance,
        )

    def parameter(self, index: int, name: str) -> Parameter:
        handle = self._require()
        value = ctypes.c_double()
        uncertainty = ctypes.c_double()
        fit_flag = ctypes.c_int32()
        is_set = ctypes.c_int32()
        is_fitted = ctypes.c_int32()
        err = _error_buffer()
        status = _lib.pham_global_session_get_parameter(
            handle,
            int(index),
            name.encode("utf-8"),
            ctypes.byref(value),
            ctypes.byref(uncertainty),
            ctypes.byref(fit_flag),
            ctypes.byref(is_set),
            ctypes.byref(is_fitted),
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return Parameter(
            name=name,
            value=value.value,
            uncertainty=uncertainty.value,
            fit_flag=int(fit_flag.value),
            is_set=bool(is_set.value),
            is_fitted=bool(is_fitted.value),
        )

    def parameters(self, index: int) -> Dict[str, Parameter]:
        handle = self._require()
        result: Dict[str, Parameter] = {}
        count = int(_lib.pham_global_session_num_parameters(handle, int(index)))
        for i in range(count):
            raw = _lib.pham_global_session_parameter_name(
                handle, int(index), i
            )
            if not raw:
                continue
            name = raw.decode("utf-8")
            result[name] = self.parameter(index, name)
        return result

    def residuals(self, index: int) -> Residuals:
        handle = self._require()
        n = int(_lib.pham_global_session_num_toas(handle, int(index)))
        sat = (ctypes.c_double * n)()
        bat = (ctypes.c_double * n)()
        res = (ctypes.c_double * n)()
        errs = (ctypes.c_double * n)()
        freq = (ctypes.c_double * n)()
        deleted = (ctypes.c_int32 * n)()
        err = _error_buffer()
        status = _lib.pham_global_session_get_results(
            handle,
            int(index),
            sat,
            bat,
            res,
            errs,
            freq,
            deleted,
            err,
            _ERR_LEN,
        )
        _check(status, err)
        sites: List[str] = []
        for i in range(n):
            raw = _lib.pham_global_session_toa_site(handle, int(index), i)
            sites.append(raw.decode("utf-8") if raw else "")
        return Residuals(
            sat_mjd=list(sat),
            bat_mjd=list(bat),
            residual_seconds=list(res),
            error_seconds=list(errs),
            freq_mhz=list(freq),
            deleted=[int(v) != 0 for v in deleted],
            sites=sites,
            pulsar_name=self.pulsar_name(index),
        )

    def write_par(self, index: int, path: str) -> "GlobalSession":
        err = _error_buffer()
        status = _lib.pham_global_session_write_par(
            self._require(),
            int(index),
            os.fspath(path).encode("utf-8"),
            err,
            _ERR_LEN,
        )
        _check(status, err)
        return self


def load_session(
    par_path: str,
    tim_path: Optional[str] = None,
    ephemeris: Optional[str] = None,
    jbo: bool = False,
) -> Session:
    """Create a session, load par/tim and optionally open an ephemeris."""
    session = Session()
    try:
        session.load_par(par_path)
        if tim_path is not None:
            session.load_tim(tim_path, jbo=jbo)
        if ephemeris is not None:
            session.open_ephemeris(ephemeris)
    except Exception:
        session.close()
        raise
    return session


def load_global_session(
    pulsars: Sequence[Sequence[str]],
    global_par: Optional[str] = None,
) -> GlobalSession:
    """Create a global session from (par, tim) pairs and an optional global par."""
    session = GlobalSession()
    try:
        for par_path, tim_path in pulsars:
            session.add_pulsar(par_path, tim_path)
        if global_par is not None:
            session.load_global_par(global_par)
    except Exception:
        session.close()
        raise
    return session

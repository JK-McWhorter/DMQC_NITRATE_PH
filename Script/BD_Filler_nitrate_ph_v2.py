#!/usr/bin/env python3
# coding: utf-8

# ==============================================================================
# SECTION 1: Library Imports & Global Constants
# ==============================================================================
import datetime
import gc
import glob
import os
import re
import shutil
import traceback
from datetime import datetime as dt, timezone

import matplotlib
matplotlib.use("Agg")  # Headless cluster/server backend
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1 import make_axes_locatable
import netCDF4 as nc
import numpy as np
import pandas as pd
from PIL import Image
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy.interpolate import griddata

try:
    import config
    TEXT_COLOR = getattr(config, "text_color", "#2c3e50")
    BG_COLOR = getattr(config, "background_color", "#ffffff")
except ImportError:
    TEXT_COLOR = "#2c3e50"
    BG_COLOR = "#ffffff"

FLOAT_TYPES = {
    4903622: "aoml_apex",
    2904010: "aoml_apex",
    2904011: "aoml_apex",
    # 4903624 excluded from analysis
    # 4903625: "aoml_apex",
    4903904: "aoml_navis",
    6999992: "aoml_navis",
    # 7902327: "aoml_navis",
    # 3902693: "aoml_apex",
    # 1902800: "aoml_apex",
    7901009: "aoml_navis",
    # 4903910: "aoml_apex",
    # 4903911: "aoml_apex",
    # 5907206: "aoml_apex",
}

WMO_FLOAT_IDS = list(FLOAT_TYPES.keys())

# Strictly restrict DMQC modifications to NITRATE and PH_IN_SITU_TOTAL
DMQC_TARGET_PARAMS = ("NITRATE", "PH_IN_SITU_TOTAL")

BIO_OPTICAL_PARAMS = ("CHLA", "BBP700", "CHLA_FLUORESCENCE", "FLUORESCENCE_CHLA")

# Prefixes of non-target BGC sensors protected and verified untouched between input B-file and output BD-file
PROTECTED_BGC_PREFIXES = (
    "DOXY",
    "CHLA",
    "BBP700",
    "FLUORESCENCE_CHLA",
    "CHLA_FLUORESCENCE",
    "TEMP_DOXY",
    "TPHASE_DOXY",
    "RPHASE_DOXY",
    "PHASE_DELAY_DOXY",
    "FREQUENCY_DOXY",
    "PROFILE_DOXY_QC",
    "PROFILE_BBP700_QC",
)
UNTOUCHED_BGC_PREFIXES = PROTECTED_BGC_PREFIXES

# Explicit QC variable names for CHLA, BBP700, and CHLA_FLUORESCENCE (including FLUORESCENCE_CHLA alias)
PROTECTED_QC_VAR_NAMES = {
    "CHLA_QC",
    "CHLA_ADJUSTED_QC",
    "BBP700_QC",
    "BBP700_ADJUSTED_QC",
    "PROFILE_BBP700_QC",
    "CHLA_FLUORESCENCE_QC",
    "CHLA_FLUORESCENCE_ADJUSTED_QC",
    "FLUORESCENCE_CHLA_QC",
    "FLUORESCENCE_CHLA_ADJUSTED_QC",
}

# Profile QC variables repaired when unused/unpopulated on a profile slice (e.g. PROFILE_CHLA_QC[2] -> ' ')
REPAIRABLE_BLANK_PROFILE_QC_VARS = (
    "PROFILE_CHLA_QC",
    "PROFILE_CHLA_FLUORESCENCE_QC",
    "PROFILE_FLUORESCENCE_CHLA_QC",
)

# Central storage location for input B-files
INPUT_STORAGE_DIR = "/data/a1/ARGO_DELAY/DMQC_BGC/storage/"

# Output destination base directory & dynamic date-stamped folder (MMDDYYYY)
BASE_OUTPUT_DIR = "/data/a1/ARGO_DELAY/DMQC_BGC/BDfiller_NITRATE_PH/"
TODAY_FOLDER_STR = dt.now().strftime("%m%d%Y")
OUTPUT_PLOTS_CSV_DIR = os.path.join(BASE_OUTPUT_DIR, f"BD_Output_Plots_{TODAY_FOLDER_STR}")
os.makedirs(OUTPUT_PLOTS_CSV_DIR, exist_ok=True)

comment_dmqc_operator_bgc = (
    "PRIMARY | https://orcid.org/0000-0003-1297-6599 | Jennifer McWhorter, NOAA/AOML"
)
history_institution = "AO"

# NITRATE & PH_IN_SITU_TOTAL Scientific Calibration Metadata (SAGE v2 & Maurer et al., 2021)
NITRATE_Adjusted_ERROR_est_default = 0.50
PH_IN_SITU_TOTAL_Adjusted_ERROR_est_default = 0.007

scientific_calibration_equation_NITRATE = (
    "NITRATE_ADJUSTED = (NITRATE_GAIN * NITRATE) + NITRATE_OFFSET + (NITRATE_DRIFT * delta_years)"
)
scientific_calibration_comment_NITRATE = (
    "NITRATE delayed-mode adjustment computed with SAGE v2 per-cycle gain, offset, and drift "
    "following BGC-Argo Nitrate Cookbook and Maurer et al. (2021, https://doi.org/10.3389/fmars.2021.683207)"
)

scientific_calibration_equation_PH_IN_SITU_TOTAL = (
    "PH_IN_SITU_TOTAL_ADJUSTED = (PH_IN_SITU_TOTAL_GAIN * PH_IN_SITU_TOTAL) "
    "+ PH_IN_SITU_TOTAL_OFFSET + (PH_IN_SITU_TOTAL_DRIFT * delta_years)"
)
scientific_calibration_comment_PH_IN_SITU_TOTAL = (
    "PH_IN_SITU_TOTAL delayed-mode adjustment computed with SAGE v2 per-cycle gain, offset, and drift "
    "following BGC-Argo PH_IN_SITU_TOTAL Cookbook and Maurer et al. (2021, https://doi.org/10.3389/fmars.2021.683207)"
)

scientific_calibration_comment_BROKEN = (
    "Sensor failure / broken sensor or uncalibrated cycle - data flagged bad or missing (Argo BGC QC Manual)"
)
scientific_calibration_equation_BROKEN = "Not applicable"
scientific_calibration_coefficient_BROKEN = "Not applicable"

# Valid ranges managed by this script (strictly NITRATE and PH_IN_SITU_TOTAL)
ARGO_VALID_RANGES = {
    "HUMIDITY_NITRATE": (0.0, 100.0),
    "NITRATE": (-5.0, 100.0),
    "NITRATE_ADJUSTED": (-5.0, 100.0),
    "PH_IN_SITU_TOTAL": (6.5, 9.0),
    "PH_IN_SITU_TOTAL_ADJUSTED": (6.5, 9.0),
}

# Only strip forbidden valid_min/valid_max from NITRATE / PH_IN_SITU_TOTAL auxiliary/error variables
FORBIDDEN_ATTR_TARGET_PREFIXES = ("NITRATE_", "PH_IN_SITU_TOTAL_")

VALID_QC_CHARS = {"0", "1", "2", "3", "4", "5", "8", "9"}
VALID_DATA_MODES = {"R", "A", "D"}
MISSING_VAL = 99999.0

CSV_COL_MAP = {
    "NITRATE": ["NITRATE_FINAL", "NITRATE_ADJUSTED"],
    "PH_IN_SITU_TOTAL": ["PH_IN_SITU_TOTAL_FINAL", "PH_IN_SITU_TOTAL_ADJUSTED"],
}

# CSV header standardization map
CSV_HEADER_RENAME_MAP = {
    "PH_FINAL": "PH_IN_SITU_TOTAL_FINAL",
    "PH_FINAL_QC": "PH_IN_SITU_TOTAL_FINAL_QC",
    "PH_FINAL_ERROR": "PH_IN_SITU_TOTAL_FINAL_ERROR",
    "PH_GAIN": "PH_IN_SITU_TOTAL_GAIN",
    "PH_OFFSET": "PH_IN_SITU_TOTAL_OFFSET",
    "PH_DRIFT": "PH_IN_SITU_TOTAL_DRIFT",
}


def is_protected_bgc_var(var_name):
    """Returns True for any variable belonging to protected non-target BGC sensors."""
    return bool(var_name) and str(var_name).startswith(PROTECTED_BGC_PREFIXES)


def is_protected_qc_var(var_name):
    """Returns True for protected QC fields of CHLA, BBP700, or CHLA_FLUORESCENCE."""
    if not var_name:
        return False
    s = str(var_name)
    if s in REPAIRABLE_BLANK_PROFILE_QC_VARS:
        return False
    if s in PROTECTED_QC_VAR_NAMES:
        return True
    return s.startswith(("CHLA_", "BBP700_", "CHLA_FLUORESCENCE_", "FLUORESCENCE_CHLA_")) and s.endswith("_QC")


def capture_protected_qc_snapshots(ds):
    """Captures exact byte/value copies of protected QC variables before BD-filler edits."""
    ds.set_auto_mask(False)
    snapshots = {}
    for vname, var in ds.variables.items():
        if is_protected_qc_var(vname):
            var.set_auto_mask(False)
            snapshots[vname] = np.array(var[:], copy=True)
    return snapshots


def restore_protected_qc_snapshots(ds, snapshots):
    """Restores protected QC variables byte-for-byte if any step altered them."""
    if not snapshots:
        return
    ds.set_auto_mask(False)
    for vname, orig_arr in snapshots.items():
        if vname not in ds.variables:
            continue
        var = ds.variables[vname]
        var.set_auto_mask(False)
        cur_arr = np.array(var[:], copy=True)
        if cur_arr.shape == orig_arr.shape and not np.array_equal(cur_arr, orig_arr):
            var[:] = orig_arr


def standardize_csv_headers(df_bio, csv_path=None, overwrite_csv=False):
    """
    Renames legacy PH_* CSV headers to PH_IN_SITU_TOTAL_* in memory.
    Only overwrites the CSV on disk if overwrite_csv=True is explicitly requested.
    """
    df_bio.columns = [str(c).strip() for c in df_bio.columns]
    rename_needed = {
        old: new
        for old, new in CSV_HEADER_RENAME_MAP.items()
        if old in df_bio.columns and new not in df_bio.columns
    }
    if rename_needed:
        df_bio = df_bio.rename(columns=rename_needed)
        if overwrite_csv and csv_path and os.path.exists(csv_path):
            try:
                df_bio.to_csv(csv_path, index=False)
                print(f"Standardized CSV headers in {csv_path}: {rename_needed}")
            except OSError as exc:
                print(f"Warning: Could not overwrite CSV headers in {csv_path}: {exc}")
    return df_bio


def is_missing_value(val):
    if val is None or pd.isna(val):
        return True
    try:
        f = float(val)
        return np.isnan(f) or np.isinf(f) or f == -99999.0 or f == 99999.0
    except (ValueError, TypeError):
        return False


def _decode_qc_char(qval):
    if qval is None or np.ma.is_masked(qval):
        return " "
    if isinstance(qval, (bytes, np.bytes_)):
        return qval.decode("utf-8", errors="ignore")
    return str(qval)


def _decode_char_array_to_str(char_arr):
    if char_arr is None:
        return ""
    if hasattr(char_arr, "filled"):
        char_arr = char_arr.filled(b" ")
    return "".join([
        (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
        for c in np.ravel(char_arr)
    ]).strip()


def _get_raw_val_and_qc(ds, raw_candidates, iprof, level_idx):
    """Returns (raw_val, raw_qc_char) for the first matching raw variable in raw_candidates."""
    for vname in raw_candidates:
        if vname in ds.variables:
            v = ds.variables[vname]
            fill_v = getattr(v, "_FillValue", MISSING_VAL)
            val = v[iprof, level_idx] if v.ndim > 1 else v[level_idx]
            if np.ma.is_masked(val) or is_missing_value(val) or val == fill_v:
                val_f = np.nan
            else:
                val_f = float(val)

            qc_char = "9"
            qc_name = f"{vname}_QC"
            if qc_name in ds.variables:
                qv = ds.variables[qc_name]
                qval = qv[iprof, level_idx] if qv.ndim > 1 else qv[level_idx]
                qstr = _decode_qc_char(qval)
                if qstr == " ":
                    qc_char = " "
                elif qstr.strip() in VALID_QC_CHARS:
                    qc_char = qstr.strip()
            return val_f, qc_char
    return np.nan, "9"


def _is_raw_level_missing(ds, raw_candidates, iprof, level_idx):
    """
    Per Argo GDAC format checker rules: a raw measurement is missing if and only if
    the raw value is FillValue/NaN OR <PARAM>_QC is '9' (or blank padding).
    """
    raw_val, raw_qc = _get_raw_val_and_qc(ds, raw_candidates, iprof, level_idx)
    return np.isnan(raw_val) or raw_qc.strip() in ["", "9"]


def _get_param_active_max_level(ds, raw_candidates, iprof):
    """
    Finds the highest level index k where <PARAM>_QC is non-blank (i.e. not end-of-profile padding).
    Returns -1 if all levels are blank padding.
    """
    n_levels = ds.dimensions["N_LEVELS"].size
    for vname in raw_candidates:
        qc_name = f"{vname}_QC"
        if qc_name in ds.variables:
            qv = ds.variables[qc_name]
            qarr = qv[iprof, :] if qv.ndim > 1 else qv[:]
            if hasattr(qarr, "filled"):
                qarr = qarr.filled(b" ")
            non_blank = [idx for idx in range(min(n_levels, len(qarr))) if _decode_qc_char(qarr[idx]) != " "]
            if non_blank:
                return non_blank[-1]
        if vname in ds.variables:
            v = ds.variables[vname]
            arr = v[iprof, :] if v.ndim > 1 else v[:]
            vals = arr.filled(MISSING_VAL) if hasattr(arr, "filled") else np.array(arr)
            valid_idx = np.where(~np.isnan(vals) & (vals != MISSING_VAL) & (vals != 99999.0) & (vals != -99999.0))[0]
            if len(valid_idx) > 0:
                return int(valid_idx[-1])
    return -1


# ==============================================================================
# SECTION 2: Architecture & NetCDF Helper Functions (NITRATE & PH_IN_SITU_TOTAL + Repairs)
# ==============================================================================

def safe_rename(from_file, to_file):
    gc.collect()
    try:
        os.replace(from_file, to_file)
    except OSError:
        shutil.copyfile(from_file, to_file)
        os.remove(from_file)


def _slice_has_any_valid_float_values(var, iprof):
    if var is None or iprof is None:
        return False
    fill_v = getattr(var, "_FillValue", MISSING_VAL)
    if var.ndim > 1:
        if iprof >= var.shape[0]:
            return False
        sl = var[iprof, :]
    elif var.ndim == 1:
        if iprof != 0:
            return False
        sl = var[:]
    else:
        return False

    if var.dtype.kind not in ("f", "i", "u"):
        for item in np.ravel(sl):
            s = _decode_qc_char(item).strip()
            if s in VALID_QC_CHARS and s != "9":
                return True
        return False

    vals = sl.filled(np.nan) if hasattr(sl, "filled") else np.array(sl, dtype="float32")
    vals = np.array(vals, dtype="float32")
    valid = (
        (~np.isnan(vals))
        & (vals != fill_v)
        & (vals != MISSING_VAL)
        & (vals != 99999.0)
        & (vals != -99999.0)
    )
    return bool(valid.any())


def repair_chla_profile_qc_blank_profiles(ds):
    """
    Repairs PROFILE_CHLA_QC, PROFILE_CHLA_FLUORESCENCE_QC, and PROFILE_FLUORESCENCE_CHLA_QC
    to ' ' on any N_PROF slice where the corresponding CHLA / fluorescence parameter is not
    listed in STATION_PARAMETERS and has no valid measurements (e.g., BD2904011_064.nc
    where PROFILE_CHLA_QC[2] = 'F' was expected to be ' ').
    """
    ds.set_auto_mask(False)
    try:
        if "N_PROF" not in ds.dimensions:
            return
        n_prof = ds.dimensions["N_PROF"].size

        mapping = [
            ("PROFILE_CHLA_QC", ["CHLA"]),
            ("PROFILE_CHLA_FLUORESCENCE_QC", ["CHLA_FLUORESCENCE", "FLUORESCENCE_CHLA"]),
            ("PROFILE_FLUORESCENCE_CHLA_QC", ["FLUORESCENCE_CHLA", "CHLA_FLUORESCENCE"]),
        ]

        for qvar_name, param_bases in mapping:
            if qvar_name not in ds.variables:
                continue
            qvar = ds.variables[qvar_name]
            qvar.set_auto_mask(False)
            blank_bytes = b" " if qvar.dtype.kind == "S" else " "

            for iprof in range(n_prof):
                prof_params = get_station_parameters_for_profile(ds, iprof) if "STATION_PARAMETERS" in ds.variables else []
                in_station_params = any(p in param_bases for p in prof_params)

                has_data = False
                for b in param_bases:
                    for cand in (b, f"{b}_ADJUSTED"):
                        if cand in ds.variables and _slice_has_any_valid_float_values(ds.variables[cand], iprof):
                            has_data = True
                            break
                    if has_data:
                        break

                if not in_station_params and not has_data:
                    if qvar.ndim == 1:
                        qvar[iprof] = blank_bytes
                    elif qvar.ndim == 2:
                        qvar[iprof, :] = blank_bytes
    finally:
        ds.set_auto_mask(True)


def ensure_station_parameters_complete(nc_path, detected_ph_in_situ_total_profs=None):
    """
    Ensures STATION_PARAMETERS includes any parameter that has numeric data or
    non-missing QC flags on a given N_PROF (such as NITRATE, UV_INTENSITY_NITRATE,
    MOLAR_NITRATE, FIT_ERROR_NITRATE on BD4903622_189.nc N_PROF=2, or PH_IN_SITU_TOTAL
    on its detected N_PROF), expanding N_PARAM and aligned N_PARAM arrays if needed
    while preserving existing entries.
    """
    ds = nc.Dataset(nc_path, "r")
    ds.set_auto_mask(False)
    try:
        if "N_PARAM" not in ds.dimensions or "STATION_PARAMETERS" not in ds.variables:
            return

        n_prof = ds.dimensions["N_PROF"].size
        old_n_param = ds.dimensions["N_PARAM"].size
        str_len = ds.variables["STATION_PARAMETERS"].shape[-1]

        sp_raw = ds.variables["STATION_PARAMETERS"][:]
        per_prof_params = []
        changed = False

        candidate_data_params = [
            "NITRATE",
            "UV_INTENSITY_NITRATE",
            "MOLAR_NITRATE",
            "FIT_ERROR_NITRATE",
            "PH_IN_SITU_TOTAL",
        ]

        for iprof in range(n_prof):
            existing = []
            for j in range(old_n_param):
                p_str = _decode_char_array_to_str(sp_raw[iprof, j])
                if p_str:
                    existing.append(p_str)

            for cand in candidate_data_params:
                if cand in existing:
                    continue
                has_cand = False
                for vname in (cand, f"{cand}_ADJUSTED", f"{cand}_ADJUSTED_ERROR"):
                    if vname in ds.variables and _slice_has_any_valid_float_values(ds.variables[vname], iprof):
                        has_cand = True
                        break
                if not has_cand:
                    for qname in (f"{cand}_QC", f"{cand}_ADJUSTED_QC"):
                        if qname in ds.variables and _slice_has_non_missing_values(ds.variables[qname], iprof):
                            has_cand = True
                            break
                if not has_cand and cand == "PH_IN_SITU_TOTAL" and detected_ph_in_situ_total_profs:
                    if iprof in detected_ph_in_situ_total_profs and (
                        "PH_IN_SITU_TOTAL" in ds.variables or "PH_IN_SITU_TOTAL_ADJUSTED" in ds.variables
                    ):
                        has_cand = True
                if has_cand:
                    existing.append(cand)
                    changed = True

            per_prof_params.append(existing)

        new_n_param = max(1, old_n_param, max((len(u) for u in per_prof_params), default=1))
        if not changed and new_n_param == old_n_param:
            return

        tmp_expand = f"{nc_path}.sp_fix.tmp"
        out = nc.Dataset(tmp_expand, "w", format=ds.data_model)
        out.set_auto_mask(False)
        try:
            for attr in ds.ncattrs():
                out.setncattr(attr, ds.getncattr(attr))
            for dname, dim in ds.dimensions.items():
                if dname == "N_PARAM":
                    out.createDimension(dname, new_n_param)
                else:
                    out.createDimension(dname, None if dim.isunlimited() else dim.size)

            for vname, var in ds.variables.items():
                fill_val = getattr(var, "_FillValue", None)
                kwargs = {"fill_value": fill_val} if fill_val is not None else {}
                out_var = out.createVariable(vname, var.datatype, var.dimensions, **kwargs)
                out_var.set_auto_mask(False)
                for attr in var.ncattrs():
                    if attr != "_FillValue":
                        out_var.setncattr(attr, var.getncattr(attr))

                var.set_auto_mask(False)
                data = np.array(var[:], copy=True)

                if vname == "STATION_PARAMETERS":
                    sp_new = np.full((n_prof, new_n_param, str_len), b" ", dtype="|S1")
                    for iprof in range(n_prof):
                        for j_new, p_name in enumerate(per_prof_params[iprof][:new_n_param]):
                            padded = p_name.ljust(str_len)[:str_len].encode("utf-8")
                            sp_new[iprof, j_new, :] = np.frombuffer(padded, dtype="|S1")
                    out_var[:] = sp_new
                    continue

                if "N_PARAM" not in var.dimensions:
                    out_var[:] = data.astype(var.dtype) if data.dtype.kind == "S" else data
                    continue

                param_axis = var.dimensions.index("N_PARAM")
                new_shape = list(data.shape)
                new_shape[param_axis] = new_n_param
                if data.dtype.kind == "S":
                    new_data = np.full(new_shape, b" ", dtype=var.dtype)
                else:
                    fval = fill_val if fill_val is not None else MISSING_VAL
                    new_data = np.full(new_shape, fval, dtype=data.dtype)

                copy_len = min(old_n_param, new_n_param)
                src_idx = [slice(None)] * data.ndim
                dst_idx = [slice(None)] * data.ndim
                src_idx[param_axis] = slice(0, copy_len)
                dst_idx[param_axis] = slice(0, copy_len)
                new_data[tuple(dst_idx)] = data[tuple(src_idx)]
                out_var[:] = new_data

            out.sync()
        finally:
            out.close()
    finally:
        ds.close()

    if os.path.exists(tmp_expand):
        safe_rename(tmp_expand, nc_path)


def compact_station_parameters_and_nparam(nc_path):
    """
    Left-aligns STATION_PARAMETERS and shrinks oversized N_PARAM while copying all
    variables with auto_mask disabled on both input and output datasets and variables.
    """
    ds = nc.Dataset(nc_path, "r")
    ds.set_auto_mask(False)
    try:
        if "N_PARAM" not in ds.dimensions or "STATION_PARAMETERS" not in ds.variables:
            return

        n_prof = ds.dimensions["N_PROF"].size
        old_n_param = ds.dimensions["N_PARAM"].size

        sp_raw = ds.variables["STATION_PARAMETERS"][:]
        per_prof_indices = []
        has_internal_gaps = False

        for iprof in range(n_prof):
            used_j = []
            seen_blank = False
            for j in range(old_n_param):
                p_str = "".join([
                    (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                    for c in sp_raw[iprof, j]
                ]).strip()
                if p_str:
                    if seen_blank:
                        has_internal_gaps = True
                    used_j.append((j, p_str))
                else:
                    seen_blank = True
            per_prof_indices.append(used_j)

        new_n_param = max(1, max((len(u) for u in per_prof_indices), default=1))

        if new_n_param == old_n_param and not has_internal_gaps:
            return

        tmp_compact = f"{nc_path}.compact.tmp"
        out = nc.Dataset(tmp_compact, "w", format=ds.data_model)
        out.set_auto_mask(False)

        try:
            for attr in ds.ncattrs():
                out.setncattr(attr, ds.getncattr(attr))

            for dname, dim in ds.dimensions.items():
                if dname == "N_PARAM":
                    out.createDimension(dname, new_n_param)
                else:
                    out.createDimension(dname, None if dim.isunlimited() else dim.size)

            for vname, var in ds.variables.items():
                fill_val = getattr(var, "_FillValue", None)
                kwargs = {"fill_value": fill_val} if fill_val is not None else {}

                out_var = out.createVariable(vname, var.datatype, var.dimensions, **kwargs)
                out_var.set_auto_mask(False)
                for attr in var.ncattrs():
                    if attr != "_FillValue":
                        out_var.setncattr(attr, var.getncattr(attr))

                var.set_auto_mask(False)
                data = np.array(var[:], copy=True)

                if "N_PARAM" not in var.dimensions:
                    if data.dtype.kind == "S" and data.ndim >= 1:
                        out_var[:] = data.astype(var.dtype)
                    else:
                        out_var[:] = data
                    continue

                param_axis = var.dimensions.index("N_PARAM")
                prof_axis = var.dimensions.index("N_PROF") if "N_PROF" in var.dimensions else None

                new_shape = list(data.shape)
                new_shape[param_axis] = new_n_param
                if data.dtype.kind == "S":
                    new_data = np.full(new_shape, b" ", dtype=var.dtype)
                else:
                    fval = fill_val if fill_val is not None else MISSING_VAL
                    new_data = np.full(new_shape, fval, dtype=data.dtype)

                if prof_axis is not None:
                    for iprof in range(n_prof):
                        for new_j, (old_j, _) in enumerate(per_prof_indices[iprof]):
                            src_idx = [slice(None)] * data.ndim
                            dst_idx = [slice(None)] * data.ndim
                            src_idx[prof_axis] = iprof
                            src_idx[param_axis] = old_j
                            dst_idx[prof_axis] = iprof
                            dst_idx[param_axis] = new_j
                            new_data[tuple(dst_idx)] = data[tuple(src_idx)]
                else:
                    copy_len = min(old_n_param, new_n_param)
                    src_idx = [slice(None)] * data.ndim
                    dst_idx = [slice(None)] * data.ndim
                    src_idx[param_axis] = slice(0, copy_len)
                    dst_idx[param_axis] = slice(0, copy_len)
                    new_data[tuple(dst_idx)] = data[tuple(src_idx)]

                out_var[:] = new_data

            out.sync()
        finally:
            out.close()
    finally:
        ds.close()

    if os.path.exists(tmp_compact):
        safe_rename(tmp_compact, nc_path)


def is_broken_ph_in_situ_total_sensor_float(WMOfloatid, cycle_num):
    """Matches manual visual-inspection bad-cycle overrides from DMQC evaluation."""
    float_str = str(WMOfloatid)
    cycle_num = int(cycle_num)
    return (
        ((float_str == "6999992") and (11 <= cycle_num <= 21))
        or ((float_str == "7901009") and (cycle_num >= 73))
        or ((float_str == "4903904") and (cycle_num >= 25))
        or ((float_str == "4903622") and (cycle_num >= 1))
    )


def get_station_parameters_for_profile(ds, iprof):
    if "STATION_PARAMETERS" not in ds.variables:
        return []

    param_mat = ds.variables["STATION_PARAMETERS"][iprof]
    if isinstance(param_mat, np.ma.MaskedArray):
        param_mat = param_mat.filled(b" ")

    param_names = []
    n_param = ds.dimensions["N_PARAM"].size
    for j in range(n_param):
        p_bytes = param_mat[j]
        p_str = "".join([
            (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
            for c in p_bytes
        ]).strip()
        if p_str:
            param_names.append(p_str)
    return param_names


def get_profiles_for_parameter(ds, param_base, fallback_profs=None):
    """
    Returns ALL profile indices (N_PROF) where param_base (NITRATE or PH_IN_SITU_TOTAL) is located.
    """
    matching_profs = []
    n_prof = ds.dimensions["N_PROF"].size

    if "STATION_PARAMETERS" in ds.variables:
        for iprof in range(n_prof):
            prof_params = get_station_parameters_for_profile(ds, iprof)
            for p in prof_params:
                if p == param_base:
                    matching_profs.append(iprof)
                    break

    if not matching_profs:
        for candidate_var in (f"{param_base}_ADJUSTED", param_base):
            if candidate_var in ds.variables:
                var = ds.variables[candidate_var]
                fill_v = getattr(var, "_FillValue", MISSING_VAL)
                if var.ndim > 1:
                    for iprof in range(var.shape[0]):
                        if iprof in matching_profs:
                            continue
                        sl = var[iprof, :]
                        vals = sl.filled(np.nan) if hasattr(sl, "filled") else np.array(sl, dtype="float32")
                        valid = (
                            (~np.isnan(vals))
                            & (vals != fill_v)
                            & (vals != MISSING_VAL)
                            & (vals != 99999.0)
                            & (vals != -99999.0)
                        )
                        if valid.any():
                            matching_profs.append(iprof)
                elif var.ndim == 1 and 0 not in matching_profs:
                    vals = var[:].filled(np.nan) if hasattr(var[:], "filled") else np.array(var[:], dtype="float32")
                    valid = (~np.isnan(vals)) & (vals != fill_v) & (vals != MISSING_VAL) & (vals != 99999.0)
                    if valid.any():
                        matching_profs.append(0)

    if not matching_profs and fallback_profs:
        if param_base in ds.variables or f"{param_base}_ADJUSTED" in ds.variables:
            for iprof in fallback_profs:
                if 0 <= iprof < n_prof and iprof not in matching_profs:
                    matching_profs.append(iprof)

    return sorted(matching_profs)


def detect_float_ph_in_situ_total_nprof(b_files, WMOfloatid):
    """
    Pre-scans a float's input B-files (BD/BR) to detect which N_PROF index (or indices)
    holds PH_IN_SITU_TOTAL_ADJUSTED / PH_IN_SITU_TOTAL for that float.
    """
    detected_from_meta = set()
    detected_from_data = set()
    detected_from_qc = set()
    max_n_prof_seen = 0
    has_ph_in_situ_total_variable = False

    for fpath in b_files:
        try:
            with nc.Dataset(fpath, "r") as ds:
                ds.set_auto_mask(False)
                n_prof = ds.dimensions["N_PROF"].size
                max_n_prof_seen = max(max_n_prof_seen, n_prof)

                if any(v in ds.variables for v in ["PH_IN_SITU_TOTAL_ADJUSTED", "PH_IN_SITU_TOTAL"]):
                    has_ph_in_situ_total_variable = True

                if "STATION_PARAMETERS" in ds.variables:
                    for iprof in range(n_prof):
                        params = get_station_parameters_for_profile(ds, iprof)
                        if "PH_IN_SITU_TOTAL" in params:
                            detected_from_meta.add(iprof)

                for vname in ["PH_IN_SITU_TOTAL_ADJUSTED", "PH_IN_SITU_TOTAL"]:
                    if vname in ds.variables:
                        var = ds.variables[vname]
                        fill_v = getattr(var, "_FillValue", MISSING_VAL)
                        if var.ndim > 1:
                            for iprof in range(var.shape[0]):
                                vals = np.array(var[iprof, :], dtype="float32")
                                valid = (
                                    (~np.isnan(vals))
                                    & (vals != fill_v)
                                    & (vals != MISSING_VAL)
                                    & (vals != 99999.0)
                                    & (vals != -99999.0)
                                )
                                if valid.any():
                                    detected_from_data.add(iprof)

                for qname in ["PH_IN_SITU_TOTAL_ADJUSTED_QC", "PH_IN_SITU_TOTAL_QC"]:
                    if qname in ds.variables:
                        qvar = ds.variables[qname]
                        if qvar.ndim > 1:
                            for iprof in range(qvar.shape[0]):
                                qarr = qvar[iprof, :]
                                if any(_decode_qc_char(q).strip() in VALID_QC_CHARS for q in qarr):
                                    detected_from_qc.add(iprof)
        except Exception:
            traceback.print_exc()

    combined = sorted(detected_from_meta | detected_from_data | detected_from_qc)

    if not combined and has_ph_in_situ_total_variable and max_n_prof_seen > 0:
        fallback_idx = max_n_prof_seen - 1 if max_n_prof_seen > 1 else 0
        combined = [fallback_idx]

    print(
        f"[{WMOfloatid}] Pre-scan PH_IN_SITU_TOTAL_ADJUSTED detection -> N_PROF={combined} "
        f"(meta={sorted(detected_from_meta)}, data={sorted(detected_from_data)}, qc={sorted(detected_from_qc)})"
    )
    return combined


def get_profile_for_parameter(ds, param_base, fallback_profs=None):
    profs = get_profiles_for_parameter(ds, param_base, fallback_profs=fallback_profs)
    return profs[0] if profs else None


def detect_parameter_profile(ds, param_prefix, fallback_profs=None):
    """Locates which N_PROF slice contains NITRATE, PH_IN_SITU_TOTAL, or PRES."""
    prof = get_profile_for_parameter(ds, param_prefix, fallback_profs=fallback_profs)
    if prof is not None:
        return prof

    for candidate_var in [f"{param_prefix}_ADJUSTED", param_prefix]:
        if candidate_var in ds.variables:
            var = ds.variables[candidate_var]
            if var.ndim > 1:
                for iprof in range(var.shape[0]):
                    sl = var[iprof, :]
                    vals = sl.filled(MISSING_VAL) if hasattr(sl, "filled") else np.array(sl)
                    if (~pd.isna(vals) & (vals != MISSING_VAL) & (vals != 99999.0)).any():
                        return iprof
    return 0


def has_valid_measurements(bgc_file, param, iprof=None):
    """Checks valid measurements for NITRATE, PH_IN_SITU_TOTAL, or PRES."""
    if iprof is None:
        iprof = detect_parameter_profile(bgc_file, param)

    param_candidates = [param, f"{param}_ADJUSTED"]

    for p in param_candidates:
        if p in bgc_file.variables:
            var = bgc_file.variables[p]
            p_slice = var[iprof, :] if var.ndim > 1 else var[:]
            p_vals = p_slice.filled(MISSING_VAL) if hasattr(p_slice, "filled") else np.array(p_slice)
            valid_mask = (~pd.isna(p_vals)) & (p_vals != MISSING_VAL) & (p_vals != 99999.0) & (p_vals != -99999.0)
            if valid_mask.any():
                return True
    return False


def has_csv_calibration(cycle_df, p_name):
    if cycle_df is None or cycle_df.empty:
        return False
    cols = CSV_COL_MAP.get(p_name, [])
    for c in cols:
        if c in cycle_df.columns:
            vals = pd.to_numeric(cycle_df[c], errors="coerce").dropna()
            if not vals.empty and (~vals.isin([-99999.0, 99999.0])).any():
                return True
    return False


def get_param_data_mode(bgc_file, iprof, param_base):
    """Lookup of PARAMETER_DATA_MODE for NITRATE, PH_IN_SITU_TOTAL, or PRES."""
    if param_base == "PRES":
        return "R"

    if iprof is None:
        iprof = detect_parameter_profile(bgc_file, param_base)

    if "STATION_PARAMETERS" not in bgc_file.variables or "PARAMETER_DATA_MODE" not in bgc_file.variables:
        dm_var = bgc_file.variables.get("DATA_MODE")
        if dm_var is not None:
            m = dm_var[iprof] if dm_var.ndim > 0 else dm_var[:]
            mode_str = _decode_qc_char(m).strip()
            return mode_str if mode_str in VALID_DATA_MODES else "99999"
        return "99999"

    station_params = bgc_file.variables["STATION_PARAMETERS"][iprof]
    pdm_array = bgc_file.variables["PARAMETER_DATA_MODE"][iprof]

    if isinstance(station_params, np.ma.MaskedArray):
        station_params = station_params.filled(b" ")
    if isinstance(pdm_array, np.ma.MaskedArray):
        pdm_array = pdm_array.filled(b" ")

    for j, p_bytes in enumerate(station_params):
        p_str = "".join([
            (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
            for c in p_bytes
        ]).strip()

        if p_str == param_base:
            mode_str = _decode_qc_char(pdm_array[j]).strip()
            return mode_str if mode_str in VALID_DATA_MODES else "99999"

    dm_var = bgc_file.variables.get("DATA_MODE")
    if dm_var is not None:
        m = dm_var[iprof] if dm_var.ndim > 0 else dm_var[:]
        mode_str = _decode_qc_char(m).strip()
        return mode_str if mode_str in VALID_DATA_MODES else "99999"
    return "99999"


def write_parameter_data_modes(bgc_file, WMOfloatid=None, cycle_num=None, cycle_df=None, detected_ph_in_situ_total_profs=None):
    """
    Sets PARAMETER_DATA_MODE[iprof, j] = 'D' ONLY for NITRATE and PH_IN_SITU_TOTAL.
    Leaves PARAMETER_DATA_MODE[iprof, j] untouched for protected sensors, and derives
    DATA_MODE[iprof] from PARAMETER_DATA_MODE[iprof, :].
    """
    bgc_file.set_auto_mask(False)
    try:
        n_param = bgc_file.dimensions["N_PARAM"].size
        n_prof = bgc_file.dimensions["N_PROF"].size
        str_len = bgc_file.variables["STATION_PARAMETERS"].shape[-1]

        sp_var = bgc_file.variables["STATION_PARAMETERS"]
        pdm_var = bgc_file.variables["PARAMETER_DATA_MODE"]
        dm_var = bgc_file.variables["DATA_MODE"]

        sp = np.array(sp_var[:], copy=True)
        pdm = np.array(pdm_var[:], dtype="|S1", copy=True)
        data_mode = np.array(dm_var[:], dtype="|S1", copy=True)

        for target_p in DMQC_TARGET_PARAMS:
            fb = detected_ph_in_situ_total_profs if target_p == "PH_IN_SITU_TOTAL" else None
            profs_for_p = get_profiles_for_parameter(bgc_file, target_p, fallback_profs=fb)

            for iprof in profs_for_p:
                if not (0 <= iprof < n_prof):
                    continue
                existing_params = [
                    "".join([
                        (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                        for c in sp[iprof, j]
                    ]).strip()
                    for j in range(n_param)
                ]
                if target_p not in existing_params:
                    for j in range(n_param):
                        if not existing_params[j]:
                            padded = target_p.ljust(str_len)[:str_len].encode("utf-8")
                            sp[iprof, j, :] = np.frombuffer(padded, dtype="|S1")
                            break

        mode_rank = {"R": 1, "A": 2, "D": 3}

        for iprof in range(n_prof):
            prof_modes = []
            for j in range(n_param):
                p_bytes = sp[iprof, j]
                p_str = "".join([
                    (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                    for c in p_bytes
                ]).strip()

                if not p_str:
                    continue

                if p_str in DMQC_TARGET_PARAMS and not is_protected_bgc_var(p_str):
                    pdm[iprof, j] = b"D"
                    prof_modes.append("D")
                else:
                    existing_m = _decode_qc_char(pdm[iprof, j]).strip()
                    if existing_m in VALID_DATA_MODES:
                        prof_modes.append(existing_m)

            if prof_modes:
                best_mode = max(prof_modes, key=lambda m: mode_rank.get(m, 1))
                data_mode[iprof] = best_mode.encode("utf-8")

        sp_var[:] = sp
        pdm_var[:] = pdm
        dm_var[:] = data_mode
        bgc_file.sync()
    finally:
        bgc_file.set_auto_mask(True)


def enforce_empty_adjusted_modes_to_realtime(bgc_file):
    """
    Ensures PARAMETER_DATA_MODE and DATA_MODE align with _ADJUSTED / _ADJUSTED_QC
    ONLY for NITRATE and PH_IN_SITU_TOTAL.
    """
    if "STATION_PARAMETERS" not in bgc_file.variables or "PARAMETER_DATA_MODE" not in bgc_file.variables:
        return

    bgc_file.set_auto_mask(False)
    try:
        n_prof = bgc_file.dimensions["N_PROF"].size
        n_param = bgc_file.dimensions["N_PARAM"].size

        pdm_var = bgc_file.variables["PARAMETER_DATA_MODE"]
        dm_var = bgc_file.variables["DATA_MODE"]

        pdm = np.array(pdm_var[:], dtype="|S1", copy=True)
        data_mode = np.array(dm_var[:], dtype="|S1", copy=True)

        mode_rank = {"R": 1, "A": 2, "D": 3}

        for iprof in range(n_prof):
            param_mat = bgc_file.variables["STATION_PARAMETERS"][iprof]
            prof_modes = []
            for j in range(n_param):
                p_bytes = param_mat[j]
                p_str = "".join([
                    (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                    for c in p_bytes
                ]).strip()

                if not p_str:
                    continue

                cur_mode = _decode_qc_char(pdm[iprof, j]).strip()
                if cur_mode in ["D", "A"] and p_str in DMQC_TARGET_PARAMS and not is_protected_bgc_var(p_str):
                    adj_var = f"{p_str}_ADJUSTED"
                    has_any_adj = False

                    if adj_var in bgc_file.variables and not is_protected_bgc_var(adj_var):
                        vals = np.array(bgc_file.variables[adj_var][iprof, :], dtype="float32")
                        if (~np.isnan(vals) & (vals != MISSING_VAL) & (vals != 99999.0) & (vals != -99999.0)).any():
                            has_any_adj = True

                    if not has_any_adj:
                        qc_ac = f"{adj_var}_QC"
                        if qc_ac in bgc_file.variables and not is_protected_bgc_var(qc_ac) and not is_protected_qc_var(qc_ac):
                            qsl = bgc_file.variables[qc_ac][iprof, :]
                            if any(_decode_qc_char(q).strip() in {"1", "2", "3", "4", "5", "8"} for q in qsl):
                                has_any_adj = True

                    if not has_any_adj:
                        pdm[iprof, j] = b"R"
                        cur_mode = "R"
                        for suffix, fill_v in [("_ADJUSTED", MISSING_VAL), ("_ADJUSTED_ERROR", MISSING_VAL)]:
                            vname = f"{p_str}{suffix}"
                            if vname in bgc_file.variables and not is_protected_bgc_var(vname):
                                v = bgc_file.variables[vname]
                                fval = getattr(v, "_FillValue", fill_v)
                                v[iprof, :] = np.full((v.shape[1],), np.float32(fval), dtype="float32")
                        qname = f"{p_str}_ADJUSTED_QC"
                        if qname in bgc_file.variables and not is_protected_bgc_var(qname) and not is_protected_qc_var(qname):
                            qv = bgc_file.variables[qname]
                            qv[iprof, :] = np.full((qv.shape[1],), b" ", dtype="|S1")

                if cur_mode in VALID_DATA_MODES:
                    prof_modes.append(cur_mode)

            if prof_modes:
                best_mode = max(prof_modes, key=lambda m: mode_rank.get(m, 1))
                data_mode[iprof] = best_mode.encode("utf-8")

        pdm_var[:] = pdm
        dm_var[:] = data_mode
        bgc_file.sync()
    finally:
        bgc_file.set_auto_mask(True)


def sync_data_mode_with_parameter_modes(bgc_file, WMOfloatid=None):
    """
    Aligns DATA_MODE[iprof] with PARAMETER_DATA_MODE[iprof, :]:
    1. If a BGC file has zero 'D' parameters in PARAMETER_DATA_MODE, promotes ONLY NITRATE or
       PH_IN_SITU_TOTAL in PARAMETER_DATA_MODE[iprof, j] to 'D' and sets _ADJUSTED_QC = '9'
       where raw data are missing, '4' where raw data are present (with _ADJUSTED = MISSING_VAL),
       and ' ' where blank padding.
    2. Recomputes DATA_MODE[iprof] = max(PARAMETER_DATA_MODE[iprof, :]) across every profile.
    """
    if "STATION_PARAMETERS" not in bgc_file.variables or "PARAMETER_DATA_MODE" not in bgc_file.variables:
        return

    bgc_file.set_auto_mask(False)
    try:
        n_prof = bgc_file.dimensions["N_PROF"].size
        n_param = bgc_file.dimensions["N_PARAM"].size
        n_levels = bgc_file.dimensions["N_LEVELS"].size

        pdm_var = bgc_file.variables["PARAMETER_DATA_MODE"]
        dm_var = bgc_file.variables["DATA_MODE"]

        pdm = np.array(pdm_var[:], dtype="|S1", copy=True)
        data_mode = np.array(dm_var[:], dtype="|S1", copy=True)

        mode_rank = {"R": 1, "A": 2, "D": 3}

        any_d_in_file = False
        for iprof in range(n_prof):
            param_mat = bgc_file.variables["STATION_PARAMETERS"][iprof]
            for j in range(n_param):
                p_bytes = param_mat[j]
                p_str = "".join([
                    (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                    for c in p_bytes
                ]).strip()
                if p_str and _decode_qc_char(pdm[iprof, j]).strip() == "D":
                    any_d_in_file = True
                    break

        if not any_d_in_file:
            promoted = False
            for target_p in DMQC_TARGET_PARAMS:
                if is_protected_bgc_var(target_p):
                    continue
                for iprof in range(n_prof):
                    param_mat = bgc_file.variables["STATION_PARAMETERS"][iprof]
                    for j in range(n_param):
                        p_bytes = param_mat[j]
                        p_str = "".join([
                            (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                            for c in p_bytes
                        ]).strip()
                        if p_str == target_p:
                            pdm[iprof, j] = b"D"
                            adj_v = f"{target_p}_ADJUSTED"
                            adj_q = f"{target_p}_ADJUSTED_QC"
                            adj_e = f"{target_p}_ADJUSTED_ERROR"
                            if adj_v in bgc_file.variables and not is_protected_bgc_var(adj_v):
                                bgc_file.variables[adj_v][iprof, :] = np.full((n_levels,), np.float32(MISSING_VAL), dtype="float32")
                            if adj_e in bgc_file.variables and not is_protected_bgc_var(adj_e):
                                bgc_file.variables[adj_e][iprof, :] = np.full((n_levels,), np.float32(MISSING_VAL), dtype="float32")
                            if adj_q in bgc_file.variables and not is_protected_bgc_var(adj_q) and not is_protected_qc_var(adj_q):
                                q_out = np.full((n_levels,), b" ", dtype="|S1")
                                for k in range(n_levels):
                                    raw_val, raw_qc = _get_raw_val_and_qc(bgc_file, [target_p], iprof, k)
                                    raw_missing = np.isnan(raw_val) or raw_qc.strip() in ["", "9"]
                                    if raw_qc == " " and raw_missing:
                                        q_out[k] = b" "
                                    elif raw_missing:
                                        q_out[k] = b"9"
                                    else:
                                        q_out[k] = b"4"
                                bgc_file.variables[adj_q][iprof, :] = q_out
                            promoted = True
                            break
                    if promoted:
                        break
                if promoted:
                    break

        for iprof in range(n_prof):
            param_mat = bgc_file.variables["STATION_PARAMETERS"][iprof]
            prof_modes = []
            for j in range(n_param):
                p_bytes = param_mat[j]
                p_str = "".join([
                    (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                    for c in p_bytes
                ]).strip()
                if not p_str:
                    continue
                m = _decode_qc_char(pdm[iprof, j]).strip()
                if m in VALID_DATA_MODES:
                    prof_modes.append(m)

            if prof_modes:
                best_mode = max(prof_modes, key=lambda m: mode_rank.get(m, 1))
                data_mode[iprof] = best_mode.encode("utf-8")

        pdm_var[:] = pdm
        dm_var[:] = data_mode
        bgc_file.sync()
    finally:
        bgc_file.set_auto_mask(True)


def get_profile_qc_grade(qc_array, parameter_present=True):
    if not parameter_present:
        return " "

    valid_levels = []
    for q in np.ravel(qc_array):
        if isinstance(q, np.ma.core.MaskedConstant) or q is np.ma.masked:
            continue
        s = q.decode("utf-8", errors="ignore").strip() if isinstance(q, (bytes, np.bytes_)) else str(q).strip()
        if s not in ["", " ", "9"]:
            valid_levels.append(s)

    total_levels = len(valid_levels)
    if total_levels == 0:
        return " "

    good_qc = {"1", "2", "5"}
    good_count = sum(1 for q in valid_levels if q in good_qc)
    good_pct = (good_count / total_levels) * 100.0

    if good_count == total_levels:
        return "A"
    elif good_pct >= 75.0:
        return "B"
    elif good_pct >= 50.0:
        return "C"
    elif good_pct >= 25.0:
        return "D"
    elif good_pct > 0.0:
        return "E"
    else:
        return "F"


def get_pres_and_qc_for_profile(ds, iprof):
    """
    Read-only retrieval of pressure and pressure QC for profile `iprof`.
    Merges PRES_ADJUSTED with raw PRES level-by-level (falling back to PRES wherever
    PRES_ADJUSTED is 99999.0/NaN).
    """
    n_levels = ds.dimensions["N_LEVELS"].size
    pres_vals = np.full((n_levels,), np.nan, dtype="float32")
    pres_qcs = np.full((n_levels,), b" ", dtype="|S1")

    def _read_p(var_name):
        if var_name not in ds.variables:
            return None
        v = ds.variables[var_name]
        arr = v[iprof, :] if v.ndim > 1 else v[:]
        p_raw = arr.filled(np.nan) if hasattr(arr, "filled") else np.array(arr, dtype="float32")
        mask = (p_raw == MISSING_VAL) | (p_raw == 99999.0) | (p_raw == -99999.0) | np.isinf(p_raw)
        p_raw[mask] = np.nan
        return np.float32(p_raw)

    p_raw = _read_p("PRES")
    p_adj = _read_p("PRES_ADJUSTED")

    if p_adj is not None and p_raw is not None:
        pres_vals = np.where(np.isnan(p_adj), p_raw, p_adj)
    elif p_adj is not None:
        pres_vals = p_adj
    elif p_raw is not None:
        pres_vals = p_raw

    q_var_name = (
        "PRES_ADJUSTED_QC"
        if (p_adj is not None and not np.all(np.isnan(p_adj)) and "PRES_ADJUSTED_QC" in ds.variables)
        else ("PRES_QC" if "PRES_QC" in ds.variables else None)
    )

    if q_var_name and q_var_name in ds.variables:
        qv = ds.variables[q_var_name]
        q_slice = qv[iprof, :] if qv.ndim > 1 else qv[:]
        if hasattr(q_slice, "filled"):
            q_slice = q_slice.filled(b" ")
        pres_qcs = np.array(q_slice).astype("|S1")

    return pres_vals, pres_qcs


def _prepare_pres_matcher(cycle_df, val_csv_col=None):
    """Pre-filters valid CSV rows and pressure array once per profile for fast per-level matching."""
    if cycle_df is None or cycle_df.empty or "PRES" not in cycle_df.columns:
        return None, None

    search_df = cycle_df
    if val_csv_col and val_csv_col in cycle_df.columns:
        param_vals = pd.to_numeric(cycle_df[val_csv_col], errors="coerce")
        valid_param_df = cycle_df[param_vals.notna() & (~param_vals.isin([-99999.0, 99999.0]))]
        if not valid_param_df.empty:
            search_df = valid_param_df

    csv_pres = pd.to_numeric(search_df["PRES"], errors="coerce").to_numpy(dtype=np.float64)
    valid_mask = ~np.isnan(csv_pres)
    if not valid_mask.any():
        return None, None

    return search_df.iloc[valid_mask], csv_pres[valid_mask]


def match_csv_row_by_pres(cycle_df, nc_pres, val_csv_col=None, _prepared=None):
    if is_missing_value(nc_pres):
        return None

    if _prepared is not None:
        valid_df, valid_pres = _prepared
    else:
        valid_df, valid_pres = _prepare_pres_matcher(cycle_df, val_csv_col=val_csv_col)

    if valid_df is None or valid_pres is None or len(valid_pres) == 0:
        return None

    diffs = np.abs(valid_pres - float(nc_pres))
    min_idx = int(np.argmin(diffs))

    if nc_pres <= 50.0:
        tol = 10.0
    elif nc_pres <= 200.0:
        tol = 25.0
    elif nc_pres <= 600.0:
        tol = 60.0
    else:
        tol = 150.0

    if diffs[min_idx] <= tol:
        return valid_df.iloc[min_idx]
    return None


def sanitize_qc_char(val, default="1"):
    if pd.isna(val) or val is None or val == "":
        return default
    s = str(val).strip()
    match = re.search(r"([0-9])", s)
    if match and match.group(1) in VALID_QC_CHARS:
        return match.group(1)
    return default


def _write_param_from_csv(
    ds,
    iprof,
    raw_candidates,
    adj_var_name,
    cycle_df,
    val_csv_col,
    qc_csv_col,
    err_csv_col=None,
    default_err=None,
    is_broken=False,
    fallback_to_raw=False,
):
    """
    Populates <PARAM>_ADJUSTED, <PARAM>_ADJUSTED_QC, and <PARAM>_ADJUSTED_ERROR
    ONLY for NITRATE and PH_IN_SITU_TOTAL.
    Whenever raw <PARAM> is missing at a level, <PARAM>_ADJUSTED and <PARAM>_ADJUSTED_ERROR
    are set to MISSING_VAL and <PARAM>_ADJUSTED_QC is set to '9'.
    """
    if iprof is None or adj_var_name not in ds.variables or is_protected_bgc_var(adj_var_name):
        return 0

    ds.set_auto_mask(False)
    written_count = 0
    try:
        n_levels = ds.dimensions["N_LEVELS"].size
        adj_qc_name = f"{adj_var_name}_QC"
        adj_err_name = f"{adj_var_name}_ERROR"
        can_write_adj_qc = (
            (adj_qc_name in ds.variables)
            and (not is_protected_bgc_var(adj_qc_name))
            and (not is_protected_qc_var(adj_qc_name))
        )

        adj_var = ds.variables[adj_var_name]
        fill_val = getattr(adj_var, "_FillValue", MISSING_VAL)

        adj_arr = np.full((n_levels,), np.float32(fill_val), dtype="float32")
        qc_arr = np.full((n_levels,), b" ", dtype="|S1")
        err_arr = (
            np.full((n_levels,), np.float32(fill_val), dtype="float32")
            if (adj_err_name in ds.variables and not is_protected_bgc_var(adj_err_name))
            else None
        )

        pres_vals, _ = get_pres_and_qc_for_profile(ds, iprof)
        valid_pres_idx = np.where(~np.isnan(pres_vals))[0]
        max_pres_k = int(valid_pres_idx[-1]) if len(valid_pres_idx) > 0 else -1
        max_raw_k = _get_param_active_max_level(ds, raw_candidates, iprof)
        max_k = max(max_raw_k, max_pres_k)

        if max_k < 0:
            adj_var[iprof, :] = adj_arr
            if can_write_adj_qc:
                ds.variables[adj_qc_name][iprof, :] = qc_arr
            if err_arr is not None:
                ds.variables[adj_err_name][iprof, :] = err_arr
            return 0

        prepared_matcher = _prepare_pres_matcher(cycle_df, val_csv_col=val_csv_col)

        for i in range(max_k + 1):
            raw_val, raw_qc = _get_raw_val_and_qc(ds, raw_candidates, iprof, i)
            nc_pres = pres_vals[i]
            raw_missing = np.isnan(raw_val) or raw_qc.strip() in ["", "9"]

            if raw_qc == " " and is_missing_value(nc_pres):
                adj_arr[i] = np.float32(fill_val)
                qc_arr[i] = b" "
                if err_arr is not None:
                    err_arr[i] = np.float32(fill_val)
                continue

            if raw_missing:
                adj_arr[i] = np.float32(MISSING_VAL)
                qc_arr[i] = b"9"
                if err_arr is not None:
                    err_arr[i] = np.float32(MISSING_VAL)
                continue

            if is_missing_value(nc_pres) or is_broken:
                adj_arr[i] = np.float32(MISSING_VAL)
                qc_arr[i] = b"4"
                if err_arr is not None:
                    err_arr[i] = np.float32(MISSING_VAL)
                continue

            matched_row = match_csv_row_by_pres(
                cycle_df, nc_pres, val_csv_col=val_csv_col, _prepared=prepared_matcher
            )

            if matched_row is not None and val_csv_col is not None:
                csv_val = matched_row.get(val_csv_col)
                csv_qc = sanitize_qc_char(matched_row.get(qc_csv_col), default="1") if qc_csv_col is not None else "1"

                if csv_qc in ["4", "9"] or pd.isna(csv_val) or is_missing_value(csv_val):
                    adj_arr[i] = np.float32(MISSING_VAL)
                    qc_arr[i] = b"4"
                    if err_arr is not None:
                        err_arr[i] = np.float32(MISSING_VAL)
                else:
                    adj_arr[i] = np.float32(csv_val)
                    qc_arr[i] = csv_qc.encode("utf-8")
                    written_count += 1
                    if err_arr is not None:
                        if (
                            err_csv_col
                            and pd.notna(matched_row.get(err_csv_col))
                            and not is_missing_value(matched_row.get(err_csv_col))
                        ):
                            err_arr[i] = np.float32(matched_row.get(err_csv_col))
                        elif default_err is not None:
                            err_arr[i] = np.float32(default_err)
            elif fallback_to_raw:
                if raw_qc.strip() == "4":
                    adj_arr[i] = np.float32(MISSING_VAL)
                    qc_arr[i] = b"4"
                    if err_arr is not None:
                        err_arr[i] = np.float32(MISSING_VAL)
                else:
                    adj_arr[i] = np.float32(raw_val)
                    qc_arr[i] = raw_qc.strip().encode("utf-8")
                    written_count += 1
                    if err_arr is not None and default_err is not None:
                        err_arr[i] = np.float32(default_err)
            else:
                adj_arr[i] = np.float32(MISSING_VAL)
                qc_arr[i] = b"4"
                if err_arr is not None:
                    err_arr[i] = np.float32(MISSING_VAL)

        adj_var[iprof, :] = adj_arr
        if can_write_adj_qc:
            ds.variables[adj_qc_name][iprof, :] = qc_arr
        if err_arr is not None:
            ds.variables[adj_err_name][iprof, :] = err_arr
        ds.sync()
    finally:
        ds.set_auto_mask(True)
    return written_count


def write_scientific_calib_nitrate_ph_in_situ_total(bgc_file, WMOfloatid, idx_profile, df_bio, detected_ph_in_situ_total_profs=None):
    """
    Populates SCIENTIFIC_CALIB_COMMENT, SCIENTIFIC_CALIB_EQUATION,
    SCIENTIFIC_CALIB_COEFFICIENT, and SCIENTIFIC_CALIB_DATE ONLY for NITRATE and
    PH_IN_SITU_TOTAL using the per-cycle SAGE v2 parameters from the input CSV.
    """
    cycle_df = df_bio.loc[df_bio["CYCLE_NUMBER"] == idx_profile]

    is_broken_nit = cycle_df.empty
    if not is_broken_nit and "NITRATE_FINAL_QC" in cycle_df.columns:
        qcs_nit = pd.to_numeric(cycle_df["NITRATE_FINAL_QC"], errors="coerce").dropna().astype(int)
        if qcs_nit.empty or (qcs_nit.isin([4, 9])).all():
            is_broken_nit = True

    if is_broken_nit:
        comment_nit = scientific_calibration_comment_BROKEN
        equation_nit = scientific_calibration_equation_BROKEN
        coef_nit = scientific_calibration_coefficient_BROKEN
    else:
        n_gain = cycle_df["NITRATE_GAIN"].dropna().iloc[0] if ("NITRATE_GAIN" in cycle_df.columns and not cycle_df["NITRATE_GAIN"].dropna().empty) else 1.0
        n_off = cycle_df["NITRATE_OFFSET"].dropna().iloc[0] if ("NITRATE_OFFSET" in cycle_df.columns and not cycle_df["NITRATE_OFFSET"].dropna().empty) else 0.0
        n_drift = cycle_df["NITRATE_DRIFT"].dropna().iloc[0] if ("NITRATE_DRIFT" in cycle_df.columns and not cycle_df["NITRATE_DRIFT"].dropna().empty) else 0.0
        comment_nit = scientific_calibration_comment_NITRATE
        equation_nit = scientific_calibration_equation_NITRATE
        coef_nit = f"NITRATE_GAIN = {n_gain}, NITRATE_OFFSET = {n_off}, NITRATE_DRIFT = {n_drift}"

    is_broken_ph_in_situ_total = is_broken_ph_in_situ_total_sensor_float(WMOfloatid, idx_profile) or cycle_df.empty
    ph_in_situ_total_qc_col = next(
        (c for c in ["PH_IN_SITU_TOTAL_FINAL_QC", "PH_IN_SITU_TOTAL_ADJUSTED_QC"] if c in cycle_df.columns),
        None,
    )
    if not is_broken_ph_in_situ_total and ph_in_situ_total_qc_col is not None:
        qcs_ph_in_situ_total = pd.to_numeric(cycle_df[ph_in_situ_total_qc_col], errors="coerce").dropna().astype(int)
        if qcs_ph_in_situ_total.empty or (qcs_ph_in_situ_total.isin([4, 9])).all():
            is_broken_ph_in_situ_total = True

    if is_broken_ph_in_situ_total:
        comment_ph_in_situ_total = scientific_calibration_comment_BROKEN
        equation_ph_in_situ_total = scientific_calibration_equation_BROKEN
        coef_ph_in_situ_total = scientific_calibration_coefficient_BROKEN
    else:
        p_gain = (
            cycle_df["PH_IN_SITU_TOTAL_GAIN"].dropna().iloc[0]
            if ("PH_IN_SITU_TOTAL_GAIN" in cycle_df.columns and not cycle_df["PH_IN_SITU_TOTAL_GAIN"].dropna().empty)
            else 1.0
        )
        p_off = (
            cycle_df["PH_IN_SITU_TOTAL_OFFSET"].dropna().iloc[0]
            if ("PH_IN_SITU_TOTAL_OFFSET" in cycle_df.columns and not cycle_df["PH_IN_SITU_TOTAL_OFFSET"].dropna().empty)
            else 0.0
        )
        p_drift = (
            cycle_df["PH_IN_SITU_TOTAL_DRIFT"].dropna().iloc[0]
            if ("PH_IN_SITU_TOTAL_DRIFT" in cycle_df.columns and not cycle_df["PH_IN_SITU_TOTAL_DRIFT"].dropna().empty)
            else 0.0
        )
        comment_ph_in_situ_total = scientific_calibration_comment_PH_IN_SITU_TOTAL
        equation_ph_in_situ_total = scientific_calibration_equation_PH_IN_SITU_TOTAL
        coef_ph_in_situ_total = (
            f"PH_IN_SITU_TOTAL_GAIN = {p_gain}, "
            f"PH_IN_SITU_TOTAL_OFFSET = {p_off}, "
            f"PH_IN_SITU_TOTAL_DRIFT = {p_drift}"
        )

    UTCcurrent = datetime.datetime.now(timezone.utc).strftime("%Y%m%d%H%M%S")
    str256_len = bgc_file.dimensions["STRING256"].size

    SciCalComArray_NIT = nc.stringtochar(np.array(comment_nit.ljust(str256_len)[:str256_len], dtype=f"S{str256_len}"))
    SciCalEquArray_NIT = nc.stringtochar(np.array(equation_nit.ljust(str256_len)[:str256_len], dtype=f"S{str256_len}"))
    SciCalCoeArray_NIT = nc.stringtochar(np.array(coef_nit.ljust(str256_len)[:str256_len], dtype=f"S{str256_len}"))

    SciCalComArray_PH_IN_SITU_TOTAL = nc.stringtochar(
        np.array(comment_ph_in_situ_total.ljust(str256_len)[:str256_len], dtype=f"S{str256_len}")
    )
    SciCalEquArray_PH_IN_SITU_TOTAL = nc.stringtochar(
        np.array(equation_ph_in_situ_total.ljust(str256_len)[:str256_len], dtype=f"S{str256_len}")
    )
    SciCalCoeArray_PH_IN_SITU_TOTAL = nc.stringtochar(
        np.array(coef_ph_in_situ_total.ljust(str256_len)[:str256_len], dtype=f"S{str256_len}")
    )

    SciCalDateArray = nc.stringtochar(np.array(UTCcurrent, dtype="S14"))

    n_prof_size = bgc_file.dimensions["N_PROF"].size
    n_param_size = bgc_file.dimensions["N_PARAM"].size

    profs_nit = set(get_profiles_for_parameter(bgc_file, "NITRATE"))
    profs_ph_in_situ_total = set(
        get_profiles_for_parameter(bgc_file, "PH_IN_SITU_TOTAL", fallback_profs=detected_ph_in_situ_total_profs)
    )

    for iprof_idx in range(n_prof_size):
        station_params = bgc_file.variables["STATION_PARAMETERS"][iprof_idx]
        if isinstance(station_params, np.ma.MaskedArray):
            station_params = station_params.filled(b" ")

        for j in range(n_param_size):
            p_bytes = station_params[j]
            param_str = "".join([
                (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                for c in p_bytes
            ]).strip()

            if is_protected_bgc_var(param_str):
                continue

            if param_str == "NITRATE" and iprof_idx in profs_nit:
                if get_param_data_mode(bgc_file, iprof_idx, "NITRATE") in ["D", "A"]:
                    bgc_file.variables["SCIENTIFIC_CALIB_COMMENT"][iprof_idx, 0, j, :] = SciCalComArray_NIT
                    bgc_file.variables["SCIENTIFIC_CALIB_EQUATION"][iprof_idx, 0, j, :] = SciCalEquArray_NIT
                    bgc_file.variables["SCIENTIFIC_CALIB_COEFFICIENT"][iprof_idx, 0, j, :] = SciCalCoeArray_NIT
                    bgc_file.variables["SCIENTIFIC_CALIB_DATE"][iprof_idx, 0, j, :] = SciCalDateArray
            elif param_str == "PH_IN_SITU_TOTAL" and iprof_idx in profs_ph_in_situ_total:
                if get_param_data_mode(bgc_file, iprof_idx, "PH_IN_SITU_TOTAL") in ["D", "A"]:
                    bgc_file.variables["SCIENTIFIC_CALIB_COMMENT"][iprof_idx, 0, j, :] = SciCalComArray_PH_IN_SITU_TOTAL
                    bgc_file.variables["SCIENTIFIC_CALIB_EQUATION"][iprof_idx, 0, j, :] = SciCalEquArray_PH_IN_SITU_TOTAL
                    bgc_file.variables["SCIENTIFIC_CALIB_COEFFICIENT"][iprof_idx, 0, j, :] = SciCalCoeArray_PH_IN_SITU_TOTAL
                    bgc_file.variables["SCIENTIFIC_CALIB_DATE"][iprof_idx, 0, j, :] = SciCalDateArray


def write_NITRATE_from_csv(bgc_file, WMOfloatid, idx_profile, df_bio):
    """Populates NITRATE_ADJUSTED from NITRATE_FINAL and NITRATE_ADJUSTED_QC from NITRATE_FINAL_QC."""
    if "NITRATE_ADJUSTED" not in bgc_file.variables:
        return

    cycle_df = df_bio.loc[df_bio["CYCLE_NUMBER"] == idx_profile]
    nit_csv_col = next((c for c in ["NITRATE_FINAL", "NITRATE_ADJUSTED"] if c in df_bio.columns), None)
    nit_qc_csv_col = next((c for c in ["NITRATE_FINAL_QC", "NITRATE_ADJUSTED_QC"] if c in df_bio.columns), None)
    nit_err_csv_col = next(
        (c for c in ["NITRATE_ADJUSTED_ERROR", "NITRATE_FINAL_ERROR"] if c in df_bio.columns),
        None,
    )

    if nit_csv_col is None:
        print(f"[{WMOfloatid}] Warning: No NITRATE_FINAL column found in CSV. Columns: {list(df_bio.columns)}")
        return

    for prof_nit in get_profiles_for_parameter(bgc_file, "NITRATE"):
        if get_param_data_mode(bgc_file, prof_nit, "NITRATE") not in ["D", "A"]:
            continue

        _write_param_from_csv(
            ds=bgc_file,
            iprof=prof_nit,
            raw_candidates=["NITRATE"],
            adj_var_name="NITRATE_ADJUSTED",
            cycle_df=cycle_df,
            val_csv_col=nit_csv_col,
            qc_csv_col=nit_qc_csv_col,
            err_csv_col=nit_err_csv_col,
            default_err=NITRATE_Adjusted_ERROR_est_default,
            is_broken=False,
            fallback_to_raw=False,
        )


def write_PH_IN_SITU_TOTAL_from_csv(bgc_file, WMOfloatid, idx_profile, df_bio, detected_ph_in_situ_total_profs=None):
    """
    Populates PH_IN_SITU_TOTAL_ADJUSTED from PH_IN_SITU_TOTAL_FINAL and
    PH_IN_SITU_TOTAL_ADJUSTED_QC from PH_IN_SITU_TOTAL_FINAL_QC in the detected
    N_PROF slice(s) for this float.
    """
    if "PH_IN_SITU_TOTAL_ADJUSTED" not in bgc_file.variables:
        print(f"[{WMOfloatid}] Cycle {idx_profile:03d}: PH_IN_SITU_TOTAL_ADJUSTED not found in NetCDF variables.")
        return

    is_broken = is_broken_ph_in_situ_total_sensor_float(WMOfloatid, idx_profile)
    cycle_df = df_bio.loc[df_bio["CYCLE_NUMBER"] == idx_profile]

    ph_in_situ_total_csv_col = next(
        (c for c in ["PH_IN_SITU_TOTAL_FINAL", "PH_IN_SITU_TOTAL_ADJUSTED"] if c in df_bio.columns),
        None,
    )
    ph_in_situ_total_qc_csv_col = next(
        (c for c in ["PH_IN_SITU_TOTAL_FINAL_QC", "PH_IN_SITU_TOTAL_ADJUSTED_QC"] if c in df_bio.columns),
        None,
    )
    ph_in_situ_total_err_csv_col = next(
        (c for c in ["PH_IN_SITU_TOTAL_ADJUSTED_ERROR", "PH_IN_SITU_TOTAL_FINAL_ERROR"] if c in df_bio.columns),
        None,
    )

    if ph_in_situ_total_csv_col is None:
        print(f"[{WMOfloatid}] Warning: No PH_IN_SITU_TOTAL_FINAL column found in CSV. Columns: {list(df_bio.columns)}")
        return

    profs_ph_in_situ_total = get_profiles_for_parameter(
        bgc_file, "PH_IN_SITU_TOTAL", fallback_profs=detected_ph_in_situ_total_profs
    )
    if not profs_ph_in_situ_total:
        print(f"[{WMOfloatid}] Cycle {idx_profile:03d}: PH_IN_SITU_TOTAL_ADJUSTED not detected in any N_PROF.")
        return

    for prof_ph_in_situ_total in profs_ph_in_situ_total:
        mode = get_param_data_mode(bgc_file, prof_ph_in_situ_total, "PH_IN_SITU_TOTAL")
        if mode not in ["D", "A"]:
            print(
                f"[{WMOfloatid}] Cycle {idx_profile:03d} (N_PROF={prof_ph_in_situ_total}): "
                f"Skipping PH_IN_SITU_TOTAL write because mode={mode}."
            )
            continue

        old_arr = np.array(bgc_file.variables["PH_IN_SITU_TOTAL_ADJUSTED"][prof_ph_in_situ_total, :], dtype="float32")
        old_valid = old_arr[(~np.isnan(old_arr)) & (old_arr != MISSING_VAL) & (old_arr != 99999.0) & (old_arr != -99999.0)]

        _write_param_from_csv(
            ds=bgc_file,
            iprof=prof_ph_in_situ_total,
            raw_candidates=["PH_IN_SITU_TOTAL"],
            adj_var_name="PH_IN_SITU_TOTAL_ADJUSTED",
            cycle_df=cycle_df,
            val_csv_col=ph_in_situ_total_csv_col,
            qc_csv_col=ph_in_situ_total_qc_csv_col,
            err_csv_col=ph_in_situ_total_err_csv_col,
            default_err=PH_IN_SITU_TOTAL_Adjusted_ERROR_est_default,
            is_broken=is_broken,
            fallback_to_raw=False,
        )

        new_arr = np.array(bgc_file.variables["PH_IN_SITU_TOTAL_ADJUSTED"][prof_ph_in_situ_total, :], dtype="float32")
        new_valid = new_arr[(~np.isnan(new_arr)) & (new_arr != MISSING_VAL) & (new_arr != 99999.0) & (new_arr != -99999.0)]

        old_range = f"{old_valid.min():.4f}..{old_valid.max():.4f} (n={len(old_valid)})" if len(old_valid) > 0 else "empty (n=0)"
        new_range = f"{new_valid.min():.4f}..{new_valid.max():.4f} (n={len(new_valid)})" if len(new_valid) > 0 else "empty (n=0)"
        print(
            f"[{WMOfloatid}] Cycle {idx_profile:03d} (N_PROF={prof_ph_in_situ_total}): Updated PH_IN_SITU_TOTAL_ADJUSTED "
            f"[{old_range}] -> from CSV '{ph_in_situ_total_csv_col}' [{new_range}] | broken={is_broken}"
        )


def update_profile_qc_grades(bgc_file, WMOfloatid=None):
    """
    Computes PROFILE_<PARAM>_QC independently for EACH iprof in N_PROF ONLY for
    NITRATE and PH_IN_SITU_TOTAL.
    """
    bgc_file.set_auto_mask(False)
    try:
        n_prof = bgc_file.dimensions["N_PROF"].size

        for param_base in DMQC_TARGET_PARAMS:
            if is_protected_bgc_var(param_base):
                continue
            var_name = f"PROFILE_{param_base}_QC"
            if var_name not in bgc_file.variables or is_protected_bgc_var(var_name) or is_protected_qc_var(var_name):
                continue

            matching_profs = set(get_profiles_for_parameter(bgc_file, param_base))
            adj_qc_name = f"{param_base}_ADJUSTED_QC"
            raw_qc_name = f"{param_base}_QC"

            for iprof in range(n_prof):
                if matching_profs and iprof not in matching_profs:
                    grade_bytes = b" "
                else:
                    mode = get_param_data_mode(bgc_file, iprof, param_base)
                    target_qc_name = adj_qc_name if (mode in ["D", "A"] and adj_qc_name in bgc_file.variables) else raw_qc_name
                    param_is_present = has_valid_measurements(bgc_file, param_base, iprof)

                    if target_qc_name in bgc_file.variables:
                        target_qc_var = bgc_file.variables[target_qc_name]
                        target_qc_array = (
                            target_qc_var[iprof, :] if target_qc_var.ndim > 1 else target_qc_var[:]
                        )
                        prof_grade = get_profile_qc_grade(target_qc_array, parameter_present=param_is_present)
                        grade_bytes = prof_grade.encode("utf-8")
                    else:
                        grade_bytes = b" "

                if bgc_file.variables[var_name].ndim == 1:
                    bgc_file.variables[var_name][iprof] = grade_bytes
                elif bgc_file.variables[var_name].ndim == 2:
                    bgc_file.variables[var_name][iprof, 0] = grade_bytes
    finally:
        bgc_file.set_auto_mask(True)


def add_missing_valid_range_attributes(bgc_file):
    """Adds missing valid_min / valid_max attributes strictly for NITRATE and PH_IN_SITU_TOTAL variables."""
    for var_name, (vmin, vmax) in ARGO_VALID_RANGES.items():
        if is_protected_bgc_var(var_name) or is_protected_qc_var(var_name):
            continue
        if var_name in bgc_file.variables:
            var = bgc_file.variables[var_name]
            if "valid_min" not in var.ncattrs():
                var.setncattr("valid_min", np.float32(vmin))
            if "valid_max" not in var.ncattrs():
                var.setncattr("valid_max", np.float32(vmax))


def remove_forbidden_attributes(bgc_file):
    """Removes forbidden valid_min / valid_max strictly on NITRATE_* and PH_IN_SITU_TOTAL_* error/QC variables."""
    forbidden_attrs = ["valid_min", "valid_max"]
    for var_name, var in bgc_file.variables.items():
        if is_protected_bgc_var(var_name) or is_protected_qc_var(var_name):
            continue
        if var_name.startswith(FORBIDDEN_ATTR_TARGET_PREFIXES) and var_name not in ARGO_VALID_RANGES:
            for attr in forbidden_attrs:
                if attr in var.ncattrs():
                    var.delncattr(attr)


def standardize_missing_data_and_qc(ds):
    """
    Enforces BGC-Argo Data Management & GDAC format checker rules across ALL N_PROF profiles
    STRICTLY for NITRATE and PH_IN_SITU_TOTAL:
    When raw <PARAM> is missing at a level (not blank padding), <PARAM>_ADJUSTED and
    <PARAM>_ADJUSTED_ERROR are set to MISSING_VAL and <PARAM>_ADJUSTED_QC is set to '9'.
    """
    ds.set_auto_mask(False)
    try:
        n_prof = ds.dimensions["N_PROF"].size
        n_levels = ds.dimensions["N_LEVELS"].size
        prof_param_map = {iprof: get_station_parameters_for_profile(ds, iprof) for iprof in range(n_prof)}

        for base_param in DMQC_TARGET_PARAMS:
            if is_protected_bgc_var(base_param):
                continue
            v_name = f"{base_param}_ADJUSTED_QC"
            if v_name not in ds.variables or is_protected_bgc_var(v_name) or is_protected_qc_var(v_name):
                continue

            var = ds.variables[v_name]
            if var.ndim != 2:
                continue

            raw_candidates = [base_param]
            adj_num_name = f"{base_param}_ADJUSTED"

            for iprof in range(n_prof):
                param_in_prof = base_param in prof_param_map[iprof]
                if not param_in_prof:
                    var[iprof, :] = np.full((n_levels,), b" " if var.dtype.kind == "S" else " ", dtype=var.dtype)
                    continue

                mode = get_param_data_mode(ds, iprof, base_param)
                if mode not in ["D", "A"]:
                    var[iprof, :] = np.full((n_levels,), b" " if var.dtype.kind == "S" else " ", dtype=var.dtype)
                    continue

                arr = np.array(var[iprof, :], copy=True)

                adj_num_slice = None
                adj_fill_val = MISSING_VAL
                if adj_num_name in ds.variables and not is_protected_bgc_var(adj_num_name):
                    adj_v_obj = ds.variables[adj_num_name]
                    adj_fill_val = getattr(adj_v_obj, "_FillValue", MISSING_VAL)
                    adj_num_slice = np.array(adj_v_obj[iprof, :], dtype="float32")

                out_qc = np.full((n_levels,), b" " if var.dtype.kind == "S" else " ", dtype=var.dtype)

                for k in range(n_levels):
                    raw_val, raw_qc = _get_raw_val_and_qc(ds, raw_candidates, iprof, k)
                    raw_missing = np.isnan(raw_val) or raw_qc.strip() in ["", "9"]

                    c = _decode_qc_char(arr[k]).strip()
                    adj_val_missing = (
                        (is_missing_value(adj_num_slice[k]) or adj_num_slice[k] == adj_fill_val)
                        if (adj_num_slice is not None and k < len(adj_num_slice))
                        else True
                    )

                    if raw_qc == " " and raw_missing and adj_val_missing:
                        out_qc[k] = b" " if var.dtype.kind == "S" else " "
                        continue

                    if raw_missing:
                        out_qc[k] = b"9" if var.dtype.kind == "S" else "9"
                    elif not adj_val_missing and c in VALID_QC_CHARS and c not in ["", "4", "9"]:
                        out_qc[k] = c.encode("utf-8") if var.dtype.kind == "S" else c
                    elif adj_val_missing or c not in VALID_QC_CHARS or c in ["", "9"]:
                        out_qc[k] = b"4" if var.dtype.kind == "S" else "4"
                    else:
                        out_qc[k] = c.encode("utf-8") if var.dtype.kind == "S" else c

                var[iprof, :] = out_qc

        for base_param in DMQC_TARGET_PARAMS:
            if is_protected_bgc_var(base_param):
                continue
            raw_candidates = [base_param]
            adj_qc_name = f"{base_param}_ADJUSTED_QC"
            has_adj_qc = (
                (adj_qc_name in ds.variables)
                and (not is_protected_bgc_var(adj_qc_name))
                and (not is_protected_qc_var(adj_qc_name))
            )

            for suffix in ("_ADJUSTED", "_ADJUSTED_ERROR"):
                v_name = f"{base_param}{suffix}"
                if v_name not in ds.variables or is_protected_bgc_var(v_name):
                    continue

                var = ds.variables[v_name]
                if var.ndim != 2 or var.dtype.kind not in ["f", "i"]:
                    continue

                fill_val = getattr(var, "_FillValue", MISSING_VAL)

                for iprof in range(n_prof):
                    param_in_prof = base_param in prof_param_map[iprof]
                    if not param_in_prof:
                        var[iprof, :] = np.full((n_levels,), np.float32(fill_val), dtype="float32")
                        continue

                    mode = get_param_data_mode(ds, iprof, base_param)
                    if mode not in ["D", "A"]:
                        var[iprof, :] = np.full((n_levels,), np.float32(fill_val), dtype="float32")
                        continue

                    data_slice = np.array(var[iprof, :], dtype="float32", copy=True)

                    qc_slice = None
                    if has_adj_qc:
                        qc_slice = np.array(ds.variables[adj_qc_name][iprof, :], copy=True)

                    for k in range(n_levels):
                        raw_val, raw_qc = _get_raw_val_and_qc(ds, raw_candidates, iprof, k)
                        raw_missing = np.isnan(raw_val) or raw_qc.strip() in ["", "9"]

                        val = data_slice[k]
                        qc_char = _decode_qc_char(qc_slice[k]).strip() if qc_slice is not None else ""
                        val_is_valid = (not is_missing_value(val)) and (val != fill_val)

                        if raw_qc == " " and raw_missing and not val_is_valid:
                            data_slice[k] = np.float32(fill_val)
                            continue

                        if raw_missing or qc_char in ["4", "9", ""] or not val_is_valid:
                            data_slice[k] = np.float32(MISSING_VAL)

                    var[iprof, :] = data_slice

        ds.sync()
    finally:
        ds.set_auto_mask(True)


def create_working_bd_file(filename, dest_dir=None):
    path, name = os.path.split(filename)
    bd_name = re.sub(r"^(AOML_)?BR", "BD", name)
    out_dir = dest_dir if dest_dir else path
    w_filename = os.path.join(out_dir, f"w_{bd_name}")
    shutil.copyfile(filename, w_filename)
    return w_filename


def get_profile_cycle(filename):
    profile = filename[-6:-3]
    return int(profile)


def organize_b_files(bd_files, br_files):
    ptr_bd = 0
    ptr_br = 0

    max_br = get_profile_cycle(br_files[-1]) if br_files else 0
    max_bd = get_profile_cycle(bd_files[-1]) if bd_files else 0
    max_prof = max(max_bd, max_br)

    sorted_b_files = []
    for idx in range(1, max_prof + 1):
        file_found = False
        for ptr in range(ptr_bd, len(bd_files)):
            if get_profile_cycle(bd_files[ptr]) == idx:
                sorted_b_files.append(bd_files[ptr])
                ptr_bd = ptr + 1
                file_found = True
                break
        if not file_found:
            for ptr in range(ptr_br, len(br_files)):
                if get_profile_cycle(br_files[ptr]) == idx:
                    sorted_b_files.append(br_files[ptr])
                    ptr_br = ptr + 1
                    break
    return sorted_b_files


def append_history_entry(nc_ds, dct, iprof_idx):
    """Appends a new HISTORY_* entry at a fresh or unused N_HISTORY slot for `iprof_idx`."""
    if "N_HISTORY" not in nc_ds.dimensions:
        return

    h_dim = nc_ds.dimensions["N_HISTORY"]
    cur_h_size = h_dim.size

    target_hix = None
    if "HISTORY_INSTITUTION" in nc_ds.variables and cur_h_size > 0:
        h_inst = nc_ds.variables["HISTORY_INSTITUTION"]
        for h_i in range(cur_h_size):
            s = _decode_char_array_to_str(h_inst[h_i, iprof_idx, :])
            if not s:
                target_hix = h_i
                break

    if target_hix is None:
        if h_dim.isunlimited():
            target_hix = cur_h_size
            n_prof = nc_ds.dimensions["N_PROF"].size
            for vname, var in nc_ds.variables.items():
                if vname.startswith("HISTORY_") and "N_HISTORY" in var.dimensions and var.dtype.kind == "S":
                    char_len = nc_ds.dimensions[var.dimensions[-1]].size
                    blank_arr = nc.stringtochar(np.array(" " * char_len, dtype=f"S{char_len}"))
                    for p_i in range(n_prof):
                        var[target_hix, p_i, :] = blank_arr
        else:
            target_hix = max(0, cur_h_size - 1)

    for name, value in dct.items():
        if name in nc_ds.variables:
            char_len = nc_ds.dimensions[nc_ds[name].dimensions[-1]].size
            padded_val = str(value).ljust(char_len)[:char_len]
            char_arr = np.array(padded_val, dtype=f"S{char_len}")
            nc_ds[name][target_hix, iprof_idx, :] = nc.stringtochar(char_arr)


def write_history_metadata(bgc_file, profs_nit, profs_ph_in_situ_total, WMOfloatid=None):
    """Appends DMQC history records strictly to the N_PROF profiles containing NITRATE and PH_IN_SITU_TOTAL."""
    existing_hist = getattr(bgc_file, "history", "")
    new_hist_entry = datetime.datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ NITRATE/PH_IN_SITU_TOTAL DMQC")
    bgc_file.history = f"{existing_hist}; {new_hist_entry}".strip("; ")
    bgc_file.setncattr("comment_dmqc_operator", comment_dmqc_operator_bgc)

    UTCcurrent = datetime.datetime.now(timezone.utc).strftime("%Y%m%d%H%M%S")

    for iprof_n in (profs_nit or []):
        append_history_entry(
            bgc_file,
            {
                "HISTORY_INSTITUTION": history_institution,
                "HISTORY_STEP": "ARSQ",
                "HISTORY_SOFTWARE": "SAGE",
                "HISTORY_SOFTWARE_RELEASE": "v2",
                "HISTORY_REFERENCE": "WOA2018",
                "HISTORY_DATE": UTCcurrent,
                "HISTORY_ACTION": "IP  ",
                "HISTORY_PARAMETER": "NITRATE",
            },
            iprof_n,
        )

    for iprof_p in (profs_ph_in_situ_total or []):
        append_history_entry(
            bgc_file,
            {
                "HISTORY_INSTITUTION": history_institution,
                "HISTORY_STEP": "ARSQ",
                "HISTORY_SOFTWARE": "SAGE",
                "HISTORY_SOFTWARE_RELEASE": "v2",
                "HISTORY_REFERENCE": "CANYON-B",
                "HISTORY_DATE": UTCcurrent,
                "HISTORY_ACTION": "IP  ",
                "HISTORY_PARAMETER": "PH_IN_SITU_TOTAL",
            },
            iprof_p,
        )

    if "DATE_UPDATE" in bgc_file.variables:
        bgc_file.variables["DATE_UPDATE"][:] = nc.stringtochar(np.array(UTCcurrent, dtype="S14"))


# ==============================================================================
# SECTION 2.5: Mode-Aware Missing Data Auditor & Untouched BGC Sensor Verifier
# ==============================================================================

def check_bd_missing_data_mismatches(processed_bd_files, WMOfloatid):
    """Audits final BD NetCDF files across ALL N_PROF profiles strictly for NITRATE and PH_IN_SITU_TOTAL."""
    mismatches = []

    def get_slice(ds, v_name, iprof):
        if v_name not in ds.variables:
            return None
        v = ds.variables[v_name]
        arr = v[iprof, :] if v.ndim > 1 else v[:]
        return np.array(arr)

    for fpath in processed_bd_files:
        try:
            ds = nc.Dataset(fpath, "r")
            ds.set_auto_mask(False)
            cycle_num = int(fpath[-6:-3])
            n_levels = ds.dimensions["N_LEVELS"].size

            for param_base in DMQC_TARGET_PARAMS:
                matching_profs = get_profiles_for_parameter(ds, param_base)
                if not matching_profs:
                    continue

                raw_v = param_base
                adj_v = f"{param_base}_ADJUSTED"
                raw_qc_v = f"{raw_v}_QC"
                adj_qc_v = f"{adj_v}_QC"

                for iprof in matching_profs:
                    mode = get_param_data_mode(ds, iprof, param_base)

                    pres_vals, _ = get_pres_and_qc_for_profile(ds, iprof)
                    raw_data = get_slice(ds, raw_v, iprof)
                    adj_data = get_slice(ds, adj_v, iprof)
                    raw_qc_data = get_slice(ds, raw_qc_v, iprof)
                    adj_qc_data = get_slice(ds, adj_qc_v, iprof)

                    if raw_data is None and adj_data is None:
                        continue

                    for k in range(n_levels):
                        p_val = pres_vals[k]
                        p_miss = is_missing_value(p_val)

                        r_val = raw_data[k] if raw_data is not None and k < len(raw_data) else MISSING_VAL
                        a_val = adj_data[k] if adj_data is not None and k < len(adj_data) else MISSING_VAL
                        r_qc = _decode_qc_char(raw_qc_data[k]) if raw_qc_data is not None and k < len(raw_qc_data) else " "
                        a_qc = _decode_qc_char(adj_qc_data[k]) if adj_qc_data is not None and k < len(adj_qc_data) else " "

                        r_val_miss = is_missing_value(r_val) or (r_qc.strip() == "9")
                        a_val_miss = is_missing_value(a_val)
                        r_qc_blank = (r_qc == " ")
                        a_qc_blank = (a_qc == " ")
                        a_qc_miss = (a_qc.strip() in ["", "9"])

                        if mode == "R":
                            if not a_val_miss or not a_qc_blank:
                                mismatches.append({
                                    "WMO": WMOfloatid,
                                    "CYCLE": cycle_num,
                                    "N_PROF": iprof,
                                    "LEVEL_IDX": k,
                                    "PRES": float(p_val) if not p_miss else np.nan,
                                    "PARAM": param_base,
                                    "MODE": mode,
                                    "ISSUE": "R_MODE_NON_BLANK_ADJUSTED",
                                    "RAW_QC": repr(r_qc),
                                    "ADJ_QC": repr(a_qc),
                                })
                            continue

                        if r_qc_blank != a_qc_blank:
                            mismatches.append({
                                "WMO": WMOfloatid,
                                "CYCLE": cycle_num,
                                "N_PROF": iprof,
                                "LEVEL_IDX": k,
                                "PRES": float(p_val) if not p_miss else np.nan,
                                "PARAM": param_base,
                                "MODE": mode,
                                "ISSUE": "BLANK_PADDING_MISMATCH",
                                "RAW_QC": repr(r_qc),
                                "ADJ_QC": repr(a_qc),
                            })
                        elif not r_qc_blank and not a_qc_blank:
                            if r_val_miss and (not a_val_miss or a_qc.strip() != "9"):
                                mismatches.append({
                                    "WMO": WMOfloatid,
                                    "CYCLE": cycle_num,
                                    "N_PROF": iprof,
                                    "LEVEL_IDX": k,
                                    "PRES": float(p_val) if not p_miss else np.nan,
                                    "PARAM": param_base,
                                    "MODE": mode,
                                    "ISSUE": "RAW_MISSING_ADJ_NOT_9",
                                    "RAW_QC": repr(r_qc),
                                    "ADJ_QC": repr(a_qc),
                                })
                            elif not r_val_miss and a_qc_miss:
                                mismatches.append({
                                    "WMO": WMOfloatid,
                                    "CYCLE": cycle_num,
                                    "N_PROF": iprof,
                                    "LEVEL_IDX": k,
                                    "PRES": float(p_val) if not p_miss else np.nan,
                                    "PARAM": param_base,
                                    "MODE": mode,
                                    "ISSUE": "RAW_PRESENT_ADJ_QC_9",
                                    "RAW_QC": repr(r_qc),
                                    "ADJ_QC": repr(a_qc),
                                })
                            elif not r_val_miss and a_val_miss and a_qc.strip() != "4":
                                mismatches.append({
                                    "WMO": WMOfloatid,
                                    "CYCLE": cycle_num,
                                    "N_PROF": iprof,
                                    "LEVEL_IDX": k,
                                    "PRES": float(p_val) if not p_miss else np.nan,
                                    "PARAM": param_base,
                                    "MODE": mode,
                                    "ISSUE": "RAW_PRESENT_ADJ_MISSING_NOT_4",
                                    "RAW_QC": repr(r_qc),
                                    "ADJ_QC": repr(a_qc),
                                })

            ds.close()
        except Exception:
            traceback.print_exc()

    df_mismatches = pd.DataFrame(mismatches)

    if not df_mismatches.empty:
        print(f"\n[{WMOfloatid}] Found {len(df_mismatches)} missing/blank alignment mismatches:")
        for _, row in df_mismatches.iterrows():
            print(
                f"  Float {row['WMO']} | Cycle {row['CYCLE']:03d} | N_PROF={row['N_PROF']} | "
                f"lvl={row['LEVEL_IDX']:03d} | PRES={row['PRES']} | {row['PARAM']} (mode={row['MODE']}) | "
                f"{row['ISSUE']} | {row['PARAM']}_QC={row['RAW_QC']} vs {row['PARAM']}_ADJUSTED_QC={row['ADJ_QC']}"
            )

    return df_mismatches


def verify_untouched_bgc_variables(input_b_files, output_bd_files, WMOfloatid):
    """
    Diagnostic audit comparing original input B-files against finalized output BD-files
    to confirm protected non-target BGC sensor variables were not altered.
    """
    in_by_cycle = {get_profile_cycle(f): f for f in input_b_files}
    out_by_cycle = {get_profile_cycle(f): f for f in output_bd_files}
    common_cycles = sorted(set(in_by_cycle.keys()) & set(out_by_cycle.keys()))

    diffs = []
    checked_vars_seen = set()

    for cyc in common_cycles:
        in_path = in_by_cycle[cyc]
        out_path = out_by_cycle[cyc]

        try:
            with nc.Dataset(in_path, "r") as ds_in, nc.Dataset(out_path, "r") as ds_out:
                ds_in.set_auto_mask(False)
                ds_out.set_auto_mask(False)

                untouched_vars = [
                    v for v in ds_in.variables.keys()
                    if is_protected_bgc_var(v) or is_protected_qc_var(v)
                ]

                for vname in untouched_vars:
                    checked_vars_seen.add(vname)
                    if vname not in ds_out.variables:
                        diffs.append({
                            "WMO": WMOfloatid,
                            "CYCLE": cyc,
                            "VARIABLE": vname,
                            "CHECK_TYPE": "VARIABLE_PRESENCE",
                            "DETAIL": "Variable present in input B-file but missing in output BD-file",
                        })
                        continue

                    vin = ds_in.variables[vname]
                    vout = ds_out.variables[vname]
                    vin.set_auto_mask(False)
                    vout.set_auto_mask(False)

                    in_attrs = {a: vin.getncattr(a) for a in vin.ncattrs()}
                    out_attrs = {a: vout.getncattr(a) for a in vout.ncattrs()}
                    if set(in_attrs.keys()) != set(out_attrs.keys()):
                        diffs.append({
                            "WMO": WMOfloatid,
                            "CYCLE": cyc,
                            "VARIABLE": vname,
                            "CHECK_TYPE": "ATTR_KEYS_DIFF",
                            "DETAIL": f"in={sorted(in_attrs.keys())} vs out={sorted(out_attrs.keys())}",
                        })
                    else:
                        for ak in in_attrs:
                            av_in = in_attrs[ak]
                            av_out = out_attrs[ak]
                            if isinstance(av_in, np.ndarray) or isinstance(av_out, np.ndarray):
                                eq = np.array_equal(av_in, av_out, equal_nan=True)
                            elif isinstance(av_in, (float, np.floating)) and np.isnan(av_in):
                                eq = isinstance(av_out, (float, np.floating)) and np.isnan(av_out)
                            else:
                                eq = (av_in == av_out)
                            if not eq:
                                diffs.append({
                                    "WMO": WMOfloatid,
                                    "CYCLE": cyc,
                                    "VARIABLE": vname,
                                    "CHECK_TYPE": f"ATTR_VAL_DIFF:{ak}",
                                    "DETAIL": f"in={av_in!r} vs out={av_out!r}",
                                })

                    arr_in = np.array(vin[:], copy=True)
                    arr_out = np.array(vout[:], copy=True)

                    if arr_in.shape != arr_out.shape:
                        diffs.append({
                            "WMO": WMOfloatid,
                            "CYCLE": cyc,
                            "VARIABLE": vname,
                            "CHECK_TYPE": "SHAPE_DIFF",
                            "DETAIL": f"in={arr_in.shape} vs out={arr_out.shape}",
                        })
                        continue

                    if arr_in.dtype.kind in ["f", "i", "u"]:
                        arrays_match = np.array_equal(arr_in, arr_out, equal_nan=True)
                    else:
                        arrays_match = np.array_equal(arr_in, arr_out)

                    if not arrays_match:
                        if arr_in.dtype.kind == "S" and arr_in.size <= 16:
                            in_repr = [repr(_decode_qc_char(x)) for x in np.ravel(arr_in)]
                            out_repr = [repr(_decode_qc_char(x)) for x in np.ravel(arr_out)]
                            detail_str = f"in={in_repr} vs out={out_repr}"
                        else:
                            mismatch_cnt = int(np.sum(arr_in != arr_out))
                            detail_str = f"{mismatch_cnt}/{arr_in.size} elements differ"
                        diffs.append({
                            "WMO": WMOfloatid,
                            "CYCLE": cyc,
                            "VARIABLE": vname,
                            "CHECK_TYPE": "ARRAY_VALUES_DIFF",
                            "DETAIL": detail_str,
                        })
        except Exception:
            traceback.print_exc()

    df_diffs = pd.DataFrame(diffs)
    if df_diffs.empty:
        print(
            f"[{WMOfloatid}] UNTOUCHED BGC AUDIT PASSED: 0 modifications across {len(common_cycles)} cycles "
            f"for {sorted(checked_vars_seen)}"
        )
    else:
        print(
            f"\n[{WMOfloatid}] WARNING - UNTOUCHED BGC AUDIT FOUND {len(df_diffs)} DIFFERENCES "
            f"across {df_diffs['CYCLE'].nunique()} cycles:"
        )
        for _, r in df_diffs.head(25).iterrows():
            print(f"  Cycle {int(r['CYCLE']):03d} | {r['VARIABLE']} | {r['CHECK_TYPE']} | {r['DETAIL']}")
        if len(df_diffs) > 25:
            print(f"  ... ({len(df_diffs) - 25} additional differences written to audit CSV)")

    return df_diffs


# ==============================================================================
# SECTION 3: Plotly DMQC Status Plot Generation (Strictly Read-Only Visualization)
# ==============================================================================

data_type_color_map = {
    "D": "#647ed5",
    "A": "#c07ab8",
    "R": "#ff4d6d",
    "99999": "#808080",
    " ": "#808080",
}
label_data_type_color_map = {
    "Delayed Mode (D)": "#647ed5",
    "Adjusted Mode (A)": "#c07ab8",
    "Real Time Mode (R)": "#ff4d6d",
    "Missing Mode (99999)": "#808080",
}
data_mode_rank_map = {"99999": 0, "R": 1, "A": 2, "D": 3}

position_system_color_map = {"GPS": "#af43f0", "ARGOS": "#00bcd4"}
position_qc_color_map = {
    "1": "#1b7837", "2": "#ffffbf", "3": "#fdae61",
    "4": "#d73027", "5": "#404040", "8": "#7fbf7b", "9": "#808080",
}
label_qc_color_map = {
    "1 - Good data": "#1b7837",
    "2 - Probably good": "#ffffbf",
    "3 - Probably bad": "#fdae61",
    "4 - Bad data": "#d73027",
    "5 - Value changed": "#404040",
    "8 - Interpolated": "#7fbf7b",
    "9 - Missing": "#808080",
}

param_qc_color_map = {
    "A": "#1b7837", "B": "#a6dba0", "C": "#ffffbf",
    "D": "#fdae61", "E": "#f46d43", "F": "#d73027",
    "9": "#808080", " ": "#e0e0e0",
}
label_param_qc_color_map = {
    "Grade A (100% Good)": "#1b7837",
    "Grade B (75-99% Good)": "#a6dba0",
    "Grade C (50-75% Good)": "#ffffbf",
    "Grade D (25-50% Good)": "#fdae61",
    "Grade E (0-25% Good)": "#f46d43",
    "Grade F (0% Good)": "#d73027",
}


def _plot_get_candidate_var_bases(param_name):
    if param_name in ["CHLA_FLUORESCENCE", "FLUORESCENCE_CHLA"]:
        return ["CHLA_FLUORESCENCE", "FLUORESCENCE_CHLA"]
    return [param_name]


def _slice_has_non_missing_values(var, iprof):
    if var is None or iprof is None:
        return False
    fill_v = getattr(var, "_FillValue", MISSING_VAL)
    if var.ndim > 1:
        if iprof >= var.shape[0]:
            return False
        sl = var[iprof, :]
    elif var.ndim == 1:
        if iprof != 0:
            return False
        sl = var[:]
    else:
        return False

    if var.dtype.kind in ["f", "i", "u"]:
        vals = sl.filled(np.nan) if hasattr(sl, "filled") else np.array(sl, dtype="float32")
        vals = np.array(vals, dtype="float32")
        valid = (
            (~np.isnan(vals))
            & (vals != fill_v)
            & (vals != MISSING_VAL)
            & (vals != 99999.0)
            & (vals != -99999.0)
        )
        return bool(valid.any())

    for item in np.ravel(sl):
        s = _decode_qc_char(item).strip()
        if s in VALID_QC_CHARS and s != "9":
            return True
    return False


def _plot_detect_variable_nprofs(ds, param_name, fallback_profs=None):
    bases = _plot_get_candidate_var_bases(param_name)
    n_prof = ds.dimensions["N_PROF"].size
    detected = []

    def _add_prof(idx):
        if 0 <= idx < n_prof and idx not in detected:
            detected.append(idx)

    if "STATION_PARAMETERS" in ds.variables:
        for iprof in range(n_prof):
            prof_params = get_station_parameters_for_profile(ds, iprof)
            if any(p in bases for p in prof_params):
                _add_prof(iprof)

    for b in bases:
        for vname in (f"{b}_ADJUSTED", b, f"{b}_ADJUSTED_QC", f"{b}_QC"):
            if vname in ds.variables:
                var = ds.variables[vname]
                if var.ndim > 1:
                    for iprof in range(var.shape[0]):
                        if _slice_has_non_missing_values(var, iprof):
                            _add_prof(iprof)
                elif var.ndim == 1 and _slice_has_non_missing_values(var, 0):
                    _add_prof(0)

    if not detected and fallback_profs:
        for b in bases:
            if any(cand in ds.variables for cand in (f"{b}_ADJUSTED", b, f"{b}_ADJUSTED_QC", f"{b}_QC", f"PROFILE_{b}_QC")):
                for idx in fallback_profs:
                    _add_prof(idx)

    return sorted(detected)


def _plot_has_valid_measurements(ds, param_name, iprof):
    bases = _plot_get_candidate_var_bases(param_name)
    for b in bases:
        for vname in (f"{b}_ADJUSTED", b):
            if vname in ds.variables and _slice_has_non_missing_values(ds.variables[vname], iprof):
                return True
    return False


def _plot_get_param_data_mode(ds, prof_candidates, param_name):
    if param_name == "PRES":
        return "R"

    bases = _plot_get_candidate_var_bases(param_name)
    found_modes = []

    if "STATION_PARAMETERS" in ds.variables and "PARAMETER_DATA_MODE" in ds.variables:
        for iprof in prof_candidates:
            if iprof >= ds.variables["STATION_PARAMETERS"].shape[0] or iprof >= ds.variables["PARAMETER_DATA_MODE"].shape[0]:
                continue
            station_params = ds.variables["STATION_PARAMETERS"][iprof]
            pdm_array = ds.variables["PARAMETER_DATA_MODE"][iprof]
            for j, p_bytes in enumerate(station_params):
                p_str = "".join([
                    (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                    for c in p_bytes
                ]).strip()
                if p_str in bases:
                    mode_str = _decode_qc_char(pdm_array[j]).strip()
                    if mode_str in VALID_DATA_MODES:
                        found_modes.append(mode_str)

    if found_modes:
        return max(found_modes, key=lambda m: data_mode_rank_map.get(m, 0))

    if param_name in BIO_OPTICAL_PARAMS:
        if "DATA_MODE" in ds.variables:
            dm_arr = ds.variables["DATA_MODE"][:]
            for iprof in prof_candidates:
                if iprof < len(dm_arr):
                    m = _decode_qc_char(dm_arr[iprof]).strip()
                    if m in VALID_DATA_MODES:
                        return m
        for iprof in prof_candidates:
            if _plot_has_valid_measurements(ds, param_name, iprof):
                return "R"

    return "99999"


def _plot_resolve_param_grade(ds, param_name, prof_candidates, mode_val):
    grade_rank = {"A": 6, "B": 5, "C": 4, "D": 3, "E": 2, "F": 1}
    bases = _plot_get_candidate_var_bases(param_name)
    found_grades = []

    for b in bases:
        qvn = f"PROFILE_{b}_QC"
        if qvn in ds.variables:
            raw_qvar = ds.variables[qvn][:]
            for iprof_c in prof_candidates:
                if iprof_c < len(raw_qvar):
                    item = raw_qvar[iprof_c]
                    item_str = "".join([
                        (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                        for c in np.ravel(item)
                    ]).strip()
                    if item_str in grade_rank:
                        found_grades.append(item_str)

    if not found_grades:
        for iprof_c in prof_candidates:
            has_data = _plot_has_valid_measurements(ds, param_name, iprof_c)
            for b in bases:
                adj_qc_name = f"{b}_ADJUSTED_QC"
                raw_qc_name = "PRES_QC" if b == "PRES" else f"{b}_QC"

                candidate_qc_vars = []
                if mode_val in ["D", "A"] and adj_qc_name in ds.variables:
                    candidate_qc_vars.append(adj_qc_name)
                if raw_qc_name in ds.variables:
                    candidate_qc_vars.append(raw_qc_name)
                if adj_qc_name in ds.variables and adj_qc_name not in candidate_qc_vars:
                    candidate_qc_vars.append(adj_qc_name)

                for qname in candidate_qc_vars:
                    qvar = ds.variables[qname]
                    qc_slice = qvar[iprof_c, :] if qvar.ndim > 1 else qvar[:]
                    g = get_profile_qc_grade(qc_slice, parameter_present=has_data or (param_name in BIO_OPTICAL_PARAMS))
                    if g in grade_rank:
                        found_grades.append(g)
                        break

    if found_grades:
        return max(found_grades, key=lambda g: grade_rank[g])

    if param_name in BIO_OPTICAL_PARAMS:
        for iprof_c in prof_candidates:
            if _plot_has_valid_measurements(ds, param_name, iprof_c):
                return "A"

    return " "


def get_subsample_prof_idx(temp_list, n):
    idx = np.round(np.linspace(0, len(temp_list) - 1, n)).astype(int)
    return [temp_list[i] for i in idx]


def add_Data_mode_sp(fig, float_map_inst, std_fig_width=1000):
    x_nprof = []
    y_dataType = []
    color_dataType = []

    for n_prof in float_map_inst["NPROF_list"]:
        x_nprof.append(str(n_prof + 1))
        y_dataType.append(" ")
        df_sub = float_map_inst["NPROF_NPARAM_df"]
        modes = df_sub[df_sub["N_PROF"] == n_prof]["PARAMETER_DATA_MODE"].tolist()

        valid_modes = [m for m in modes if m in ["R", "A", "D"]]
        best_mode = max(valid_modes, key=lambda x: data_mode_rank_map.get(x, 0)) if valid_modes else "99999"
        color_dataType.append(data_type_color_map.get(best_mode, "#808080"))

    x_ticks = get_subsample_prof_idx(x_nprof, min(7, len(x_nprof)))
    fig.update_xaxes(
        tickmode="array",
        tickvals=x_ticks,
        ticktext=[str(x) for x in x_ticks],
        row="all",
        col=1,
    )

    marker_line_w = max(0.9 * (std_fig_width - 170) / max(len(float_map_inst["NPROF_list"]), 1), 1.0)
    fig.add_trace(
        go.Scatter(
            x=x_nprof,
            y=y_dataType,
            mode="markers",
            marker_symbol="line-ns",
            marker_color=color_dataType,
            marker_line_color=color_dataType,
            marker_line_width=marker_line_w,
            marker_size=30,
            orientation="h",
            showlegend=False,
        ),
        row=1,
        col=1,
    )


def add_positioning_system_sp(fig, float_map_inst, std_fig_width=1000):
    x1_nprof = []
    y1_position_qc = []
    color1_positioning_system = []
    color1_position_qc = []

    for n_prof in float_map_inst["NPROF_list"]:
        positioning_system = float_map_inst["NPROF_df"]["POSITIONING_SYSTEM"][n_prof].rstrip()
        position_qc = float_map_inst["NPROF_df"]["POSITION_QC"][n_prof]
        x1_nprof.append(str(n_prof + 1))
        y1_position_qc.append("  ")

        color1_positioning_system.append(position_system_color_map.get(positioning_system, "#ff00f7"))
        color1_position_qc.append(position_qc_color_map.get(position_qc, "#808080"))

    marker_line_w = max(0.9 * (std_fig_width - 170) / max(len(float_map_inst["NPROF_list"]), 1), 1.0)

    fig.add_trace(
        go.Scatter(
            x=x1_nprof,
            y=y1_position_qc,
            mode="markers",
            marker_symbol="line-ns",
            marker_color=color1_position_qc,
            marker_line_color=color1_position_qc,
            marker_line_width=marker_line_w,
            marker_size=15,
            orientation="h",
            showlegend=False,
        ),
        row=2,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=x1_nprof,
            y=y1_position_qc,
            mode="markers",
            marker_symbol="line-ns",
            marker_color=color1_positioning_system,
            marker_line_color=color1_position_qc,
            marker_line_width=marker_line_w,
            marker_size=15,
            orientation="h",
            showlegend=False,
        ),
        row=2,
        col=1,
    )


def add_profile_depth_sp(fig, float_map_inst, std_fig_width=1000):
    x2_nprof = []
    y2_depth = []
    color_depth = "#41AACE"

    for n_prof in float_map_inst["NPROF_list"]:
        x2_nprof.append(str(n_prof + 1))
        nprof_nlevel_df = float_map_inst["NPROF_NLEVEL_df"]
        depth_profile = nprof_nlevel_df[nprof_nlevel_df["N_PROF"] == n_prof]["PRES_ADJUSTED"]
        max_d = np.nanmax(depth_profile) if len(depth_profile) > 0 and not np.all(np.isnan(depth_profile)) else 0.0
        y2_depth.append(max_d)

    max_prof_depth = np.max(y2_depth) if y2_depth and not np.all(np.isnan(y2_depth)) else 2000.0

    fig.add_trace(
        go.Bar(
            x=x2_nprof,
            y=y2_depth,
            orientation="v",
            marker=dict(
                color=color_depth,
                line=dict(color=color_depth),
                cornerradius="0%",
            ),
            showlegend=False,
        ),
        row=3,
        col=1,
    )

    fig.update_yaxes(
        range=[max_prof_depth, 0],
        visible=False,
        row=3,
        col=1,
    )

    return np.rint(max_prof_depth)


def add_param_QC_sp(fig, float_map_inst, PARAM, subplotNum, std_fig_width=1000):
    x3_nprof = []
    y3_placehodler1 = []
    y3_placehodler2 = []
    color3_profile_flag_QC = []
    color3_param_data_mode = []

    for n_prof in float_map_inst["NPROF_list"]:
        x3_nprof.append(str(n_prof + 1))
        y3_placehodler1.append(" ")
        y3_placehodler2.append("  ")

        possible_qc_keys = [f"PROFILE_{PARAM}_QC"]
        if PARAM == "CHLA_FLUORESCENCE":
            possible_qc_keys.append("PROFILE_FLUORESCENCE_CHLA_QC")
        elif PARAM == "FLUORESCENCE_CHLA":
            possible_qc_keys.append("PROFILE_CHLA_FLUORESCENCE_QC")

        profile_flag_QC = " "
        for key in possible_qc_keys:
            if key in float_map_inst["NPROF_df"] and n_prof in float_map_inst["NPROF_df"][key]:
                val = float_map_inst["NPROF_df"][key][n_prof]
                if val and str(val).strip() != "":
                    profile_flag_QC = str(val).strip()
                    break

        if PARAM in BIO_OPTICAL_PARAMS and profile_flag_QC in [" ", "", "9"]:
            profile_flag_QC = "A"

        profile_flag_QC_color = param_qc_color_map.get(profile_flag_QC, "#1b7837" if PARAM in BIO_OPTICAL_PARAMS else "#808080")
        color3_profile_flag_QC.append(profile_flag_QC_color)

        possible_pdm_keys = [PARAM]
        if PARAM in ["CHLA_FLUORESCENCE", "FLUORESCENCE_CHLA"]:
            possible_pdm_keys.extend(["CHLA_FLUORESCENCE", "FLUORESCENCE_CHLA"])

        param_data_mode = "-99999"
        for key in possible_pdm_keys:
            if key in float_map_inst["PDM_MAP"] and n_prof in float_map_inst["PDM_MAP"][key]:
                m = float_map_inst["PDM_MAP"][key][n_prof]
                if m and str(m).strip() in VALID_DATA_MODES:
                    param_data_mode = str(m).strip()
                    break

        if PARAM in BIO_OPTICAL_PARAMS and param_data_mode not in VALID_DATA_MODES:
            param_data_mode = "R"

        param_data_mode_color = data_type_color_map.get(param_data_mode, "#ff4d6d" if PARAM in BIO_OPTICAL_PARAMS else "#808080")
        color3_param_data_mode.append(param_data_mode_color)

    marker_line_w = max(0.9 * (std_fig_width - 170) / max(len(float_map_inst["NPROF_list"]), 1), 1.0)

    fig.add_trace(
        go.Scatter(
            x=x3_nprof,
            y=y3_placehodler1,
            mode="markers",
            marker_symbol="line-ns",
            marker_color=color3_profile_flag_QC,
            marker_line_color=color3_profile_flag_QC,
            marker_line_width=marker_line_w,
            marker_size=15,
            orientation="h",
            showlegend=False,
        ),
        row=subplotNum,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=x3_nprof,
            y=y3_placehodler2,
            mode="markers",
            marker_symbol="line-ns",
            marker_color=color3_param_data_mode,
            marker_line_color=color3_param_data_mode,
            marker_line_width=marker_line_w,
            marker_size=15,
            orientation="h",
            showlegend=False,
        ),
        row=subplotNum,
        col=1,
    )


def update_layout_DMQC_STATUS(
    fig,
    float_map_inst,
    max_prof_depth,
    subplotList,
    num_rows,
    std_fig_width=1000,
    title_prefix="OUTPUT",
):
    n_profs = len(float_map_inst["NPROF_list"])
    fig.update_xaxes(
        range=[-0.05 * n_profs, n_profs * 1.05],
        dtick=max(1, int(n_profs * 0.33)),
    )

    calc_height = max(800, int(60 * num_rows + 150))

    fig.update_layout(
        autosize=False,
        height=calc_height,
        width=std_fig_width,
        bargap=0,
        bargroupgap=0,
        font=dict(color=TEXT_COLOR),
        title=dict(
            text=f"{title_prefix} — WMOID {float_map_inst['wmoID_str']}",
            font=dict(color=TEXT_COLOR, size=24),
            x=0.5,
            xanchor="center",
            yanchor="top",
        ),
        annotations=[
            dict(
                text="Data Type (R/A/D)",
                xref="paper", yref="paper",
                x=0,
                xanchor="right",
                y=sum(fig.layout["yaxis1"].domain) / 2,
                yanchor="middle",
                showarrow=False,
                textangle=0,
                font=dict(size=12),
            ),
            dict(
                text="Positioning System",
                xref="paper", yref="paper",
                x=0,
                xanchor="right",
                y=sum(fig.layout["yaxis2"].domain) / 2,
                yanchor="bottom",
                showarrow=False,
                textangle=0,
                font=dict(size=12),
            ),
            dict(
                text="Position QC",
                xref="paper", yref="paper",
                x=0,
                xanchor="right",
                y=sum(fig.layout["yaxis2"].domain) / 2,
                yanchor="top",
                showarrow=False,
                textangle=0,
                font=dict(size=12),
            ),
            dict(
                text="Profile Depth",
                xref="paper", yref="paper",
                x=0,
                xanchor="right",
                y=sum(fig.layout["yaxis3"].domain) / 2,
                yanchor="bottom",
                showarrow=False,
                textangle=0,
                font=dict(size=12),
            ),
            dict(
                text=f"Max: ~{max_prof_depth:.0f} dbar",
                xref="paper", yref="paper",
                x=0,
                xanchor="right",
                y=sum(fig.layout["yaxis3"].domain) / 2,
                yanchor="top",
                showarrow=False,
                textangle=0,
                font=dict(size=12, color="#41AACE"),
            ),
        ],
        plot_bgcolor=BG_COLOR,
        paper_bgcolor=BG_COLOR,
        margin=dict(l=170, r=20, t=100, b=80),
    )

    for data_mode, hex_color in label_data_type_color_map.items():
        fig.add_trace(
            go.Scatter(
                x=[None], y=[None],
                mode="markers",
                marker=dict(size=10, color=hex_color),
                name=f"{data_mode}",
                legendgroup="DataMode",
                showlegend=True,
            )
        )
    fig.update_traces(legendgrouptitle_text="Data Mode: ", selector=dict(legendgroup="DataMode"))

    for qc_code, hex_color in label_qc_color_map.items():
        fig.add_trace(
            go.Scatter(
                x=[None], y=[None],
                mode="markers",
                marker=dict(size=10, color=hex_color),
                name=f"{qc_code}",
                legendgroup="PositioningSystemQC",
                showlegend=True,
            )
        )
    fig.update_traces(legendgrouptitle_text="Positioning System QC: ", selector=dict(legendgroup="PositioningSystemQC"))

    for qc_code, hex_color in label_param_qc_color_map.items():
        fig.add_trace(
            go.Scatter(
                x=[None], y=[None],
                mode="markers",
                marker=dict(size=10, color=hex_color),
                name=f"{qc_code}",
                legendgroup="ProfileQualityFlag",
                showlegend=True,
            )
        )
    fig.update_traces(legendgrouptitle_text="Profile PARAM Grade: ", selector=dict(legendgroup="ProfileQualityFlag"))

    new_annotations = []
    for PARAM, subplotidx in zip(float_map_inst["param_list"], subplotList):
        tempPARAM = "FLUOR" if PARAM in ["CHLA_FLUORESCENCE", "FLUORESCENCE_CHLA"] else PARAM
        domain_center = sum(fig.layout[f"yaxis{subplotidx}"].domain) / 2

        new_annotations.extend([
            dict(
                text=f"{tempPARAM} Data Mode",
                xref="paper", yref="paper",
                x=0,
                xanchor="right",
                y=domain_center,
                yanchor="bottom",
                showarrow=False,
                textangle=0,
                font=dict(size=11),
            ),
            dict(
                text=f"Profile {tempPARAM} QC",
                xref="paper", yref="paper",
                x=0,
                xanchor="right",
                y=domain_center,
                yanchor="top",
                showarrow=False,
                textangle=0,
                font=dict(size=11),
            ),
        ])
    fig.layout.annotations = list(fig.layout.annotations) + new_annotations

    float_status = float_map_inst.get("activity_status", "Active")
    if float_status == "Active":
        status_color = "#147628"
        annotation_text = f"Status: {float_status}"
    elif float_status == "Inactive":
        status_color = "#FA0226"
        annotation_text = f"Status: {float_status}"
    else:
        parts = float_status.split(" ", 1)
        base_status = parts[0]
        overdue_detail = parts[1] if len(parts) > 1 else ""
        status_color = "#f5c133"
        annotation_text = (
            f'<span style="font-size: 20px;">Status: {base_status}</span>'
            f'<span style="font-size: 14px; text-align: right;"><br>{overdue_detail}</span>'
        )

    fig.add_annotation(
        text=annotation_text,
        xref="paper", yref="paper",
        x=1, y=1,
        xanchor="right", yanchor="top",
        showarrow=False,
        font=dict(size=20, color=status_color),
        yshift=60,
        xshift=140,
    )

    current_date = dt.now().strftime("%Y-%m-%d")
    fig.add_annotation(
        text=f"Figure Created: {current_date}",
        xref="paper", yref="paper",
        x=0, y=0,
        xanchor="left", yanchor="top",
        showarrow=False,
        font=dict(size=12),
        xshift=-150, yshift=-60,
    )

    prof_date_map = dict(zip(float_map_inst["NPROF_list"], float_map_inst["JULD_list"]))
    if prof_date_map:
        first_prof = next(iter(prof_date_map))
        first_date = prof_date_map[first_prof].strftime("%Y-%m-%d") if isinstance(prof_date_map[first_prof], dt) else str(prof_date_map[first_prof])
        last_prof = next(reversed(prof_date_map))
        last_date = prof_date_map[last_prof].strftime("%Y-%m-%d") if isinstance(prof_date_map[last_prof], dt) else str(prof_date_map[last_prof])

        fig.add_annotation(
            text=f"Cycle {first_prof + 1}:  {first_date}",
            xref="paper", yref="paper",
            x=0, y=0,
            xanchor="left", yanchor="bottom",
            showarrow=False,
            font=dict(size=12),
            xshift=0, yshift=-50,
        )
        fig.add_annotation(
            text=f"Cycle {last_prof + 1}:  {last_date}",
            xref="paper", yref="paper",
            x=1, y=0,
            xanchor="right", yanchor="bottom",
            showarrow=False,
            font=dict(size=12),
            xshift=0, yshift=-50,
        )


def make_DMQC_STATUS_fig(
    float_map_inst,
    output_filepath=None,
    show_grid=True,
    title_prefix="OUTPUT",
):
    num_rows = 3 + len(float_map_inst["param_list"])
    row_heights_list = [1 / num_rows] * num_rows

    fig = make_subplots(
        rows=num_rows,
        cols=1,
        shared_xaxes=True,
        x_title="Cycle Number",
        shared_yaxes=False,
        vertical_spacing=0.02,
        row_heights=row_heights_list,
        print_grid=show_grid,
    )

    add_Data_mode_sp(fig, float_map_inst)
    add_positioning_system_sp(fig, float_map_inst)
    max_prof_depth = add_profile_depth_sp(fig, float_map_inst)

    subplotNumList = []
    for i in range(len(float_map_inst["param_list"])):
        PARAM = float_map_inst["param_list"][i]
        subplotNum = i + 4
        try:
            subplotNumList.append(subplotNum)
            add_param_QC_sp(fig, float_map_inst, PARAM, subplotNum)
        except KeyError:
            continue

    update_layout_DMQC_STATUS(
        fig,
        float_map_inst,
        max_prof_depth,
        subplotNumList,
        num_rows,
        title_prefix=title_prefix,
    )

    logo_path = "/a2/ARGO_OPERATIONS/float_vis/drive/pictures/noaa_25_logo3.png"
    if os.path.exists(logo_path):
        try:
            logo = Image.open(logo_path)
            fig.add_layout_image(
                dict(
                    source=logo,
                    xref="paper", yref="paper",
                    x=0, y=1,
                    opacity=1,
                    xanchor="right", yanchor="bottom",
                    sizex=0.1, sizey=0.1,
                    layer="above",
                )
            )
        except Exception:
            pass

    out_file = (
        output_filepath
        if output_filepath
        else os.path.join(OUTPUT_PLOTS_CSV_DIR, f"{title_prefix}_{float_map_inst['wmoID_str']}_DMQC_STATUS.png")
    )
    os.makedirs(os.path.dirname(out_file), exist_ok=True)
    fig.write_image(
        out_file,
        format="png",
        width=1000,
        height=max(800, int(60 * num_rows + 150)),
        scale=2,
    )
    return fig


def generate_dmqc_status_plot(
    WMOfloatid,
    b_or_bd_files,
    output_dir,
    detected_ph_in_situ_total_profs=None,
    title_prefix="OUTPUT",
    file_prefix="OUTPUT",
):
    if not b_or_bd_files:
        return

    os.makedirs(output_dir, exist_ok=True)
    out_png = os.path.join(output_dir, f"{file_prefix}_{WMOfloatid}_DMQC_STATUS.png")

    candidate_params = [
        "PRES", "TEMP", "PSAL", "DOXY", "BBP700", "CHLA",
        "PH_IN_SITU_TOTAL", "NITRATE", "CHLA_FLUORESCENCE",
    ]
    present_params = set()

    nprof_list = []
    juld_list = []
    nprof_df_data = {"POSITIONING_SYSTEM": {}, "POSITION_QC": {}}
    pdm_map = {p: {} for p in candidate_params}
    nprof_nparam_records = []
    nprof_nlevel_records = []

    for fpath in b_or_bd_files:
        try:
            ds = nc.Dataset(fpath, "r")
            ds.set_auto_mask(False)
            cycle_num = int(fpath[-6:-3])
            prof_idx = cycle_num - 1
            nprof_list.append(prof_idx)

            n_prof_in_file = ds.dimensions["N_PROF"].size

            c_date = dt.now()
            if "JULD" in ds.variables and ds.variables["JULD"][:].size > 0:
                juld_val = ds.variables["JULD"][0]
                if not is_missing_value(juld_val) and juld_val != 999999.0:
                    ref_date = dt(1950, 1, 1, tzinfo=timezone.utc)
                    c_date = ref_date + datetime.timedelta(days=float(juld_val))
            juld_list.append(c_date)

            pos_sys = "GPS"
            if "POSITIONING_SYSTEM" in ds.variables:
                raw_sys = ds.variables["POSITIONING_SYSTEM"][0]
                pos_sys = "".join([
                    (c.decode("utf-8", errors="ignore") if isinstance(c, (bytes, np.bytes_)) else str(c))
                    for c in np.ravel(raw_sys)
                ]).strip() or "GPS"
            nprof_df_data["POSITIONING_SYSTEM"][prof_idx] = pos_sys

            pos_qc = "1"
            if "POSITION_QC" in ds.variables:
                raw_qc = ds.variables["POSITION_QC"][0]
                pos_qc = _decode_qc_char(np.ravel(raw_qc)[0]).strip() or "1"
            nprof_df_data["POSITION_QC"][prof_idx] = pos_qc

            for iprof_d in range(n_prof_in_file):
                pres_vals, _ = get_pres_and_qc_for_profile(ds, iprof_d)
                for p_v in pres_vals:
                    if not is_missing_value(p_v):
                        nprof_nlevel_records.append({"N_PROF": prof_idx, "PRES_ADJUSTED": p_v})

            for p in candidate_params:
                fb = detected_ph_in_situ_total_profs if p == "PH_IN_SITU_TOTAL" else None
                detected_nprofs = _plot_detect_variable_nprofs(ds, p, fallback_profs=fb)
                if not detected_nprofs:
                    continue

                present_params.add(p)

                mode_val = _plot_get_param_data_mode(ds, detected_nprofs, p)
                pdm_map[p][prof_idx] = mode_val
                if mode_val in VALID_DATA_MODES:
                    nprof_nparam_records.append({"N_PROF": prof_idx, "PARAMETER_DATA_MODE": mode_val})

                grade = _plot_resolve_param_grade(ds, p, detected_nprofs, mode_val)

                qc_col_key = f"PROFILE_{p}_QC"
                nprof_df_data.setdefault(qc_col_key, {})[prof_idx] = grade
                if p == "CHLA_FLUORESCENCE":
                    nprof_df_data.setdefault("PROFILE_FLUORESCENCE_CHLA_QC", {})[prof_idx] = grade

            ds.close()
        except Exception:
            traceback.print_exc()

    if not nprof_list:
        return

    ordered_param_list = [p for p in candidate_params if p in present_params]

    float_map_inst = {
        "wmoID_str": str(WMOfloatid),
        "activity_status": "Active",
        "param_list": ordered_param_list,
        "NPROF_list": nprof_list,
        "JULD_list": juld_list,
        "NPROF_df": nprof_df_data,
        "PDM_MAP": pdm_map,
        "NPROF_NPARAM_df": pd.DataFrame(nprof_nparam_records),
        "NPROF_NLEVEL_df": pd.DataFrame(nprof_nlevel_records),
    }

    try:
        make_DMQC_STATUS_fig(
            float_map_inst,
            output_filepath=out_png,
            title_prefix=title_prefix,
        )
        print(f"[{WMOfloatid}] Saved {file_prefix} DMQC status plot to {out_png}")
    except Exception:
        traceback.print_exc()


# ==============================================================================
# SECTION 3.5: Section Contour & QC Summary Plots (R_mode & D_mode)
# ==============================================================================

QC_COLOR_MAP = {
    "0": "#b3b3b3",
    "1": "#33A02C",
    "2": "#B2DF8A",
    "3": "#FDBF6F",
    "4": "#E31A1C",
    "5": "#1F78B4",
    "8": "#CAB2D6",
    "9": "#000000",
}


def create_interpolated_grid(df, val_col, grid_nx=100, grid_ny=100):
    clean_df = df.dropna(subset=[val_col, "CYCLE_NUMBER", "PRES"]).copy()
    clean_df = clean_df[~clean_df[val_col].isin([MISSING_VAL, 99999.0])]

    if clean_df.empty:
        return None

    grouped = clean_df.groupby(["CYCLE_NUMBER", "PRES"])[val_col].mean().reset_index()

    if len(grouped) < 5 or grouped["CYCLE_NUMBER"].nunique() < 2 or grouped["PRES"].nunique() < 2:
        return None

    x = grouped["CYCLE_NUMBER"].values
    y = grouped["PRES"].values
    z = grouped[val_col].values

    if np.nanmax(z) == np.nanmin(z):
        return None

    xi = np.linspace(np.nanmin(x), np.nanmax(x), grid_nx)
    yi = np.linspace(np.nanmin(y), np.nanmax(y), grid_ny)
    xi_grid, yi_grid = np.meshgrid(xi, yi)

    zi_grid = griddata((x, y), z, (xi_grid, yi_grid), method="linear")

    if np.isnan(zi_grid).any():
        zi_nearest = griddata((x, y), z, (xi_grid, yi_grid), method="nearest")
        zi_grid = np.where(np.isnan(zi_grid), zi_nearest, zi_grid)

    return xi_grid, yi_grid, zi_grid


def generate_section_qc_plot(
    df_base, var_name, qc_var_name, title_prefix, file_suffix,
    output_dir, WMOfloatid, col_palette="viridis", unit_str=""
):
    if var_name not in df_base.columns:
        return

    df_plot = df_base.copy()
    if qc_var_name in df_plot.columns:
        df_plot["QC_VAL"] = (
            df_plot[qc_var_name]
            .astype(str)
            .str.extract(r"([0-9])")[0]
            .fillna("9")
        )
    else:
        df_plot["QC_VAL"] = "9"

    is_missing_mask = (
        df_plot[var_name].isna()
        | (df_plot[var_name] == MISSING_VAL)
        | (df_plot[var_name] == 99999.0)
        | (df_plot["QC_VAL"] == "9")
    )

    df_valid = df_plot[~is_missing_mask].copy()
    df_missing = df_plot[is_missing_mask].copy()

    df_valid = df_valid.dropna(subset=[var_name, "PRES", "CYCLE_NUMBER"]).copy()
    df_valid = df_valid[(df_valid["PRES"] != MISSING_VAL) & (df_valid["PRES"] != 99999.0)]

    df_missing = df_missing.dropna(subset=["PRES", "CYCLE_NUMBER"]).copy()
    df_missing = df_missing[(df_missing["PRES"] != MISSING_VAL) & (df_missing["PRES"] != 99999.0)]

    if df_valid.empty and df_missing.empty:
        return

    interp_res = create_interpolated_grid(df_valid, var_name) if not df_valid.empty else None

    pres_all = df_plot["PRES"].replace([MISSING_VAL, 99999.0], np.nan)
    max_pres = np.nanmax(pres_all) if not pres_all.dropna().empty else 2000.0
    if np.isnan(max_pres) or max_pres <= 0:
        max_pres = 2000.0

    fig, (ax_data, ax_qc) = plt.subplots(
        nrows=2, ncols=1, figsize=(12, 8), dpi=150, sharex=True,
        gridspec_kw={"height_ratios": [1, 1]}
    )
    fig.patch.set_facecolor("white")

    divider_data = make_axes_locatable(ax_data)
    cax_data = divider_data.append_axes("right", size="3%", pad=0.15)

    divider_qc = make_axes_locatable(ax_qc)
    cax_qc = divider_qc.append_axes("right", size="3%", pad=0.15)
    cax_qc.axis("off")

    if interp_res is not None:
        xi_grid, yi_grid, zi_grid = interp_res
        cmap_name = col_palette if col_palette in plt.colormaps() else "viridis"
        cf = ax_data.contourf(xi_grid, yi_grid, zi_grid, levels=15, cmap=cmap_name)
        cbar = fig.colorbar(cf, cax=cax_data)
        cbar.set_label(unit_str, fontsize=10)
        ax_data.set_title(f"Float {WMOfloatid} - {title_prefix} Section Profile", fontsize=12, fontweight="bold")
    elif not df_valid.empty:
        sc = ax_data.scatter(df_valid["CYCLE_NUMBER"], df_valid["PRES"], c=df_valid[var_name], cmap=col_palette, s=15, alpha=0.8)
        cbar = fig.colorbar(sc, cax=cax_data)
        cbar.set_label(unit_str, fontsize=10)
        ax_data.set_title(f"Float {WMOfloatid} - {title_prefix} Section Profile", fontsize=12, fontweight="bold")
    else:
        cax_data.axis("off")
        ax_data.set_title(f"Float {WMOfloatid} - {title_prefix} Section Profile (No Valid Data)", fontsize=12, fontweight="bold")

    if not df_missing.empty:
        ax_data.scatter(
            df_missing["CYCLE_NUMBER"],
            df_missing["PRES"],
            marker="x",
            c="#7f7f7f",
            s=12,
            alpha=0.35,
            linewidths=0.7,
            label="Missing Data (99999)",
        )
        ax_data.legend(loc="upper right", fontsize=8, frameon=True, facecolor="white", edgecolor="none")

    ax_data.set_ylim(max_pres, 0)
    ax_data.set_ylabel("Pressure (dbar)", fontsize=11)
    ax_data.grid(True, linestyle="--", alpha=0.4)

    unique_qcs = sorted(df_plot["QC_VAL"].unique(), key=lambda q: int(q) if q.isdigit() else 99)
    for q_flag in unique_qcs:
        sub = df_plot[df_plot["QC_VAL"] == q_flag]
        sub = sub[(sub["PRES"] != MISSING_VAL) & (sub["PRES"] != 99999.0)]
        ax_qc.scatter(
            sub["CYCLE_NUMBER"], sub["PRES"],
            c=QC_COLOR_MAP.get(q_flag, "#000000"),
            label=f"Flag {q_flag}",
            s=12, alpha=0.7, edgecolors="none"
        )

    ax_qc.set_ylim(max_pres, 0)
    ax_qc.set_ylabel("Pressure (dbar)", fontsize=11)
    ax_qc.set_xlabel("Cycle Number", fontsize=11)
    ax_qc.set_title(f"{title_prefix} QC Flags Section Map", fontsize=12, fontweight="bold")
    ax_qc.grid(True, linestyle="--", alpha=0.4)

    legend_handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=QC_COLOR_MAP.get(q, "#000000"),
               markersize=8, label=f"QC {q}")
        for q in unique_qcs
    ]
    ax_qc.legend(
        handles=legend_handles,
        title="QC Flag",
        bbox_to_anchor=(0.0, 1.0),
        loc="upper left",
        bbox_transform=cax_qc.transAxes,
        frameon=True,
        fontsize=9,
    )

    today_stamp = dt.now().strftime("%Y-%m-%d")
    plt.suptitle(
        f"BGC-Argo Float {WMOfloatid} - {title_prefix} Section DMQC Summary (Verified BD Output)\nGenerated on: {today_stamp}",
        fontsize=13, fontweight="bold", y=0.98,
    )

    out_file = os.path.join(output_dir, f"Float_{WMOfloatid}_{file_suffix}_Section_Summary.png")
    plt.savefig(out_file, dpi=150, bbox_inches="tight")
    plt.close()


def extract_bd_parameter_dataframe(processed_bd_files, param_name, adj_param_name=None, fallback_profs=None):
    records = []

    for fpath in processed_bd_files:
        try:
            ds = nc.Dataset(fpath, "r")
            ds.set_auto_mask(False)
            cycle_num = int(fpath[-6:-3])

            matching_profs = get_profiles_for_parameter(ds, param_name, fallback_profs=fallback_profs)
            if not matching_profs:
                matching_profs = [detect_parameter_profile(ds, param_name, fallback_profs=fallback_profs)]

            raw_v_name = param_name
            adj_v_name = adj_param_name if adj_param_name else f"{param_name}_ADJUSTED"
            raw_qc_name = f"{raw_v_name}_QC"
            adj_qc_name = f"{adj_v_name}_QC"

            for iprof in matching_profs:
                pres_arr, _ = get_pres_and_qc_for_profile(ds, iprof)
                n_levels = len(pres_arr)

                def get_arr(v_name):
                    if v_name not in ds.variables:
                        return None
                    v = ds.variables[v_name]
                    arr = v[iprof, :] if v.ndim > 1 else v[:]
                    if hasattr(arr, "filled"):
                        arr = arr.filled(MISSING_VAL if arr.dtype.kind in ["f", "i"] else b" ")
                    return np.array(arr)

                raw_arr = get_arr(raw_v_name)
                raw_qc_arr = get_arr(raw_qc_name)
                adj_arr = get_arr(adj_v_name)
                adj_qc_arr = get_arr(adj_qc_name)

                for k in range(n_levels):
                    p_val = float(pres_arr[k])
                    if is_missing_value(p_val):
                        continue

                    def parse_val(arr):
                        if arr is None or k >= len(arr):
                            return np.nan
                        val = arr[k]
                        try:
                            f = float(val)
                            return np.nan if is_missing_value(f) else f
                        except (ValueError, TypeError):
                            return np.nan

                    def parse_qc(arr):
                        if arr is None or k >= len(arr):
                            return "9"
                        val = arr[k]
                        if isinstance(val, (bytes, np.bytes_)):
                            val = val.decode("utf-8", errors="ignore").strip()
                        else:
                            val = str(val).strip()
                        return val if val in VALID_QC_CHARS else "9"

                    records.append({
                        "CYCLE_NUMBER": cycle_num,
                        "N_PROF": iprof,
                        "PRES": p_val,
                        param_name: parse_val(raw_arr),
                        f"{param_name}_QC": parse_qc(raw_qc_arr),
                        f"{param_name}_ADJUSTED": parse_val(adj_arr),
                        f"{param_name}_ADJUSTED_QC": parse_qc(adj_qc_arr),
                    })

            ds.close()
        except Exception:
            traceback.print_exc()

    return pd.DataFrame(records)


def generate_all_qc_summary_plots(processed_bd_files, WMOfloatid, output_root, detected_ph_in_situ_total_profs=None):
    if not processed_bd_files:
        return

    os.makedirs(output_root, exist_ok=True)

    tasks = [
        ("NITRATE", "viridis", r"Nitrate ($\mu$mol/kg)", None),
        ("PH_IN_SITU_TOTAL", "magma", "PH_IN_SITU_TOTAL (In-Situ Total Scale)", detected_ph_in_situ_total_profs),
    ]

    for param_base, palette, unit, fb_profs in tasks:
        try:
            df_param = extract_bd_parameter_dataframe(processed_bd_files, param_base, fallback_profs=fb_profs)
            if df_param.empty:
                continue

            generate_section_qc_plot(
                df_param,
                param_base,
                f"{param_base}_QC",
                f"{param_base} R_mode",
                f"{param_base}_R_mode",
                output_root,
                WMOfloatid,
                col_palette=palette,
                unit_str=unit,
            )

            generate_section_qc_plot(
                df_param,
                f"{param_base}_ADJUSTED",
                f"{param_base}_ADJUSTED_QC",
                f"{param_base} D_mode",
                f"{param_base}_D_mode",
                output_root,
                WMOfloatid,
                col_palette=palette,
                unit_str=unit,
            )
            print(f"[{WMOfloatid}] Saved {param_base} R_mode & D_mode section plots to {output_root}")
        except Exception:
            traceback.print_exc()


# ==============================================================================
# SECTION 4: Processing Loop
# ==============================================================================

processed_output_paths = []
print(f"Master plots & CSV output directory created at: {OUTPUT_PLOTS_CSV_DIR}")

for idx_f, WMOfloatid in enumerate(WMO_FLOAT_IDS, start=1):
    main_float_dir = f"/data/a1/ARGO_DELAY/DMQC_BGC/data/{WMOfloatid}/"
    nit_ph_in_situ_total_dmqc_csv_path = (
        f"/data/a1/ARGO_DELAY/DMQC_BGC/data/csv/NITRATE_PH_{WMOfloatid}.csv"
    )

    output_lut_dir = os.path.join(main_float_dir, "NITRATE_PH")
    today_str = dt.now().strftime("%Y-%m-%d")
    final_out_dir = os.path.join(output_lut_dir, today_str)

    if not os.path.exists(nit_ph_in_situ_total_dmqc_csv_path):
        print(f"[{WMOfloatid}] Skipping: CSV not found at {nit_ph_in_situ_total_dmqc_csv_path}")
        continue

    os.makedirs(main_float_dir, exist_ok=True)
    os.makedirs(output_lut_dir, exist_ok=True)
    os.makedirs(final_out_dir, exist_ok=True)

    df_bio = pd.read_csv(nit_ph_in_situ_total_dmqc_csv_path, low_memory=False)
    df_bio = standardize_csv_headers(df_bio, csv_path=nit_ph_in_situ_total_dmqc_csv_path, overwrite_csv=False)
    df_bio["CYCLE_NUMBER"] = pd.to_numeric(df_bio["CYCLE_NUMBER"], errors="coerce")

    all_bd_files = sorted(
        glob.glob(os.path.join(INPUT_STORAGE_DIR, f"BD*{WMOfloatid}_*.nc"))
    )
    all_br_files = sorted(
        glob.glob(os.path.join(INPUT_STORAGE_DIR, f"AOML_BR*{WMOfloatid}_*.nc"))
    )
    if not all_br_files:
        all_br_files = sorted(
            glob.glob(os.path.join(INPUT_STORAGE_DIR, f"BR*{WMOfloatid}_*.nc"))
        )

    if not all_bd_files and not all_br_files:
        print(f"[{WMOfloatid}] Skipping: No BD or BR files found in {INPUT_STORAGE_DIR}")
        continue

    sorted_b_files = organize_b_files(all_bd_files, all_br_files)

    # Step 0: Detect which N_PROF slice(s) PH_IN_SITU_TOTAL_ADJUSTED sits in for this float
    float_ph_in_situ_total_nprofs = detect_float_ph_in_situ_total_nprof(sorted_b_files, WMOfloatid)

    # Step 0.5: Generate INPUT_{float_num}_DMQC_STATUS.png from unmodified input B-files
    generate_dmqc_status_plot(
        WMOfloatid,
        sorted_b_files,
        OUTPUT_PLOTS_CSV_DIR,
        detected_ph_in_situ_total_profs=float_ph_in_situ_total_nprofs,
        title_prefix="INPUT",
        file_prefix="INPUT",
    )

    new_bd_files = []

    for bgc_filename in sorted_b_files:
        idx_profile = int(bgc_filename[-6:-3])
        base_fname = os.path.basename(bgc_filename)
        if base_fname.startswith("BD"):
            print(
                f"[{WMOfloatid}] Notice: Input file {base_fname} has 'BD' prefix in storage; "
                f"if GDAC expects 'BR{WMOfloatid}_{idx_profile:03d}.nc' for real-time/raw mode, verify source file."
            )

        w_bgc_filename = create_working_bd_file(
            bgc_filename, dest_dir=main_float_dir
        )

        try:
            # Ensure STATION_PARAMETERS lists all parameters that hold data on each N_PROF
            ensure_station_parameters_complete(
                w_bgc_filename,
                detected_ph_in_situ_total_profs=float_ph_in_situ_total_nprofs,
            )

            ds = nc.Dataset(w_bgc_filename, "r+")
            protected_qc_snapshots = capture_protected_qc_snapshots(ds)

            # Repair unused/empty CHLA / fluorescence profile QC flags (e.g. PROFILE_CHLA_QC[2] -> ' ')
            repair_chla_profile_qc_blank_profiles(ds)

            profs_nit = get_profiles_for_parameter(ds, "NITRATE")
            profs_ph_in_situ_total = get_profiles_for_parameter(
                ds, "PH_IN_SITU_TOTAL", fallback_profs=float_ph_in_situ_total_nprofs
            )
            managed_profs = set(profs_nit) | set(profs_ph_in_situ_total)

            cycle_df = df_bio.loc[df_bio["CYCLE_NUMBER"] == idx_profile]

            # 1. Set PARAMETER_DATA_MODE and DATA_MODE to 'D' ONLY for NITRATE and PH_IN_SITU_TOTAL
            write_parameter_data_modes(
                ds,
                WMOfloatid=WMOfloatid,
                cycle_num=idx_profile,
                cycle_df=cycle_df,
                detected_ph_in_situ_total_profs=float_ph_in_situ_total_nprofs,
            )

            # 2. Populate NITRATE_ADJUSTED, PH_IN_SITU_TOTAL_ADJUSTED, and SCIENTIFIC_CALIB_* metadata
            write_scientific_calib_nitrate_ph_in_situ_total(
                ds,
                WMOfloatid,
                idx_profile,
                df_bio,
                detected_ph_in_situ_total_profs=float_ph_in_situ_total_nprofs,
            )
            write_NITRATE_from_csv(ds, WMOfloatid, idx_profile, df_bio)
            write_PH_IN_SITU_TOTAL_from_csv(
                ds,
                WMOfloatid,
                idx_profile,
                df_bio,
                detected_ph_in_situ_total_profs=float_ph_in_situ_total_nprofs,
            )

            # 3. Enforce strict per-parameter missing-data & QC alignment on NITRATE and PH_IN_SITU_TOTAL
            standardize_missing_data_and_qc(ds)

            # 4. Revert unpopulated 'D' NITRATE/PH_IN_SITU_TOTAL parameters back to 'R'
            enforce_empty_adjusted_modes_to_realtime(ds)

            # 5. Align DATA_MODE and PARAMETER_DATA_MODE
            sync_data_mode_with_parameter_modes(ds, WMOfloatid=WMOfloatid)

            # 6. Update PROFILE_NITRATE_QC and PROFILE_PH_IN_SITU_TOTAL_QC independently for each N_PROF
            update_profile_qc_grades(ds, WMOfloatid=WMOfloatid)

            # 7. Metadata and attributes (strictly for NITRATE / PH_IN_SITU_TOTAL profiles)
            dm_after = ds.variables["DATA_MODE"][:]
            dm_after_arr = dm_after.filled(b" ") if hasattr(dm_after, "filled") else dm_after
            modes_after = [_decode_qc_char(m).strip() for m in np.ravel(dm_after_arr)]

            write_history_metadata(
                ds,
                profs_nit,
                profs_ph_in_situ_total,
                WMOfloatid=WMOfloatid,
            )
            if "DATA_STATE_INDICATOR" in ds.variables:
                for i in managed_profs:
                    if i < len(modes_after) and modes_after[i] == "D":
                        ds.variables["DATA_STATE_INDICATOR"][i, :] = nc.stringtochar(
                            np.array("2C  ", dtype="S4")
                        )

            add_missing_valid_range_attributes(ds)
            remove_forbidden_attributes(ds)

            # 8. Restore protected QC snapshots without reverting repaired blank profile QC flags
            restore_protected_qc_snapshots(ds, protected_qc_snapshots)

            ds.sync()
            ds.close()

            # Compact STATION_PARAMETERS (remove internal empty slots) & shrink oversized N_PARAM
            compact_station_parameters_and_nparam(w_bgc_filename)
            new_bd_files.append(w_bgc_filename)

        except Exception:
            traceback.print_exc()
            if "ds" in locals() and ds.isopen():
                ds.close()

    # Step 8: Finalize output NetCDF files as BD*.nc
    final_processed_files = []
    for w_file in new_bd_files:
        path, name = os.path.split(w_file)
        new_name = re.sub(r"^w_(AOML_)?B[DR]", "BD", name)
        new_path = os.path.join(final_out_dir, new_name)
        safe_rename(w_file, new_path)
        processed_output_paths.append(new_path)
        final_processed_files.append(new_path)

    print(f"[{WMOfloatid}] Wrote {len(final_processed_files)} BD files to {final_out_dir}")

    # Verify PH_IN_SITU_TOTAL_ADJUSTED in finalized BD files on disk in the float's detected N_PROF
    ph_in_situ_total_populated_cycles = 0
    total_ph_in_situ_total_valid_pts = 0
    verified_ph_in_situ_total_nprofs = set()

    for fpath in final_processed_files:
        with nc.Dataset(fpath, "r") as ds_chk:
            ds_chk.set_auto_mask(False)
            if "PH_IN_SITU_TOTAL_ADJUSTED" in ds_chk.variables:
                ph_in_situ_total_profs = get_profiles_for_parameter(
                    ds_chk, "PH_IN_SITU_TOTAL", fallback_profs=float_ph_in_situ_total_nprofs
                )
                verified_ph_in_situ_total_nprofs.update(ph_in_situ_total_profs)
                cycle_has_valid = False

                for iprof in ph_in_situ_total_profs:
                    ph_in_situ_total_adj_data = np.array(
                        ds_chk.variables["PH_IN_SITU_TOTAL_ADJUSTED"][iprof, :], dtype="float32"
                    )
                    valid_pts = ph_in_situ_total_adj_data[
                        (~np.isnan(ph_in_situ_total_adj_data))
                        & (ph_in_situ_total_adj_data != MISSING_VAL)
                        & (ph_in_situ_total_adj_data != 99999.0)
                        & (ph_in_situ_total_adj_data != -99999.0)
                    ]
                    if len(valid_pts) > 0:
                        cycle_has_valid = True
                        total_ph_in_situ_total_valid_pts += len(valid_pts)

                if cycle_has_valid:
                    ph_in_situ_total_populated_cycles += 1

    print(
        f"[{WMOfloatid}] VERIFICATION: PH_IN_SITU_TOTAL_ADJUSTED detected in N_PROF={sorted(verified_ph_in_situ_total_nprofs)} | "
        f"Populated in {ph_in_situ_total_populated_cycles}/{len(final_processed_files)} BD files "
        f"({total_ph_in_situ_total_valid_pts} total valid levels)."
    )

    # --------------------------------------------------------------------------
    # Step 8.5: Audit Missing Value / Blank Padding Alignment (NITRATE, PH_IN_SITU_TOTAL)
    # --------------------------------------------------------------------------
    df_missing_mismatches = check_bd_missing_data_mismatches(final_processed_files, WMOfloatid)

    if not df_missing_mismatches.empty:
        audit_csv = os.path.join(OUTPUT_PLOTS_CSV_DIR, f"{WMOfloatid}_missing_data_mismatches.csv")
        df_missing_mismatches.to_csv(audit_csv, index=False)

    # --------------------------------------------------------------------------
    # Step 8.6: Verify Protected BGC Variables Are Untouched (Except Repaired Blank Profile QC)
    # --------------------------------------------------------------------------
    df_untouched_diffs = verify_untouched_bgc_variables(sorted_b_files, final_processed_files, WMOfloatid)

    if not df_untouched_diffs.empty:
        untouched_audit_csv = os.path.join(OUTPUT_PLOTS_CSV_DIR, f"{WMOfloatid}_untouched_vars_diff_audit.csv")
        df_untouched_diffs.to_csv(untouched_audit_csv, index=False)
        print(f"[{WMOfloatid}] Saved untouched BGC diff report to {untouched_audit_csv}")

    # --------------------------------------------------------------------------
    # Step 9: Verification Plotting (OUTPUT DMQC Status + R_mode / D_mode Section Summaries)
    # --------------------------------------------------------------------------
    generate_dmqc_status_plot(
        WMOfloatid,
        final_processed_files,
        OUTPUT_PLOTS_CSV_DIR,
        detected_ph_in_situ_total_profs=float_ph_in_situ_total_nprofs,
        title_prefix="OUTPUT",
        file_prefix="OUTPUT",
    )
    generate_all_qc_summary_plots(
        final_processed_files,
        WMOfloatid,
        OUTPUT_PLOTS_CSV_DIR,
        detected_ph_in_situ_total_profs=float_ph_in_situ_total_nprofs,
    )
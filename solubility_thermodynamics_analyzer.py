import os
import re
import uuid
import warnings
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.ticker import MaxNLocator, ScalarFormatter
from scipy.stats import t as student_t
import statsmodels.api as sm
import customtkinter as ctk

try:
    import pubchempy as pcp
    HAS_PUBCHEM = True
except ImportError:
    HAS_PUBCHEM = False

try:
    from rdkit import Chem
    from rdkit.Chem import Draw, Descriptors, AllChem
    HAS_RDKIT = True
except ImportError:
    HAS_RDKIT = False


pd.set_option("display.max_columns", None)
pd.set_option("display.width", None)
pd.set_option("display.max_rows", None)

ctk.set_appearance_mode("light")
ctk.set_default_color_theme("blue")

DATA_FILE = "data.csv"
R_GAS = 8.314
T_STD = 298.15

COLUMNS = [
    "Compound",
    "SMILES",
    "Solvent",
    "Solvent_SMILES",
    "M_solute",
    "M_solvent",
    "m_vial",
    "m_vial_solution",
    "m_vial_solute",
    "T",
    "Point_ID",
]

LEGACY_COLUMN_MAP = {
    "Соединение": "Compound",
    "Растворитель": "Solvent",
    "SMILES_растворителя": "Solvent_SMILES",
    "M_соед": "M_solute",
    "M_растворителя": "M_solvent",
    "m_бюкс": "m_vial",
    "m_бюкс+раствор": "m_vial_solution",
    "m_бюкс+соед": "m_vial_solute",
}

CAS_PATTERN = re.compile(r"^\d{2,7}-\d{2}-\d$")


def sanitize_filename(text, max_len=40):
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip())
    cleaned = cleaned.strip("._-")
    return cleaned[:max_len] if cleaned else "system"


def center_window(win, parent):
    if not win.winfo_exists():
        return
    win.update_idletasks()

    screen_w = win.winfo_screenwidth()
    screen_h = win.winfo_screenheight()
    margin_x = 12
    margin_top = 12
    margin_bottom = 60
    avail_w = max(1, screen_w - 2 * margin_x)
    avail_h = max(1, screen_h - margin_top - margin_bottom)

    req_w = win.winfo_reqwidth()
    req_h = win.winfo_reqheight()
    cur_w = win.winfo_width()
    cur_h = win.winfo_height()

    rx, ry = True, True
    try:
        res = win.tk.splitlist(win.tk.call("wm", "resizable", win._w))
        if len(res) == 2:
            rx = bool(win.tk.getboolean(res[0]))
            ry = bool(win.tk.getboolean(res[1]))
    except Exception:
        pass

    geo_w, geo_h = None, None
    try:
        geo_str = str(tk.Toplevel.geometry(win))
        m = re.match(r"^(\d+)x(\d+)", geo_str)
        if m:
            geo_w, geo_h = int(m.group(1)), int(m.group(2))
    except Exception:
        pass

    if not rx and not ry:
        w = max(req_w, 1)
        h = max(req_h, 1)
    elif geo_w is not None and geo_h is not None and geo_w > 1 and geo_h > 1:
        w, h = geo_w, geo_h
    else:
        w = max(cur_w, req_w, 1)
        h = max(cur_h, req_h, 1)

    parent_state = "normal"
    if parent is not None and parent.winfo_exists():
        try:
            parent_state = parent.state()
        except Exception:
            parent_state = "normal"

    parent_ready = (
        parent is not None
        and parent.winfo_exists()
        and parent_state not in ("iconic", "withdrawn")
        and parent.winfo_ismapped()
        and parent.winfo_width() > 1
        and parent.winfo_height() > 1
    )

    if parent_ready:
        p_cx = parent.winfo_rootx() + parent.winfo_width() // 2
        p_cy = parent.winfo_rooty() + parent.winfo_height() // 2
        on_primary = (0 <= p_cx <= screen_w and 0 <= p_cy <= screen_h)
    else:
        on_primary = True

    clamped = False
    if on_primary:
        if w > avail_w:
            w = avail_w
            clamped = True
        if h > avail_h:
            h = avail_h
            clamped = True
        if clamped:
            try:
                cur_min = tk.Toplevel.minsize(win) or (0, 0)
                if cur_min[0] > w or cur_min[1] > h:
                    tk.Toplevel.minsize(win, min(cur_min[0], w), min(cur_min[1], h))
            except Exception:
                pass

    if parent_ready:
        px = parent.winfo_rootx() + (parent.winfo_width() - w) // 2
        py = parent.winfo_rooty() + (parent.winfo_height() - h) // 2
    else:
        px = (screen_w - w) // 2
        py = (screen_h - margin_bottom - h) // 2

    if on_primary:
        max_x = max(0, screen_w - w - margin_x)
        max_y = max(0, screen_h - h - margin_bottom)
        px = max(margin_x if max_x >= margin_x else 0, min(px, max_x))
        py = max(margin_top if max_y >= margin_top else 0, min(py, max_y))

    if clamped:
        tk.Toplevel.geometry(win, f"{int(w)}x{int(h)}+{int(px)}+{int(py)}")
    else:
        tk.Toplevel.geometry(win, f"+{int(px)}+{int(py)}")


def _attach_hover_tooltips(canvas, fig, df_math):
    if len(fig.axes) < 4 or df_math.empty:
        return lambda redraw=False: None

    ax_specs = [
        (fig.axes[0], df_math["1/T"].to_numpy(dtype=float), df_math["lnX"].to_numpy(dtype=float)),
        (fig.axes[1], df_math["X"].to_numpy(dtype=float), df_math["T"].to_numpy(dtype=float)),
        (fig.axes[3], df_math["1/T"].to_numpy(dtype=float), df_math["Residual"].to_numpy(dtype=float)),
    ]
    point_ids = [str(v) for v in df_math["Point_ID"].values]

    items = {}
    for ax, xs, ys in ax_specs:
        highlight = ax.plot(
            [], [],
            linestyle="none",
            marker="o",
            markerfacecolor="none",
            markeredgecolor="#0F172A",
            markeredgewidth=1.8,
            markersize=11.0,
            zorder=9,
        )[0]
        highlight.set_visible(False)
        annot = ax.annotate(
            "",
            xy=(0, 0),
            xytext=(12, 12),
            textcoords="offset points",
            fontsize=8.5,
            color="#0F172A",
            bbox=dict(
                boxstyle="round,pad=0.35",
                facecolor="#FFFBEB",
                edgecolor="#475569",
                linewidth=0.9,
                alpha=0.96,
            ),
            arrowprops=dict(arrowstyle="-", color="#64748B", linewidth=0.8),
            zorder=10,
            annotation_clip=False,
        )
        annot.set_visible(False)
        items[ax] = (xs, ys, annot, highlight)

    state = {"ax": None, "hits": None}

    def _safe_draw_idle():
        try:
            widget = canvas.get_tk_widget()
            if widget.winfo_exists():
                canvas.draw_idle()
        except Exception:
            pass

    def hide_all(redraw=True):
        changed = False
        for _, _, annot, highlight in items.values():
            if annot.get_visible():
                annot.set_visible(False)
                changed = True
            if highlight.get_visible():
                highlight.set_visible(False)
                changed = True
        state["ax"] = None
        state["hits"] = None
        if changed and redraw:
            _safe_draw_idle()

    def on_motion(event):
        toolbar = getattr(canvas, "toolbar", None)
        if toolbar is not None and getattr(toolbar, "mode", ""):
            hide_all(redraw=True)
            return

        ax = event.inaxes
        if ax not in items or event.x is None or event.y is None:
            hide_all(redraw=True)
            return

        xs, ys, annot, highlight = items[ax]
        x0, x1 = sorted(ax.get_xlim())
        y0, y1 = sorted(ax.get_ylim())
        in_view = (xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1)
        if not np.any(in_view):
            hide_all(redraw=True)
            return

        view_idx = np.flatnonzero(in_view)
        pts_px = ax.transData.transform(np.column_stack((xs[view_idx], ys[view_idx])))
        dists = np.hypot(pts_px[:, 0] - event.x, pts_px[:, 1] - event.y)
        radius_px = max(10.0, 0.1 * fig.dpi)
        local_hits = np.flatnonzero(np.isfinite(dists) & (dists <= radius_px))
        if len(local_hits) == 0:
            hide_all(redraw=True)
            return

        order = np.argsort(dists[local_hits])
        hit_idx = view_idx[local_hits[order]]
        hit_key = tuple(int(i) for i in hit_idx)
        if state["ax"] is ax and state["hits"] == hit_key:
            return

        if state["ax"] is not None and state["ax"] is not ax:
            _, _, prev_annot, prev_hl = items[state["ax"]]
            prev_annot.set_visible(False)
            prev_hl.set_visible(False)

        nearest = int(hit_idx[0])
        if len(hit_idx) <= 6:
            text = "\n".join(point_ids[int(i)] for i in hit_idx)
        else:
            shown = [point_ids[int(i)] for i in hit_idx[:6]]
            text = "\n".join(shown) + f"\n(+{len(hit_idx) - 6} more)"

        annot.xy = (xs[nearest], ys[nearest])
        annot.set_text(text)

        near_right = event.x > 0.5 * (ax.bbox.x0 + ax.bbox.x1)
        near_top = event.y > 0.5 * (ax.bbox.y0 + ax.bbox.y1)
        annot.set_position((-12 if near_right else 12, -12 if near_top else 12))
        annot.set_ha("right" if near_right else "left")
        annot.set_va("top" if near_top else "bottom")
        annot.set_visible(True)

        highlight.set_data(xs[hit_idx], ys[hit_idx])
        highlight.set_visible(True)

        state["ax"] = ax
        state["hits"] = hit_key
        _safe_draw_idle()

    def on_leave(_event):
        hide_all(redraw=True)

    canvas.mpl_connect("motion_notify_event", on_motion)
    canvas.mpl_connect("axes_leave_event", on_leave)
    canvas.mpl_connect("figure_leave_event", on_leave)
    return hide_all


def _configure_axis_ticks(ax, x_scientific=False, y_scientific=False):
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5, prune="both"))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, prune="both"))
    if x_scientific:
        xfmt = ScalarFormatter(useMathText=True)
        xfmt.set_scientific(True)
        xfmt.set_powerlimits((-2, 3))
        ax.xaxis.set_major_formatter(xfmt)
        ax.xaxis.get_offset_text().set_fontsize(8.5)
    if y_scientific:
        yfmt = ScalarFormatter(useMathText=True)
        yfmt.set_scientific(True)
        yfmt.set_powerlimits((-2, 3))
        ax.yaxis.set_major_formatter(yfmt)
        ax.yaxis.get_offset_text().set_fontsize(8.5)
    ax.tick_params(axis="both", labelsize=9)


def load_data(filename=DATA_FILE):
    if not os.path.exists(filename):
        return pd.DataFrame(columns=COLUMNS)

    df = pd.read_csv(filename)
    rename_map = {
        old: new for old, new in LEGACY_COLUMN_MAP.items()
        if old in df.columns and new not in df.columns
    }
    if rename_map:
        df = df.rename(columns=rename_map)

    for col in COLUMNS:
        if col not in df.columns:
            df[col] = ""

    used_ids = {
        str(v).strip() for v in df["Point_ID"]
        if pd.notna(v) and str(v).strip()
    }
    for idx in df.index:
        val = df.at[idx, "Point_ID"]
        if pd.isna(val) or not str(val).strip():
            new_id = "P-" + uuid.uuid4().hex[:8].upper()
            while new_id in used_ids:
                new_id = "P-" + uuid.uuid4().hex[:8].upper()
            df.at[idx, "Point_ID"] = new_id
            used_ids.add(new_id)

    return df[COLUMNS]


def save_data(df, filename=DATA_FILE):
    df.to_csv(filename, index=False, encoding="utf-8-sig")


def update_main_data(main_data, system_data, compound_name, solvent_name):
    mask = (
        (main_data["Compound"] == compound_name)
        & (main_data["Solvent"] == solvent_name)
    )
    main_data = main_data[~mask]
    return pd.concat([main_data, system_data], ignore_index=True)


def get_mw_from_smiles(smiles):
    if not HAS_RDKIT or not smiles:
        return None
    mol = Chem.MolFromSmiles(str(smiles).strip())
    if mol is None:
        return None
    return round(Descriptors.MolWt(mol), 4)


def validate_smiles(smiles):
    if not HAS_RDKIT or not smiles:
        return True
    mol = Chem.MolFromSmiles(str(smiles).strip())
    return mol is not None


def is_cas_format(text):
    return bool(CAS_PATTERN.match(str(text).strip()))


def is_valid_cas(cas_str):
    text = str(cas_str).strip()
    if not is_cas_format(text):
        return False
    digits = text.replace("-", "")
    check_digit = int(digits[-1])
    total = sum(int(d) * w for w, d in enumerate(reversed(digits[:-1]), start=1))
    return (total % 10) == check_digit


def calculate_system(system_data):
    df_math = system_data.copy()
    if "Point_ID" not in df_math.columns:
        df_math["Point_ID"] = [f"P-{i + 1:04d}" for i in range(len(df_math))]
    else:
        for idx in df_math.index:
            val = df_math.at[idx, "Point_ID"]
            if pd.isna(val) or not str(val).strip():
                df_math.at[idx, "Point_ID"] = f"P-{idx + 1:04d}"

    numeric_cols = [
        "M_solute", "M_solvent", "m_vial",
        "m_vial_solution", "m_vial_solute", "T",
    ]
    for col in numeric_cols:
        df_math[col] = pd.to_numeric(df_math[col], errors="coerce")

    df_math = df_math.dropna(subset=numeric_cols).reset_index(drop=True)
    if len(df_math) < 3:
        raise ValueError("At least 3 valid experimental points are required.")

    df_math["m_solute"] = df_math["m_vial_solute"] - df_math["m_vial"]
    df_math["m_solvent"] = df_math["m_vial_solution"] - df_math["m_vial_solute"]

    if (df_math["m_solute"] <= 0).any() or (df_math["m_solvent"] <= 0).any():
        raise ValueError("Invalid gravimetric masses: m_vial < m_vial+solute < m_vial+solution is required.")
    if (df_math["M_solute"] <= 0).any() or (df_math["M_solvent"] <= 0).any():
        raise ValueError("Molar masses must be strictly positive.")
    if (df_math["T"] <= -273.15).any():
        raise ValueError("Temperature must exceed -273.15 °C.")

    n_solute = df_math["m_solute"] / df_math["M_solute"]
    n_solvent = df_math["m_solvent"] / df_math["M_solvent"]
    df_math["X"] = n_solute / (n_solute + n_solvent)
    df_math["T_K"] = df_math["T"] + 273.15
    df_math["1/T"] = 1.0 / df_math["T_K"]
    df_math["lnX"] = np.log(df_math["X"])

    x = df_math["1/T"].values
    y = df_math["lnX"].values
    n_points = len(x)

    if np.ptp(x) < 1e-12:
        raise ValueError("At least two distinct temperatures are required for regression.")

    r_val = df_math["1/T"].corr(df_math["lnX"])
    r_squared = float(r_val ** 2)

    # Linear Van 't Hoff model: ln X = a + b * (1/T)
    b_exact, a_exact = np.polyfit(x, y, 1)
    y_calc = a_exact + b_exact * x
    residuals = y - y_calc

    x_std = 1.0 / T_STD
    lnX_std = a_exact + b_exact * x_std
    delta_H_J = -R_GAS * b_exact
    delta_H_kJ = delta_H_J / 1000.0
    delta_G_J = -R_GAS * T_STD * lnX_std
    delta_G_kJ = delta_G_J / 1000.0
    delta_S = (delta_H_J - delta_G_J) / T_STD

    X_sm = sm.add_constant(x)
    ols_model = sm.OLS(y, X_sm).fit()
    influence = ols_model.get_influence()

    if n_points >= 4:
        student_res = influence.resid_studentized_external
        is_outlier_y = np.abs(student_res) > 3.0
    else:
        student_res = np.full(n_points, np.nan)
        is_outlier_y = np.zeros(n_points, dtype=bool)

    cooks_d = influence.cooks_distance[0]
    cook_threshold = 4.0 / n_points
    is_influential = cooks_d > cook_threshold
    is_flagged = is_outlier_y | is_influential

    dof = n_points - 2
    s2_res = float(np.sum(residuals ** 2) / dof)
    s_res = float(np.sqrt(s2_res))
    x_mean = float(np.mean(x))
    dx = float(np.sum((x - x_mean) ** 2))

    s2_b = s2_res / dx
    s_b = float(np.sqrt(s2_b))
    s2_a = s2_res * (1.0 / n_points + (x_mean ** 2) / dx)
    s_a = float(np.sqrt(s2_a))
    s_lnX_std = s_res * float(np.sqrt(1.0 / n_points + ((x_std - x_mean) ** 2) / dx))

    alpha = 0.05
    t_crit = float(student_t.ppf(1.0 - alpha / 2.0, dof))

    delta_a = s_a * t_crit
    delta_b = s_b * t_crit
    err_dH_J = delta_b * R_GAS
    err_dH_kJ = err_dH_J / 1000.0
    err_dG_J = R_GAS * T_STD * t_crit * s_lnX_std
    err_dG_kJ = err_dG_J / 1000.0
    err_dS = delta_a * R_GAS

    df_math["lnX_calc"] = y_calc
    df_math["Residual"] = residuals
    df_math["Residual_sq"] = residuals ** 2
    df_math["S2_res"] = s2_res
    df_math["S_res"] = s_res
    df_math["Sa"] = s_a
    df_math["Sb"] = s_b
    df_math["Delta_a"] = delta_a
    df_math["Delta_b"] = delta_b
    df_math["dH_kJ_mol"] = delta_H_kJ
    df_math["Err_dH_kJ_mol"] = err_dH_kJ
    df_math["dG298_kJ_mol"] = delta_G_kJ
    df_math["Err_dG298_kJ_mol"] = err_dG_kJ
    df_math["dS298_J_mol_K"] = delta_S
    df_math["Err_dS298_J_mol_K"] = err_dS
    df_math["Cook_D"] = cooks_d
    df_math["Std_Residuals"] = student_res
    df_math["Is_Residual_Outlier"] = is_outlier_y
    df_math["Is_Influential"] = is_influential
    df_math["Is_Flagged"] = is_flagged

    n_bootstrap = 1000
    bootstrap_dh = np.full(n_bootstrap, np.nan)
    bootstrap_dg = np.full(n_bootstrap, np.nan)
    bootstrap_ds = np.full(n_bootstrap, np.nan)
    rng = np.random.default_rng(42)
    valid_count = 0

    rank_warn = getattr(np, "RankWarning", Warning)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", rank_warn)
        for i in range(n_bootstrap):
            idx = rng.choice(n_points, size=n_points, replace=True)
            x_boot = x[idx]
            y_boot = y[idx]
            if np.ptp(x_boot) < 1e-9:
                continue
            try:
                b_boot, a_boot = np.polyfit(x_boot, y_boot, 1)
                if np.isfinite(b_boot) and np.isfinite(a_boot):
                    dh_boot_J = -R_GAS * b_boot
                    lnX_boot_std = a_boot + b_boot * x_std
                    dg_boot_J = -R_GAS * T_STD * lnX_boot_std
                    ds_boot = (dh_boot_J - dg_boot_J) / T_STD

                    bootstrap_dh[i] = dh_boot_J / 1000.0
                    bootstrap_dg[i] = dg_boot_J / 1000.0
                    bootstrap_ds[i] = ds_boot
                    valid_count += 1
            except np.linalg.LinAlgError:
                continue

    if valid_count < n_bootstrap * 0.5:
        ci_dh = (np.nan, np.nan)
        ci_dg = (np.nan, np.nan)
        ci_ds = (np.nan, np.nan)
    else:
        ci_dh = (
            float(np.nanpercentile(bootstrap_dh, 2.5)),
            float(np.nanpercentile(bootstrap_dh, 97.5)),
        )
        ci_dg = (
            float(np.nanpercentile(bootstrap_dg, 2.5)),
            float(np.nanpercentile(bootstrap_dg, 97.5)),
        )
        ci_ds = (
            float(np.nanpercentile(bootstrap_ds, 2.5)),
            float(np.nanpercentile(bootstrap_ds, 97.5)),
        )

    a_disp = round(float(a_exact), 2)
    b_disp = round(float(b_exact), 2)
    sign_b = "-" if b_disp < 0 else "+"
    eq_line = f"ln X = {a_disp:.2f} {sign_b} {abs(b_disp):.2f}/T"

    fig, axes = plt.subplots(2, 3, figsize=(16.5, 8.2), facecolor="white")
    ax1, ax2, ax_structure = axes[0, 0], axes[0, 1], axes[0, 2]
    ax3, ax4, ax_parameters = axes[1, 0], axes[1, 1], axes[1, 2]

    normal_mask = ~is_flagged
    x_mid = 0.5 * (np.min(x) + np.max(x))

    # 1. Van 't Hoff regression
    ax1.scatter(
        x[normal_mask], y[normal_mask], s=48, color="#2B6CB0",
        label="Normal points", zorder=3,
    )
    if np.any(is_outlier_y):
        ax1.scatter(
            x[is_outlier_y], y[is_outlier_y], s=110,
            marker="o", facecolors="none", edgecolors="#D62728", linewidths=2.1,
            label="Outliers (|r*| > 3.0)", zorder=4,
        )
    if np.any(is_influential):
        ax1.scatter(
            x[is_influential], y[is_influential], s=120,
            marker="s", facecolors="none", edgecolors="#7B2CBF", linewidths=2.0,
            label="Influential points (Cook's D > 4/N)", zorder=5,
        )
    x_low_edge = np.percentile(x, 15)
    x_high_edge = np.percentile(x, 85)
    for point_idx in np.flatnonzero(is_flagged):
        above_line = residuals[point_idx] >= 0
        if above_line:
            near_right = x[point_idx] >= x_high_edge
            dx_off = -5 if near_right else 7
            dy_off = 7
            ha_align = "right" if near_right else "left"
        else:
            near_left = x[point_idx] <= x_low_edge
            dx_off = 5 if near_left else -7
            dy_off = -11
            ha_align = "left" if near_left else "right"
        ax1.annotate(
            str(df_math["Point_ID"].iloc[point_idx]),
            (x[point_idx], y[point_idx]),
            xytext=(dx_off, dy_off), textcoords="offset points",
            ha=ha_align, fontsize=8.5, color="#1A202C", fontweight="bold",
        )

    sort_idx = np.argsort(x)
    ax1.plot(
        x[sort_idx], y_calc[sort_idx],
        linewidth=2.0, color="#E67E22", label="OLS linear fit", zorder=2,
    )
    ax1.set_xlabel("1/T, K⁻¹", fontsize=10, labelpad=6)
    ax1.set_ylabel("ln X", fontsize=10)
    ax1.set_title("Van 't Hoff Regression (ln X vs. 1/T)", fontsize=11, fontweight="bold", pad=10)
    ax1.margins(x=0.09, y=0.11)
    ax1.grid(True, linestyle=":", alpha=0.45)
    _configure_axis_ticks(ax1, x_scientific=True, y_scientific=False)

    # 2. Solubility polytherm
    ax2.scatter(
        df_math["X"].values[normal_mask], df_math["T"].values[normal_mask],
        s=48, color="#2B6CB0", zorder=3,
    )
    if np.any(is_outlier_y):
        ax2.scatter(
            df_math["X"].values[is_outlier_y], df_math["T"].values[is_outlier_y],
            s=110, marker="o", facecolors="none", edgecolors="#D62728", linewidths=2.1, zorder=4,
        )
    if np.any(is_influential):
        ax2.scatter(
            df_math["X"].values[is_influential], df_math["T"].values[is_influential],
            s=120, marker="s", facecolors="none", edgecolors="#7B2CBF", linewidths=2.0, zorder=5,
        )
    ax2.set_xlabel("Mole fraction X", fontsize=10, labelpad=6)
    ax2.set_ylabel("Temperature T, °C", fontsize=10)
    ax2.set_title("Solubility Polytherm", fontsize=11, fontweight="bold", pad=10)
    ax2.margins(x=0.09, y=0.10)
    ax2.grid(True, linestyle=":", alpha=0.45)
    _configure_axis_ticks(ax2, x_scientific=True, y_scientific=False)

    # 3. Solute 2D structure
    smiles_for_plot = ""
    if "SMILES" in system_data.columns:
        smiles_vals = system_data["SMILES"].dropna()
        if len(smiles_vals) > 0:
            smiles_for_plot = str(smiles_vals.iloc[0]).strip()

    ax_structure.set_title("Solute 2D Structure", fontsize=11, fontweight="bold", pad=10)
    ax_structure.axis("off")
    structure_drawn = False
    if HAS_RDKIT and smiles_for_plot:
        try:
            mol = Chem.MolFromSmiles(smiles_for_plot)
            if mol is not None:
                AllChem.Compute2DCoords(mol)
                img = Draw.MolToImage(mol, size=(640, 440))
                ax_structure.imshow(np.array(img), aspect="equal", interpolation="bilinear")
                structure_drawn = True
        except Exception:
            structure_drawn = False
    if not structure_drawn:
        ax_structure.text(
            0.5, 0.5,
            "Structure unavailable\n(RDKit not installed, SMILES empty,\nor invalid SMILES)",
            transform=ax_structure.transAxes,
            ha="center", va="center", fontsize=9.5, color="#64748B",
        )

    # 4. OLS residual plot
    ax3.scatter(
        x[normal_mask], residuals[normal_mask], s=48, color="#2B6CB0",
        label="Normal points", zorder=3,
    )
    if np.any(is_outlier_y):
        ax3.scatter(
            x[is_outlier_y], residuals[is_outlier_y], s=110,
            marker="o", facecolors="none", edgecolors="#D62728", linewidths=2.1,
            label="Outliers (|r*| > 3.0)", zorder=4,
        )
    if np.any(is_influential):
        ax3.scatter(
            x[is_influential], residuals[is_influential], s=120,
            marker="s", facecolors="none", edgecolors="#7B2CBF", linewidths=2.0,
            label="Influential points (Cook's D > 4/N)", zorder=5,
        )
    for point_idx in np.flatnonzero(is_flagged):
        dx_off = -7 if x[point_idx] > x_mid else 7
        dy_off = -11 if residuals[point_idx] > 0 else 6
        ha_align = "right" if x[point_idx] > x_mid else "left"
        ax3.annotate(
            str(df_math["Point_ID"].iloc[point_idx]),
            (x[point_idx], residuals[point_idx]),
            xytext=(dx_off, dy_off), textcoords="offset points",
            ha=ha_align, fontsize=8.5, color="#1A202C", fontweight="bold",
        )
    ax3.axhline(y=0, color="#2E7D32", linestyle="--", linewidth=1.4, zorder=2)
    ax3.set_xlabel("1/T, K⁻¹", fontsize=10, labelpad=6)
    ax3.set_ylabel(r"Residual ($\ln X_{\mathrm{exp}} - \ln X_{\mathrm{calc}}$)", fontsize=10)
    ax3.set_title("Residual Plot", fontsize=11, fontweight="bold", pad=10)
    ax3.margins(x=0.09, y=0.14)
    ax3.grid(True, linestyle=":", alpha=0.45)
    _configure_axis_ticks(ax3, x_scientific=True, y_scientific=True)

    # 5. Bootstrap histogram of dH
    valid_bootstrap = bootstrap_dh[~np.isnan(bootstrap_dh)]
    if len(valid_bootstrap) > 0:
        ax4.hist(
            valid_bootstrap, bins=30, color="#E07A7A",
            edgecolor="#2D3748", linewidth=0.6, alpha=0.82,
        )

    ax4.axvline(delta_H_kJ, color="#1D4ED8", linestyle="-", linewidth=2.0, label=f"ΔH = {delta_H_kJ:.2f}")

    if np.isfinite(ci_dh[0]) and np.isfinite(ci_dh[1]):
        ax4.axvline(
            ci_dh[0], color="#DC2626", linestyle="--", linewidth=1.6,
            label=f"95% CI: [{ci_dh[0]:.2f}, {ci_dh[1]:.2f}]",
        )
        ax4.axvline(ci_dh[1], color="#DC2626", linestyle="--", linewidth=1.6)
        ax4.legend(loc="upper right", fontsize=8, frameon=True, framealpha=0.9)
    else:
        ax4.text(
            0.5, 0.5, "95% CI: insufficient valid\nbootstrap resamples",
            transform=ax4.transAxes, ha="center", va="center",
            fontsize=10, color="#B91C1C",
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#FEF3C7", edgecolor="#F59E0B"),
        )

    ax4.set_xlabel("ΔH, kJ mol⁻¹", fontsize=10, labelpad=6)
    ax4.set_ylabel("Frequency", fontsize=10)
    ax4.set_title("Bootstrap Distribution of ΔH (B = 1000)", fontsize=11, fontweight="bold", pad=10)
    ax4.margins(x=0.06, y=0.12)
    ax4.grid(True, linestyle=":", alpha=0.45)
    _configure_axis_ticks(ax4, x_scientific=False, y_scientific=False)

    # 6. Thermodynamic parameter summary card
    ax_parameters.set_title("Thermodynamic Parameters", fontsize=11, fontweight="bold", pad=10)
    ax_parameters.axis("off")
    eq_text = (
        f"{eq_line}\n"
        f"N = {n_points}, R² = {r_squared:.4f}\n"
        f"ΔH = {delta_H_kJ:.2f} ± {err_dH_kJ:.2f} kJ mol⁻¹\n"
        f"ΔG(298 K) = {delta_G_kJ:.2f} ± {err_dG_kJ:.2f} kJ mol⁻¹\n"
        f"ΔS(298 K) = {delta_S:.2f} ± {err_dS:.2f} J mol⁻¹ K⁻¹"
    )
    ax_parameters.text(
        0.5, 0.54, eq_text, transform=ax_parameters.transAxes,
        fontsize=10.5, va="center", ha="center", linespacing=1.65, color="#1E293B",
        bbox=dict(
            boxstyle="round,pad=0.75",
            facecolor="#FDF8EC",
            edgecolor="#D6C7A1",
            linewidth=1.1,
        ),
    )

    fig.suptitle("Solubility Thermodynamics Analysis", fontsize=13.5, fontweight="bold", y=0.975)

    handles, labels = [], []
    for legend_ax in (ax1, ax3):
        axis_handles, axis_labels = legend_ax.get_legend_handles_labels()
        for handle, label in zip(axis_handles, axis_labels):
            if label not in labels:
                handles.append(handle)
                labels.append(label)
    if handles:
        fig.legend(
            handles, labels, loc="lower center", ncol=len(labels),
            fontsize=9, frameon=True, edgecolor="#CBD5E1", bbox_to_anchor=(0.5, 0.012),
        )
    fig.subplots_adjust(left=0.06, right=0.98, top=0.90, bottom=0.12, wspace=0.28, hspace=0.36)

    stats = {
        "n_points": n_points,
        "r_squared": r_squared,
        "a": a_exact,
        "b": b_exact,
        "a_disp": a_disp,
        "b_disp": b_disp,
        "eq_line": eq_line,
        "t_crit": t_crit,
        "dof": dof,
        "dH_kJ": delta_H_kJ,
        "err_dH_kJ": err_dH_kJ,
        "dG_kJ": delta_G_kJ,
        "err_dG_kJ": err_dG_kJ,
        "dS": delta_S,
        "err_dS": err_dS,
        "ci_dH": ci_dh,
        "ci_dG": ci_dg,
        "ci_dS": ci_ds,
        "bootstrap_dH": bootstrap_dh,
        "bootstrap_dG": bootstrap_dg,
        "bootstrap_dS": bootstrap_ds,
        "valid_bootstrap_count": valid_count,
        "cook_threshold": cook_threshold,
    }
    return df_math, stats, fig


class SolubilityAnalyzerApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Solubility Thermodynamics Analyzer")
        self.root.geometry("1380x780")
        self.root.minsize(1140, 660)

        self.main_data = load_data()
        self.system_data = pd.DataFrame(columns=COLUMNS)
        self.current_compound = ctk.StringVar()
        self.current_solvent = ctk.StringVar()
        self.current_smiles = ctk.StringVar()
        self.current_sol_smiles = ctk.StringVar()

        self._build_style()
        self._build_ui()
        self.refresh_systems()
        self.refresh_table()

    def _build_style(self):
        style = ttk.Style()
        style.theme_use("clam")
        style.configure(
            "Treeview",
            background="#FFFFFF",
            foreground="#1E293B",
            rowheight=30,
            fieldbackground="#FFFFFF",
            borderwidth=0,
            font=("Segoe UI", 10),
        )
        style.configure(
            "Treeview.Heading",
            background="#E2E8F0",
            foreground="#0F172A",
            relief="flat",
            padding=(6, 6),
            font=("Segoe UI", 10, "bold"),
        )
        style.map("Treeview.Heading", background=[("active", "#CBD5E1")])
        style.map(
            "Treeview",
            background=[("selected", "#1F6AA5")],
            foreground=[("selected", "#FFFFFF")],
        )

    def _build_ui(self):
        header = ctk.CTkFrame(self.root, fg_color="transparent")
        header.pack(fill="x", padx=18, pady=(14, 4))
        ctk.CTkLabel(
            header,
            text="Solubility Thermodynamics Analyzer",
            font=ctk.CTkFont(size=21, weight="bold"),
        ).pack(side="left")
        ctk.CTkLabel(
            header,
            text="Gravimetric Solid-Liquid Equilibria & Van 't Hoff Regression Diagnostics",
            font=ctk.CTkFont(size=12),
            text_color="#64748B",
        ).pack(side="left", padx=(14, 0), pady=(4, 0))

        system = ctk.CTkFrame(self.root, corner_radius=8)
        system.pack(fill="x", padx=18, pady=(6, 8))
        system.grid_columnconfigure(1, weight=1)
        system.grid_columnconfigure(3, weight=1)

        ctk.CTkLabel(
            system, text="Binary System", font=ctk.CTkFont(size=13, weight="bold")
        ).grid(row=0, column=0, columnspan=7, padx=12, pady=(8, 4), sticky="w")

        ctk.CTkLabel(system, text="Solute:").grid(row=1, column=0, padx=(12, 6), pady=6, sticky="w")
        self.s_combo = ctk.CTkComboBox(
            system, variable=self.current_compound, width=230, state="normal"
        )
        self.s_combo.grid(row=1, column=1, padx=4, pady=6, sticky="ew")
        self.s_combo.bind("<<ComboboxSelected>>", lambda _e: self.select_system())

        ctk.CTkLabel(system, text="Solvent:").grid(row=1, column=2, padx=(12, 6), pady=6, sticky="w")
        self.sol_combo = ctk.CTkComboBox(
            system, variable=self.current_solvent, width=230, state="normal"
        )
        self.sol_combo.grid(row=1, column=3, padx=4, pady=6, sticky="ew")
        self.sol_combo.bind("<<ComboboxSelected>>", lambda _e: self.select_system())

        ctk.CTkButton(
            system, text="Open", command=self.select_system, width=88, height=30
        ).grid(row=1, column=4, padx=(10, 4), pady=6)
        ctk.CTkButton(
            system, text="New System", command=self.new_system, width=112, height=30
        ).grid(row=1, column=5, padx=4, pady=6)
        ctk.CTkButton(
            system, text="Delete System", command=self.delete_system, width=118, height=30,
            fg_color="#C0392B", hover_color="#E74C3C",
        ).grid(row=1, column=6, padx=(4, 12), pady=6)

        ctk.CTkLabel(system, text="Solute SMILES:").grid(row=2, column=0, padx=(12, 6), pady=(2, 8), sticky="w")
        self.smiles_label = ctk.CTkLabel(
            system, textvariable=self.current_smiles,
            font=ctk.CTkFont(size=11, family="Consolas"),
            text_color="#1D4ED8", anchor="w",
        )
        self.smiles_label.grid(row=2, column=1, padx=4, pady=(2, 8), sticky="ew")

        ctk.CTkLabel(system, text="Solvent SMILES:").grid(row=2, column=2, padx=(12, 6), pady=(2, 8), sticky="w")
        self.sol_smiles_label = ctk.CTkLabel(
            system, textvariable=self.current_sol_smiles,
            font=ctk.CTkFont(size=11, family="Consolas"),
            text_color="#15803D", anchor="w",
        )
        self.sol_smiles_label.grid(row=2, column=3, columnspan=4, padx=4, pady=(2, 8), sticky="ew")

        table_frame = ctk.CTkFrame(self.root, corner_radius=8)
        table_frame.pack(fill="both", expand=True, padx=18, pady=4)

        ctk.CTkLabel(
            table_frame, text="Experimental Data", font=ctk.CTkFont(size=13, weight="bold")
        ).pack(anchor="w", padx=12, pady=(8, 2))

        table_inner = ctk.CTkFrame(table_frame, fg_color="transparent")
        table_inner.pack(fill="both", expand=True, padx=8, pady=(2, 8))

        self.columns = COLUMNS
        headings = {
            "Compound": "Solute",
            "SMILES": "Solute SMILES",
            "Solvent": "Solvent",
            "Solvent_SMILES": "Solvent SMILES",
            "M_solute": "M solute",
            "M_solvent": "M solvent",
            "m_vial": "m vial",
            "m_vial_solution": "m vial+solution",
            "m_vial_solute": "m vial+solute",
            "T": "T (°C)",
            "Point_ID": "Point ID",
        }

        self.tree = ttk.Treeview(
            table_inner, columns=self.columns, show="headings", selectmode="browse"
        )
        self.tree.tag_configure("evenrow", background="#FFFFFF")
        self.tree.tag_configure("oddrow", background="#F4F7FB")

        for col in self.columns:
            self.tree.heading(col, text=headings[col])
            self.tree.column(col, width=108, minwidth=80, anchor="center", stretch=True)
        self.tree.column("Compound", width=150, minwidth=110)
        self.tree.column("SMILES", width=190, minwidth=120)
        self.tree.column("Solvent", width=125, minwidth=90)
        self.tree.column("Solvent_SMILES", width=155, minwidth=100)
        self.tree.column("Point_ID", width=105, minwidth=90)
        self.tree.bind("<Double-1>", lambda _e: self.edit_point())

        vsb = ctk.CTkScrollbar(table_inner, orientation="vertical", command=self.tree.yview)
        hsb = ctk.CTkScrollbar(table_inner, orientation="horizontal", command=self.tree.xview)
        self.tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)

        self.tree.grid(row=0, column=0, sticky="nsew")
        vsb.grid(row=0, column=1, sticky="ns")
        hsb.grid(row=1, column=0, sticky="ew")

        table_inner.rowconfigure(0, weight=1)
        table_inner.columnconfigure(0, weight=1)

        buttons = ctk.CTkFrame(self.root, fg_color="transparent")
        buttons.pack(fill="x", padx=18, pady=(6, 8))

        ctk.CTkButton(buttons, text="Add Point", command=self.add_point, width=105, height=34).pack(side="left", padx=(0, 5))
        ctk.CTkButton(buttons, text="Edit Point", command=self.edit_point, width=100, height=34).pack(side="left", padx=5)
        ctk.CTkButton(buttons, text="Delete Point", command=self.delete_point, width=105, height=34).pack(side="left", padx=5)
        ctk.CTkButton(
            buttons, text="Calculate & Plot", command=self.calculate,
            width=145, height=34, font=ctk.CTkFont(weight="bold"),
            fg_color="#15803D", hover_color="#16A34A",
        ).pack(side="left", padx=18)
        ctk.CTkButton(
            buttons, text="Import Template", command=self.import_from_template, width=130, height=34
        ).pack(side="left", padx=5)
        ctk.CTkButton(buttons, text="Save", command=self.save_all, width=90, height=34).pack(side="left", padx=5)
        ctk.CTkButton(buttons, text="Export", command=self.export_results, width=95, height=34).pack(side="left", padx=5)
        ctk.CTkButton(buttons, text="All Data", command=self.show_all_data, width=105, height=34).pack(side="right")

        status_bar = ctk.CTkFrame(self.root, fg_color="#E2E8F0", corner_radius=0, height=30)
        status_bar.pack(fill="x", side="bottom")
        status_bar.pack_propagate(False)
        self.status = ctk.StringVar(value="Ready. Open an existing system or click 'New System' to begin.")
        ctk.CTkLabel(
            status_bar, textvariable=self.status, anchor="w",
            font=ctk.CTkFont(size=12), text_color="#1E293B",
        ).pack(fill="x", padx=14, pady=3)

    def refresh_systems(self):
        if self.main_data.empty:
            systems = []
        else:
            systems = sorted(
                {
                    (str(r["Compound"]), str(r["Solvent"]))
                    for _, r in self.main_data.iterrows()
                }
            )
        solutes = sorted({x[0] for x in systems})
        solvents = sorted({x[1] for x in systems})
        self.s_combo.configure(values=solutes if solutes else [""])
        self.sol_combo.configure(values=solvents if solvents else [""])

    def select_system(self):
        s = self.current_compound.get().strip()
        sol = self.current_solvent.get().strip()
        if not s or not sol:
            return
        mask = (self.main_data["Compound"] == s) & (self.main_data["Solvent"] == sol)
        selected = self.main_data[mask].reset_index(drop=True).copy()
        if selected.empty:
            messagebox.showwarning(
                "System Not Found",
                f"System '{s} : {sol}' was not found in saved data.",
            )
            return
        self.system_data = selected

        sm_val = str(selected["SMILES"].iloc[0]).strip() if len(selected) > 0 else ""
        self.current_smiles.set(sm_val if sm_val and sm_val.lower() != "nan" else "")

        sol_sm_val = str(selected["Solvent_SMILES"].iloc[0]).strip() if len(selected) > 0 else ""
        self.current_sol_smiles.set(sol_sm_val if sol_sm_val and sol_sm_val.lower() != "nan" else "")

        self.refresh_table()
        self.status.set(f"Opened system: {s} : {sol} ({len(selected)} point(s))")

    def new_system(self):
        dialog = SystemDialog(self.root, "New System")
        self.root.wait_window(dialog)
        if not dialog.result:
            return
        s, sol, smiles, sol_smiles = dialog.result
        mask = (self.main_data["Compound"] == s) & (self.main_data["Solvent"] == sol)
        if mask.any():
            messagebox.showwarning(
                "System Exists",
                f"System '{s} : {sol}' already exists in saved data.\n"
                "Opening the existing system without overwriting its records.",
            )
            self.current_compound.set(s)
            self.current_solvent.set(sol)
            self.select_system()
            return
        self.current_compound.set(s)
        self.current_solvent.set(sol)
        self.current_smiles.set(smiles)
        self.current_sol_smiles.set(sol_smiles)
        self.system_data = pd.DataFrame(columns=COLUMNS)
        self.refresh_table()
        self.status.set(f"Created new system: {s} : {sol}")

    def delete_system(self):
        s = self.current_compound.get().strip()
        sol = self.current_solvent.get().strip()
        if not s or not sol:
            messagebox.showwarning(
                "No System Selected",
                "Select or open a binary system (solute and solvent) to delete.",
            )
            return

        saved_mask = (self.main_data["Compound"] == s) & (self.main_data["Solvent"] == sol)
        in_saved = bool(saved_mask.any())
        in_current = not self.system_data.empty

        if not in_saved and not in_current:
            messagebox.showwarning(
                "System Not Found",
                f"System '{s} : {sol}' was not found in saved data.",
            )
            return

        n_records = int(saved_mask.sum()) if in_saved else len(self.system_data)
        confirmed = messagebox.askyesno(
            "Confirm System Deletion",
            f"Are you sure you want to permanently delete the system '{s} : {sol}' "
            f"({n_records} experimental point(s))?\n\n"
            "All saved records for this system will be removed from data.csv.",
            icon="warning",
        )
        if not confirmed:
            return

        if in_saved:
            self.main_data = self.main_data[~saved_mask].reset_index(drop=True)
            save_data(self.main_data)

        if getattr(self, "last_system_label", "") == f"{sanitize_filename(s)}_{sanitize_filename(sol)}":
            if hasattr(self, "last_figure"):
                plt.close(self.last_figure)
                del self.last_figure
            if hasattr(self, "_hide_hover_tooltips"):
                del self._hide_hover_tooltips
            if hasattr(self, "last_result"):
                del self.last_result
            if hasattr(self, "last_summary"):
                del self.last_summary

        self.system_data = pd.DataFrame(columns=COLUMNS)
        self.current_compound.set("")
        self.current_solvent.set("")
        self.current_smiles.set("")
        self.current_sol_smiles.set("")
        self.refresh_systems()
        self.refresh_table()
        self.status.set(f"Deleted system: {s} : {sol}")

    def refresh_table(self):
        for item in self.tree.get_children():
            self.tree.delete(item)
        for row_idx, (_, row) in enumerate(self.system_data.iterrows()):
            values = [row.get(c, "") for c in self.columns]
            tag = "evenrow" if row_idx % 2 == 0 else "oddrow"
            self.tree.insert("", "end", values=values, tags=(tag,))

    def add_point(self):
        s = self.current_compound.get().strip()
        sol = self.current_solvent.get().strip()
        if not s or not sol:
            messagebox.showwarning("No System Selected", "Select or create a system first.")
            return
        smiles = self.current_smiles.get().strip()
        sol_smiles = self.current_sol_smiles.get().strip()
        auto_m_s = get_mw_from_smiles(smiles) if smiles else None
        auto_m_sol = get_mw_from_smiles(sol_smiles) if sol_smiles else None

        if self.system_data.empty:
            dialog = PointDialog(
                self.root, "Add Experimental Point",
                require_molar=(auto_m_s is None),
                default_m_sol=auto_m_sol,
                auto_m_s=auto_m_s,
            )
        else:
            existing_m = self.system_data["M_solute"].iloc[0]
            existing_m_sol = self.system_data["M_solvent"].iloc[0]
            m_to_use = auto_m_s if auto_m_s is not None else existing_m
            m_sol_to_use = auto_m_sol if auto_m_sol is not None else existing_m_sol
            dialog = PointDialog(
                self.root, "Add Experimental Point",
                require_molar=False,
                default_m_s=m_to_use,
                default_m_sol=m_sol_to_use,
                auto_m_s=auto_m_s,
            )
        self.root.wait_window(dialog)
        if not dialog.result:
            return
        v = dialog.result
        row = {
            "Point_ID": "P-" + uuid.uuid4().hex[:8].upper(),
            "Compound": s,
            "SMILES": smiles,
            "Solvent": sol,
            "Solvent_SMILES": sol_smiles,
            "M_solute": v["M_solute"],
            "M_solvent": v["M_solvent"],
            "m_vial": v["m_vial"],
            "m_vial_solution": v["m_vial_solution"],
            "m_vial_solute": v["m_vial_solute"],
            "T": v["T"],
        }
        self.system_data = pd.concat(
            [self.system_data, pd.DataFrame([row])], ignore_index=True
        )
        self.refresh_table()

    def edit_point(self):
        selection = self.tree.selection()
        if not selection:
            messagebox.showwarning("No Selection", "Select a row to edit.")
            return
        idx = self.tree.index(selection[0])
        row = self.system_data.iloc[idx]
        dialog = PointDialog(
            self.root, "Edit Experimental Point",
            require_molar=True,
            defaults={
                "M_solute": row["M_solute"],
                "M_solvent": row["M_solvent"],
                "m_vial": row["m_vial"],
                "m_vial_solution": row["m_vial_solution"],
                "m_vial_solute": row["m_vial_solute"],
                "T": row["T"],
            },
        )
        self.root.wait_window(dialog)
        if not dialog.result:
            return
        v = dialog.result
        for col in ("M_solute", "M_solvent", "m_vial", "m_vial_solution", "m_vial_solute", "T"):
            self.system_data.at[idx, col] = v[col]
        self.refresh_table()

    def delete_point(self):
        selection = self.tree.selection()
        if not selection:
            messagebox.showwarning("No Selection", "Select a row to delete.")
            return
        idx = self.tree.index(selection[0])
        if messagebox.askyesno("Confirm Deletion", "Delete the selected experimental point?"):
            self.system_data = self.system_data.drop(index=idx).reset_index(drop=True)
            self.refresh_table()

    def save_all(self):
        s = self.current_compound.get().strip()
        sol = self.current_solvent.get().strip()
        if not s or not sol:
            messagebox.showwarning("No System", "Select or create a system first.")
            return
        if self.system_data.empty:
            messagebox.showwarning("No Data", "Cannot save an empty system.")
            return
        self.main_data = update_main_data(self.main_data, self.system_data, s, sol)
        save_data(self.main_data)
        self.refresh_systems()
        self.status.set(f"Saved {len(self.system_data)} point(s) for {s} : {sol}.")

    def calculate(self):
        if self.system_data.empty:
            messagebox.showwarning("No Data", "Add experimental points first.")
            return
        if len(self.system_data) < 3:
            messagebox.showwarning(
                "Insufficient Data",
                "At least 3 experimental points are required for regression.",
            )
            return
        try:
            df_math, stats, fig = calculate_system(self.system_data)
        except Exception as exc:
            messagebox.showerror("Calculation Error", f"Failed to run calculation:\n{exc}")
            return

        if hasattr(self, "last_figure"):
            plt.close(self.last_figure)

        r2 = stats["r_squared"]
        if r2 < 0.85:
            messagebox.showwarning(
                "Low R² Diagnostic Warning",
                f"R² = {r2:.4f} (< 0.85).\n\n"
                "The linear fit shows relatively low R². Inspect the residual plot, "
                "experimental entries, and temperature range.\n"
                "Calculation results are not modified or blocked by this check.",
            )

        if "Is_Flagged" in df_math.columns and df_math["Is_Flagged"].any():
            n_out = int(df_math["Is_Residual_Outlier"].sum())
            n_inf = int(df_math["Is_Influential"].sum())
            n_total = int(df_math["Is_Flagged"].sum())
            messagebox.showwarning(
                "Regression Diagnostics Warning",
                f"Flagged {n_total} observation(s):\n"
                f"  - Residual outliers (|r*| > 3.0, red open circles): {n_out}\n"
                f"  - Influential points (Cook's D > {stats['cook_threshold']:.3f}, "
                f"purple open squares): {n_inf}\n\n"
                "Flagged points are kept in the regression. Inspect the corresponding "
                "Point_ID records in your experimental data.",
            )

        s = self.current_compound.get().strip()
        sol = self.current_solvent.get().strip()
        self.main_data = update_main_data(self.main_data, self.system_data, s, sol)
        save_data(self.main_data)
        self.refresh_systems()

        smiles_str = self.current_smiles.get().strip()
        sol_smiles_str = self.current_sol_smiles.get().strip()
        smiles_line = f"Solute SMILES: {smiles_str}\n" if smiles_str else ""
        sol_smiles_line = f"Solvent SMILES: {sol_smiles_str}\n" if sol_smiles_str else ""

        ci_dh = stats["ci_dH"]
        ci_dg = stats["ci_dG"]
        ci_ds = stats["ci_dS"]
        if np.isfinite(ci_dh[0]) and np.isfinite(ci_dh[1]):
            ci_block = (
                f"Bootstrap 95% CI (B = 1000):\n"
                f"  ΔH: [{ci_dh[0]:.2f}, {ci_dh[1]:.2f}] kJ/mol\n"
                f"  ΔG(298 K): [{ci_dg[0]:.2f}, {ci_dg[1]:.2f}] kJ/mol\n"
                f"  ΔS(298 K): [{ci_ds[0]:.2f}, {ci_ds[1]:.2f}] J/(mol·K)"
            )
        else:
            ci_block = "Bootstrap 95% CI: insufficient valid resamples"

        result_text = (
            f"System: {s} : {sol}\n"
            f"{smiles_line}"
            f"{sol_smiles_line}"
            f"Points (N): {stats['n_points']} (dof = {stats['dof']})\n"
            f"R²: {r2:.4f}\n"
            f"Equation: {stats['eq_line']}\n"
            f"ΔH = {stats['dH_kJ']:.2f} ± {stats['err_dH_kJ']:.2f} kJ/mol\n"
            f"ΔG(298 K) = {stats['dG_kJ']:.2f} ± {stats['err_dG_kJ']:.2f} kJ/mol\n"
            f"ΔS(298 K) = {stats['dS']:.2f} ± {stats['err_dS']:.2f} J/(mol·K)\n"
            f"{ci_block}"
        )
        messagebox.showinfo("Calculated Parameters", result_text)
        self.status.set("Calculation completed and data saved.")

        self.last_result = df_math
        self.last_figure = fig
        self.last_system_label = f"{sanitize_filename(s)}_{sanitize_filename(sol)}"
        self.last_summary = {
            "System": f"{s} : {sol}",
            "Solute_SMILES": smiles_str,
            "Solvent_SMILES": sol_smiles_str,
            "N": stats["n_points"],
            "dof": stats["dof"],
            "R2": r2,
            "a_intercept": stats["a"],
            "b_slope": stats["b"],
            "t_crit_95": stats["t_crit"],
            "dH_kJ_mol": stats["dH_kJ"],
            "Err_dH_kJ_mol": stats["err_dH_kJ"],
            "dG298_kJ_mol": stats["dG_kJ"],
            "Err_dG298_kJ_mol": stats["err_dG_kJ"],
            "dS298_J_mol_K": stats["dS"],
            "Err_dS298_J_mol_K": stats["err_dS"],
            "Boot_dH_CI_low": ci_dh[0],
            "Boot_dH_CI_high": ci_dh[1],
            "Boot_dG298_CI_low": ci_dg[0],
            "Boot_dG298_CI_high": ci_dg[1],
            "Boot_dS298_CI_low": ci_ds[0],
            "Boot_dS298_CI_high": ci_ds[1],
            "Valid_Bootstrap_Samples": stats["valid_bootstrap_count"],
        }

        graph_win = ctk.CTkToplevel(self.root)
        graph_win.withdraw()
        graph_win.title(f"Diagnostic Plots: {s} : {sol}")
        graph_win.geometry("1420x720")
        graph_win.minsize(1160, 600)

        canvas = FigureCanvasTkAgg(fig, master=graph_win)
        canvas.draw()
        canvas.get_tk_widget().pack(fill="both", expand=True)

        toolbar_frame = ctk.CTkFrame(graph_win, fg_color="#F1F5F9", corner_radius=0)
        toolbar_frame.pack(fill="x")
        toolbar = NavigationToolbar2Tk(canvas, toolbar_frame)
        toolbar.update()

        self._hide_hover_tooltips = _attach_hover_tooltips(canvas, fig, df_math)

        center_window(graph_win, self.root)
        graph_win.deiconify()
        graph_win.lift()
        graph_win.focus_force()
        graph_win.after(20, lambda: center_window(graph_win, self.root))

    def export_results(self):
        if not hasattr(self, "last_result"):
            messagebox.showwarning("No Results", "Run a calculation before exporting.")
            return
        directory = filedialog.askdirectory(title="Select Export Folder")
        if not directory:
            return

        prefix = getattr(self, "last_system_label", "solubility_results")
        base = os.path.join(directory, f"{prefix}_results")
        exported = []

        csv_path = base + ".csv"
        self.last_result.to_csv(csv_path, index=False, encoding="utf-8-sig")
        exported.append(csv_path)

        if hasattr(self, "last_figure"):
            if hasattr(self, "_hide_hover_tooltips"):
                self._hide_hover_tooltips(redraw=False)
            png_path = base + "_plots.png"
            self.last_figure.savefig(png_path, dpi=300, bbox_inches="tight")
            exported.append(png_path)
            pdf_path = base + "_plots.pdf"
            self.last_figure.savefig(pdf_path, bbox_inches="tight")
            exported.append(pdf_path)

        try:
            xlsx_path = base + ".xlsx"
            with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
                self.last_result.to_excel(writer, sheet_name="Calculations", index=False)
                pd.DataFrame([self.last_summary]).to_excel(
                    writer, sheet_name="Summary", index=False
                )
            exported.append(xlsx_path)
        except Exception as exc:
            messagebox.showwarning(
                "Excel Export Failed",
                f"CSV and plots were saved, but Excel export failed:\n{exc}",
            )

        messagebox.showinfo("Export Complete", "Saved files:\n\n" + "\n".join(exported))

    def show_all_data(self):
        win = ctk.CTkToplevel(self.root)
        win.withdraw()
        win.title(f"All Saved Data ({len(self.main_data)} record(s))")
        win.geometry("1360x600")
        win.minsize(1000, 450)

        frame = ctk.CTkFrame(win, corner_radius=8)
        frame.pack(fill="both", expand=True, padx=12, pady=12)

        tree = ttk.Treeview(frame, columns=COLUMNS, show="headings", selectmode="browse")
        tree.tag_configure("evenrow", background="#FFFFFF")
        tree.tag_configure("oddrow", background="#F4F7FB")

        for c in COLUMNS:
            tree.heading(c, text=c)
            tree.column(c, width=108, minwidth=80, anchor="center", stretch=True)
        tree.column("Compound", width=150)
        tree.column("SMILES", width=190)
        tree.column("Solvent", width=125)
        tree.column("Solvent_SMILES", width=155)
        tree.column("Point_ID", width=105, minwidth=90)

        for row_idx, (_, row) in enumerate(self.main_data.iterrows()):
            tag = "evenrow" if row_idx % 2 == 0 else "oddrow"
            tree.insert("", "end", values=[row.get(c, "") for c in COLUMNS], tags=(tag,))

        vsb = ctk.CTkScrollbar(frame, orientation="vertical", command=tree.yview)
        hsb = ctk.CTkScrollbar(frame, orientation="horizontal", command=tree.xview)
        tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)

        tree.grid(row=0, column=0, sticky="nsew", padx=(8, 0), pady=(8, 0))
        vsb.grid(row=0, column=1, sticky="ns", padx=(0, 8), pady=(8, 0))
        hsb.grid(row=1, column=0, sticky="ew", padx=(8, 0), pady=(0, 8))

        frame.rowconfigure(0, weight=1)
        frame.columnconfigure(0, weight=1)

        center_window(win, self.root)
        win.deiconify()
        win.lift()
        win.focus_force()
        win.after(20, lambda: center_window(win, self.root))

    def import_from_template(self):
        s = self.current_compound.get().strip()
        sol = self.current_solvent.get().strip()
        if not s or not sol:
            messagebox.showwarning(
                "No System Selected",
                "Select or create a binary system (solute and solvent) first.",
            )
            return
        path = filedialog.askopenfilename(
            title="Select Excel/CSV Template File",
            filetypes=[
                ("Excel files", "*.xlsx *.xls"),
                ("CSV files", "*.csv"),
                ("All files", "*.*"),
            ],
        )
        if not path:
            return
        try:
            if path.lower().endswith(".csv"):
                df = pd.read_csv(
                    path, sep=None, engine="python", header=None,
                    dtype=object, skip_blank_lines=False,
                )
            else:
                df = pd.read_excel(path, header=None, dtype=object)

            if len(df.columns) < 6:
                raise ValueError(
                    f"File has only {len(df.columns)} columns; at least 6 are required "
                    "(M_solute, M_solvent, m_vial, m_vial_solution, m_vial_solute, T)."
                )

            required = [
                "M_solute", "M_solvent", "m_vial",
                "m_vial_solution", "m_vial_solute", "T",
            ]
            raw = df.iloc[:, :6].copy()
            raw.columns = required
            imported_rows = []
            skipped_blank = []
            rejected = []
            numeric = raw.copy()

            for col in required:
                numeric[col] = pd.to_numeric(
                    numeric[col].astype(str).str.replace(",", ".", regex=False),
                    errors="coerce",
                )

            for pos in range(len(raw)):
                original_row = pos + 1
                source_values = raw.iloc[pos].tolist()
                if all(pd.isna(v) or str(v).strip() == "" for v in source_values):
                    skipped_blank.append(original_row)
                    continue

                converted = numeric.iloc[pos]
                reasons = []
                for col in required:
                    value = raw.iloc[pos][col]
                    if pd.isna(value) or str(value).strip() == "":
                        reasons.append(f"{col}: empty value")
                    elif pd.isna(converted[col]):
                        reasons.append(f"{col}: non-numeric value '{value}'")
                if reasons:
                    rejected.append((original_row, reasons))
                    continue

                row = converted.to_dict()
                if any(not np.isfinite(float(row[c])) for c in required):
                    rejected.append((original_row, ["non-finite numeric value"]))
                    continue
                if row["M_solute"] <= 0 or row["M_solvent"] <= 0:
                    reasons.append("molar masses must be positive")
                if row["m_vial"] <= 0:
                    reasons.append("empty vial mass must be positive")
                if row["m_vial_solution"] <= row["m_vial"]:
                    reasons.append("m_vial+solution must exceed m_vial")
                if not (row["m_vial"] < row["m_vial_solute"] < row["m_vial_solution"]):
                    reasons.append("must satisfy m_vial < m_vial+solute < m_vial+solution")
                if row["T"] <= -273.15:
                    reasons.append("temperature must exceed -273.15 °C")
                if reasons:
                    rejected.append((original_row, reasons))
                    continue
                imported_rows.append((original_row, row))

            if not imported_rows:
                details = "\n".join(f"Row {n}: {'; '.join(r)}" for n, r in rejected[:15])
                if len(rejected) > 15:
                    details += f"\n... and {len(rejected) - 15} more invalid rows."
                raise ValueError("No valid rows found for import.\n" + details)

            smiles = self.current_smiles.get().strip()
            sol_smiles = self.current_sol_smiles.get().strip()
            new_rows = [
                {
                    "Point_ID": "P-" + uuid.uuid4().hex[:8].upper(),
                    "Compound": s,
                    "SMILES": smiles,
                    "Solvent": sol,
                    "Solvent_SMILES": sol_smiles,
                    "M_solute": row["M_solute"],
                    "M_solvent": row["M_solvent"],
                    "m_vial": row["m_vial"],
                    "m_vial_solution": row["m_vial_solution"],
                    "m_vial_solute": row["m_vial_solute"],
                    "T": row["T"],
                }
                for _, row in imported_rows
            ]
            imported_df = pd.DataFrame(new_rows)
            self.system_data = pd.concat([self.system_data, imported_df], ignore_index=True)
            self.refresh_table()
            self.refresh_systems()

            rejected_lines = [f"Row {n}: {'; '.join(r)}" for n, r in rejected]
            blank_preview = ", ".join(map(str, skipped_blank[:20]))
            if len(skipped_blank) > 20:
                blank_preview += f", ... (+{len(skipped_blank) - 20})"
            imported_nums = [str(n) for n, _ in imported_rows]
            imported_preview = ", ".join(imported_nums[:25])
            if len(imported_nums) > 25:
                imported_preview += f", ... (+{len(imported_nums) - 25})"

            report = (
                f"Imported: {len(imported_df)}"
                + (f" (rows: {imported_preview})" if imported_preview else "") + "\n"
                f"Skipped blank rows: {len(skipped_blank)}"
                + (f" (rows: {blank_preview})" if blank_preview else "") + "\n"
                f"Rejected invalid rows: {len(rejected)}"
            )
            if rejected_lines:
                report += "\n\nErrors (source file row number):\n" + "\n".join(rejected_lines[:25])
                if len(rejected_lines) > 25:
                    report += f"\n... and {len(rejected_lines) - 25} more invalid rows."

            self.status.set(
                f"Imported {len(imported_df)}; skipped blank {len(skipped_blank)}; rejected {len(rejected)}."
            )
            messagebox.showinfo("Import Report", report)
        except Exception as exc:
            messagebox.showerror("Import Error", f"Failed to import file:\n{exc}")


class SystemDialog(ctk.CTkToplevel):
    def __init__(self, parent, title):
        super().__init__(parent)
        self.withdraw()
        self.result = None
        self.title(title)
        self.resizable(False, False)

        self.solute_search_var = ctk.StringVar()
        self.solvent_search_var = ctk.StringVar()
        self.name_var = ctk.StringVar()
        self.sol_var = ctk.StringVar()
        self.smiles_var = ctk.StringVar()
        self.sol_smiles_var = ctk.StringVar()
        self.iupac_var = ctk.StringVar()
        self.sol_iupac_var = ctk.StringVar()
        self.mw_var = ctk.StringVar()
        self.sol_mw_var = ctk.StringVar()

        search_frame = ctk.CTkFrame(self, corner_radius=8)
        search_frame.grid(row=0, column=0, columnspan=2, padx=16, pady=(16, 6), sticky="ew")

        ctk.CTkLabel(
            search_frame, text="PubChem Solute Lookup", font=ctk.CTkFont(weight="bold")
        ).grid(row=0, column=0, columnspan=3, padx=10, pady=(8, 2), sticky="w")

        ctk.CTkLabel(search_frame, text="Name (English) or CAS:").grid(row=1, column=0, padx=(10, 6), pady=5, sticky="w")
        self.search_entry = ctk.CTkEntry(
            search_frame, textvariable=self.solute_search_var, width=260, placeholder_text="e.g. benzoic acid or 65-85-0"
        )
        self.search_entry.grid(row=1, column=1, padx=4, pady=5)

        btn_state = "normal" if HAS_PUBCHEM else "disabled"
        self.search_btn = ctk.CTkButton(
            search_frame, text="Search", command=self._search_pubchem, width=85, state=btn_state
        )
        self.search_btn.grid(row=1, column=2, padx=(4, 10), pady=5)

        if not HAS_PUBCHEM:
            ctk.CTkLabel(
                search_frame, text="Install pubchempy: pip install pubchempy",
                text_color="#DC2626", font=ctk.CTkFont(size=11),
            ).grid(row=2, column=0, columnspan=3, padx=10, pady=(0, 5), sticky="w")

        ctk.CTkLabel(search_frame, text="IUPAC:").grid(row=3, column=0, padx=(10, 6), pady=3, sticky="w")
        ctk.CTkLabel(
            search_frame, textvariable=self.iupac_var, text_color="#475569", anchor="w", width=350
        ).grid(row=3, column=1, columnspan=2, padx=4, pady=3, sticky="w")

        ctk.CTkLabel(search_frame, text="M (g/mol):").grid(row=4, column=0, padx=(10, 6), pady=(3, 8), sticky="w")
        ctk.CTkLabel(
            search_frame, textvariable=self.mw_var,
            text_color="#1D4ED8", font=ctk.CTkFont(weight="bold"),
        ).grid(row=4, column=1, padx=4, pady=(3, 8), sticky="w")

        sol_frame = ctk.CTkFrame(self, corner_radius=8)
        sol_frame.grid(row=1, column=0, columnspan=2, padx=16, pady=(6, 8), sticky="ew")

        ctk.CTkLabel(
            sol_frame, text="PubChem Solvent Lookup", font=ctk.CTkFont(weight="bold")
        ).grid(row=0, column=0, columnspan=3, padx=10, pady=(8, 2), sticky="w")

        ctk.CTkLabel(sol_frame, text="Name (English) or CAS:").grid(row=1, column=0, padx=(10, 6), pady=5, sticky="w")
        self.sol_search_entry = ctk.CTkEntry(
            sol_frame, textvariable=self.solvent_search_var, width=260, placeholder_text="e.g. ethanol or 64-17-5"
        )
        self.sol_search_entry.grid(row=1, column=1, padx=4, pady=5)

        self.sol_search_btn = ctk.CTkButton(
            sol_frame, text="Search", command=self._search_pubchem_solvent, width=85, state=btn_state
        )
        self.sol_search_btn.grid(row=1, column=2, padx=(4, 10), pady=5)

        ctk.CTkLabel(sol_frame, text="IUPAC:").grid(row=2, column=0, padx=(10, 6), pady=3, sticky="w")
        ctk.CTkLabel(
            sol_frame, textvariable=self.sol_iupac_var, text_color="#475569", anchor="w", width=350
        ).grid(row=2, column=1, columnspan=2, padx=4, pady=3, sticky="w")

        ctk.CTkLabel(sol_frame, text="M (g/mol):").grid(row=3, column=0, padx=(10, 6), pady=(3, 8), sticky="w")
        ctk.CTkLabel(
            sol_frame, textvariable=self.sol_mw_var,
            text_color="#15803D", font=ctk.CTkFont(weight="bold"),
        ).grid(row=3, column=1, padx=4, pady=(3, 8), sticky="w")

        ctk.CTkLabel(self, text="Solute name:").grid(row=2, column=0, padx=(18, 8), pady=6, sticky="w")
        ctk.CTkEntry(self, textvariable=self.name_var, width=360).grid(row=2, column=1, padx=(4, 18), pady=6)

        ctk.CTkLabel(self, text="Solute SMILES:").grid(row=3, column=0, padx=(18, 8), pady=6, sticky="w")
        ctk.CTkEntry(
            self, textvariable=self.smiles_var, width=360,
            font=ctk.CTkFont(family="Consolas", size=12),
        ).grid(row=3, column=1, padx=(4, 18), pady=6)

        ctk.CTkLabel(self, text="Solvent name:").grid(row=4, column=0, padx=(18, 8), pady=6, sticky="w")
        ctk.CTkEntry(self, textvariable=self.sol_var, width=360).grid(row=4, column=1, padx=(4, 18), pady=6)

        ctk.CTkLabel(self, text="Solvent SMILES:").grid(row=5, column=0, padx=(18, 8), pady=6, sticky="w")
        ctk.CTkEntry(
            self, textvariable=self.sol_smiles_var, width=360,
            font=ctk.CTkFont(family="Consolas", size=12),
        ).grid(row=5, column=1, padx=(4, 18), pady=6)

        btn_row = ctk.CTkFrame(self, fg_color="transparent")
        btn_row.grid(row=6, column=0, columnspan=2, pady=(12, 16))
        ctk.CTkButton(
            btn_row, text="Create System", command=self.accept, width=140, height=34,
            font=ctk.CTkFont(weight="bold"),
            fg_color="#15803D", hover_color="#16A34A",
        ).pack(side="left", padx=6)
        ctk.CTkButton(
            btn_row, text="Cancel", command=self.destroy, width=100, height=34,
            fg_color="#64748B", hover_color="#475569",
        ).pack(side="left", padx=6)

        self.bind("<Escape>", lambda _e: self.destroy())
        self.transient(parent)
        center_window(self, parent)
        self.deiconify()
        self.lift()
        self.update_idletasks()
        try:
            self.grab_set()
        except tk.TclError:
            self.after(20, lambda: self.grab_set() if self.winfo_exists() else None)
        self.search_entry.focus_set()
        self.after(20, lambda: center_window(self, parent))

    def _choose_pubchem_candidate(self, compounds, query, kind):
        candidates = list(compounds[:10])
        if not candidates:
            return None
        dialog = ctk.CTkToplevel(self)
        dialog.withdraw()
        dialog.title(f"PubChem Candidate Selection: {kind}")
        dialog.geometry("840x480")
        selected = {"compound": None}

        ctk.CTkLabel(
            dialog, text=f"Results for '{query}'. Select the matching compound:",
            font=ctk.CTkFont(size=13, weight="bold"),
        ).pack(anchor="w", padx=14, pady=(14, 6))

        body = ctk.CTkFrame(dialog, corner_radius=8)
        body.pack(fill="both", expand=True, padx=14, pady=6)
        body.grid_columnconfigure(0, weight=1)
        body.grid_columnconfigure(1, weight=2)
        body.grid_rowconfigure(0, weight=1)

        list_frame = ctk.CTkFrame(body, fg_color="transparent")
        list_frame.grid(row=0, column=0, sticky="nsew", padx=(8, 6), pady=8)
        listbox = tk.Listbox(
            list_frame, height=15, exportselection=False,
            font=("Segoe UI", 10), selectbackground="#1F6AA5", selectforeground="white",
            relief="flat", highlightthickness=1, highlightbackground="#CBD5E1",
        )
        scrollbar = ttk.Scrollbar(list_frame, orient="vertical", command=listbox.yview)
        listbox.configure(yscrollcommand=scrollbar.set)
        listbox.pack(side="left", fill="both", expand=True)
        scrollbar.pack(side="right", fill="y")

        details = ctk.CTkTextbox(body, wrap="word", font=ctk.CTkFont(size=12))
        details.grid(row=0, column=1, sticky="nsew", padx=(6, 8), pady=8)

        def prop(compound, attr, default="-"):
            try:
                value = getattr(compound, attr, None)
                return str(value) if value not in (None, "") else default
            except Exception:
                return default

        for c in candidates:
            cid = prop(c, "cid")
            cname = prop(c, "iupac_name", query)
            listbox.insert("end", f"CID {cid} : {cname[:55]}")

        def show_details(_event=None):
            selection = listbox.curselection()
            if not selection:
                return
            c = candidates[selection[0]]
            text = (
                f"CID: {prop(c, 'cid')}\n"
                f"Query: {query}\n"
                f"IUPAC Name: {prop(c, 'iupac_name')}\n"
                f"Canonical SMILES: {prop(c, 'canonical_smiles')}\n"
                f"Molecular Weight (PubChem): {prop(c, 'molecular_weight')} g/mol\n\n"
                "Verify structure and molecular weight before confirming."
            )
            details.configure(state="normal")
            details.delete("1.0", "end")
            details.insert("1.0", text)
            details.configure(state="disabled")

        listbox.bind("<<ListboxSelect>>", show_details)
        listbox.selection_set(0)
        show_details()

        buttons = ctk.CTkFrame(dialog, fg_color="transparent")
        buttons.pack(fill="x", padx=14, pady=(6, 14))

        def confirm():
            selection = listbox.curselection()
            if not selection:
                messagebox.showwarning("No Selection", "Select a candidate from the list.", parent=dialog)
                return
            selected["compound"] = candidates[selection[0]]
            dialog.destroy()

        ctk.CTkButton(buttons, text="Confirm Selection", command=confirm, width=140, height=32).pack(side="right", padx=5)
        ctk.CTkButton(
            buttons, text="Cancel", command=dialog.destroy, width=95, height=32,
            fg_color="#64748B", hover_color="#475569",
        ).pack(side="right", padx=5)
        dialog.bind("<Return>", lambda _e: confirm())
        dialog.bind("<Escape>", lambda _e: dialog.destroy())
        dialog.transient(self)
        center_window(dialog, self)
        dialog.deiconify()
        dialog.lift()
        dialog.update_idletasks()
        try:
            dialog.grab_set()
        except tk.TclError:
            dialog.after(20, lambda: dialog.grab_set() if dialog.winfo_exists() else None)
        dialog.after(20, lambda: center_window(dialog, self))
        self.wait_window(dialog)
        return selected["compound"]

    def _search_pubchem(self):
        query = self.solute_search_var.get().strip()
        if not query:
            messagebox.showwarning("Missing Query", "Enter a solute name or CAS number to search.", parent=self)
            return
        is_cas = is_cas_format(query)
        if is_cas and not is_valid_cas(query):
            messagebox.showwarning(
                "Invalid CAS Number",
                f"'{query}' matches CAS format, but fails check-digit verification.\n"
                "Check the digits and try again.",
                parent=self,
            )
            return
        self.search_btn.configure(text="Searching...", state="disabled")
        self.update()
        try:
            compounds = pcp.get_compounds(query, "name")
            if not compounds:
                msg = (
                    f"No compound found for CAS {query} in PubChem.\n"
                    "Try an English common or IUPAC name, or fill in the name and SMILES fields below manually."
                    if is_cas
                    else f"Compound '{query}' was not found in PubChem.\nExisting fields were not changed."
                )
                messagebox.showwarning("Not Found", msg, parent=self)
                return
            c = self._choose_pubchem_candidate(compounds, query, "solute")
            if c is None:
                return
            smiles = c.canonical_smiles or ""
            iupac = c.iupac_name or ""
            mw_rdkit = get_mw_from_smiles(smiles) if HAS_RDKIT and smiles else None
            self.smiles_var.set(smiles)
            self.iupac_var.set(
                (iupac[:80] + ("..." if len(iupac) > 80 else "")) if iupac else "-"
            )
            self.mw_var.set(f"{mw_rdkit:.2f} (RDKit)" if mw_rdkit is not None else str(c.molecular_weight or ""))
            if iupac:
                self.name_var.set(iupac)
            elif not is_cas:
                self.name_var.set(query)
            elif not self.name_var.get().strip():
                self.name_var.set(query)
        except Exception as exc:
            messagebox.showerror(
                "Search Error",
                f"PubChem lookup failed:\n{exc}\n\nCheck your internet connection.",
                parent=self,
            )
        finally:
            self.search_btn.configure(text="Search", state="normal")

    def _search_pubchem_solvent(self):
        query = self.solvent_search_var.get().strip()
        if not query:
            messagebox.showwarning("Missing Query", "Enter a solvent name or CAS number to search.", parent=self)
            return
        is_cas = is_cas_format(query)
        if is_cas and not is_valid_cas(query):
            messagebox.showwarning(
                "Invalid CAS Number",
                f"'{query}' matches CAS format, but fails check-digit verification.\n"
                "Check the digits and try again.",
                parent=self,
            )
            return
        self.sol_search_btn.configure(text="Searching...", state="disabled")
        self.update()
        try:
            compounds = pcp.get_compounds(query, "name")
            if not compounds:
                msg = (
                    f"No compound found for CAS {query} in PubChem.\n"
                    "Try an English common or IUPAC name, or fill in the name and SMILES fields below manually."
                    if is_cas
                    else f"Solvent '{query}' was not found in PubChem.\nExisting fields were not changed."
                )
                messagebox.showwarning("Not Found", msg, parent=self)
                return
            c = self._choose_pubchem_candidate(compounds, query, "solvent")
            if c is None:
                return
            smiles = c.canonical_smiles or ""
            iupac = c.iupac_name or ""
            mw_rdkit = get_mw_from_smiles(smiles) if HAS_RDKIT and smiles else None
            self.sol_smiles_var.set(smiles)
            self.sol_iupac_var.set(
                (iupac[:80] + ("..." if len(iupac) > 80 else "")) if iupac else "-"
            )
            self.sol_mw_var.set(f"{mw_rdkit:.2f} (RDKit)" if mw_rdkit is not None else str(c.molecular_weight or ""))
            if iupac:
                self.sol_var.set(iupac)
            elif not is_cas:
                self.sol_var.set(query)
            elif not self.sol_var.get().strip():
                self.sol_var.set(query)
        except Exception as exc:
            messagebox.showerror(
                "Search Error",
                f"PubChem lookup failed:\n{exc}\n\nCheck your internet connection.",
                parent=self,
            )
        finally:
            self.sol_search_btn.configure(text="Search", state="normal")

    def accept(self):
        name = self.name_var.get().strip()
        sol = self.sol_var.get().strip()
        smiles = self.smiles_var.get().strip()
        sol_smiles = self.sol_smiles_var.get().strip()

        if not name or not sol:
            messagebox.showwarning("Missing Fields", "Enter both solute and solvent names.", parent=self)
            return
        if smiles and HAS_RDKIT and not validate_smiles(smiles):
            messagebox.showerror(
                "Invalid Solute SMILES",
                f"SMILES '{smiles}' could not be parsed by RDKit.\nCorrect the string or leave it blank.",
                parent=self,
            )
            return
        if sol_smiles and HAS_RDKIT and not validate_smiles(sol_smiles):
            messagebox.showerror(
                "Invalid Solvent SMILES",
                f"SMILES '{sol_smiles}' could not be parsed by RDKit.\nCorrect the string or leave it blank.",
                parent=self,
            )
            return

        self.result = (name, sol, smiles, sol_smiles)
        self.destroy()


class PointDialog(ctk.CTkToplevel):
    def __init__(
        self, parent, title, require_molar=True,
        default_m_s=None, default_m_sol=None, defaults=None, auto_m_s=None,
    ):
        super().__init__(parent)
        self.withdraw()
        self.result = None
        self.title(title)
        self.resizable(False, False)

        d = dict(defaults) if defaults else {}
        if auto_m_s is not None:
            d["M_solute"] = auto_m_s
        elif default_m_s is not None:
            d["M_solute"] = default_m_s
        if default_m_sol is not None:
            d["M_solvent"] = default_m_sol

        labels = [
            ("M_solute", "Solute molar mass (g/mol)"),
            ("M_solvent", "Solvent molar mass (g/mol)"),
            ("m_vial", "Empty vial mass (g)"),
            ("m_vial_solution", "Vial + solution mass (g)"),
            ("m_vial_solute", "Vial + dry solute mass (g)"),
            ("T", "Temperature (°C)"),
        ]

        self.vars = {}
        first_editable = None
        for i, (key, label) in enumerate(labels):
            self.vars[key] = ctk.StringVar(value="" if key not in d else str(d[key]))
            ctk.CTkLabel(self, text=label + ":").grid(row=i, column=0, padx=(16, 8), pady=6, sticky="w")
            entry = ctk.CTkEntry(self, textvariable=self.vars[key], width=210)
            is_locked = False
            if not require_molar and key in ("M_solute", "M_solvent"):
                val = d.get(key)
                if val is not None and str(val).strip() not in ("", "nan", "None"):
                    entry.configure(state="disabled")
                    is_locked = True
            entry.grid(row=i, column=1, padx=(4, 16), pady=6)
            if not is_locked and first_editable is None:
                first_editable = entry

        if auto_m_s is not None:
            ctk.CTkLabel(
                self, text=f"M_solute computed from SMILES ({auto_m_s:.2f} g/mol)",
                text_color="#15803D", font=ctk.CTkFont(size=11),
            ).grid(row=len(labels), column=0, columnspan=2, padx=16, pady=(0, 4), sticky="w")

        btn_row = ctk.CTkFrame(self, fg_color="transparent")
        btn_row.grid(row=len(labels) + 1, column=0, columnspan=2, pady=(10, 14))
        ctk.CTkButton(
            btn_row, text="Save", command=self.accept, width=110, height=32,
            font=ctk.CTkFont(weight="bold"),
        ).pack(side="left", padx=6)
        ctk.CTkButton(
            btn_row, text="Cancel", command=self.destroy, width=95, height=32,
            fg_color="#64748B", hover_color="#475569",
        ).pack(side="left", padx=6)

        self.bind("<Return>", lambda _e: self.accept())
        self.bind("<Escape>", lambda _e: self.destroy())
        self.transient(parent)
        center_window(self, parent)
        self.deiconify()
        self.lift()
        self.update_idletasks()
        try:
            self.grab_set()
        except tk.TclError:
            self.after(20, lambda: self.grab_set() if self.winfo_exists() else None)
        if first_editable is not None:
            first_editable.focus_set()
        self.after(20, lambda: center_window(self, parent))

    def accept(self):
        try:
            values = {
                key: float(var.get().replace(",", "."))
                for key, var in self.vars.items()
            }
        except ValueError:
            messagebox.showerror("Input Error", "All fields must contain numeric values.", parent=self)
            return

        if any(not np.isfinite(v) for v in values.values()):
            messagebox.showerror("Input Error", "All values must be finite numbers.", parent=self)
            return
        if values["M_solute"] <= 0 or values["M_solvent"] <= 0:
            messagebox.showerror("Input Error", "Molar masses must be greater than zero.", parent=self)
            return
        if values["m_vial"] <= 0:
            messagebox.showerror("Input Error", "Empty vial mass must be greater than zero.", parent=self)
            return
        if values["m_vial_solution"] <= values["m_vial"]:
            messagebox.showerror(
                "Input Error", "Vial + solution mass must exceed empty vial mass.", parent=self
            )
            return
        if not (values["m_vial"] < values["m_vial_solute"] < values["m_vial_solution"]):
            messagebox.showerror(
                "Input Error",
                "Masses must satisfy: m_vial < m_vial+solute < m_vial+solution.",
                parent=self,
            )
            return
        if values["T"] <= -273.15:
            messagebox.showerror("Input Error", "Temperature must exceed -273.15 °C.", parent=self)
            return

        self.result = values
        self.destroy()


if __name__ == "__main__":
    root = ctk.CTk()
    app = SolubilityAnalyzerApp(root)
    root.mainloop()

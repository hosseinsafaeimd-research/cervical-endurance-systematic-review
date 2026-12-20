#!/usr/bin/env python3
"""Generate the review's forest plots and supporting figures.

Run the R analysis script first. This script reads its output tables and the
analysis data files in data/, then saves PDF and 600-dpi PNG figures.

Required packages: numpy, pandas, scipy and matplotlib.
"""

import math
import os
import re
import shutil
import numpy as np
import pandas as pd
from scipy import stats, optimize
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D

# ---------------------------------------------------------------------------
# Matplotlib defaults
# ---------------------------------------------------------------------------
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8.5,
    "axes.edgecolor": "#111111",
    "axes.linewidth": 0.75,
    "axes.labelsize": 8.5,
    "axes.titlesize": 9.5,
    "xtick.color": "#111111",
    "ytick.color": "#111111",
    "xtick.major.width": 0.75,
    "ytick.major.width": 0.75,
    "xtick.major.size": 3.5,
    "ytick.major.size": 3.5,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "pdf.fonttype": 42,   # TrueType embedding (editable text in Illustrator/Inkscape)
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.edgecolor": "white",
    "text.color": "#111111",
})

# Neutral figure colours
COL_TEXT = "#111111"
COL_MUTED = "#444444"
COL_RULE = "#222222"
COL_LIGHT_RULE = "#CCCCCC"
COL_SQUARE = "#1B365D"      # classic dark navy (BMJ/JAMA/RevMan style)
COL_WHISKER = "#222222"
COL_DIAMOND = "#111111"
COL_DIAMOND_SUB = "#4A5568"
COL_PI = "#B22222"          # classic muted crimson for 95% PI bar
COL_NULL = "#555555"
COL_POOLED_LINE = "#888888"

MINUS = "\u2212"  # true typographic minus sign


def fmt_num(x, dec=1):
    if pd.isna(x):
        return "—"
    s = f"{abs(x):.{dec}f}"
    if x < 0 and float(s) != 0.0:
        return f"{MINUS}{s}"
    return s


def fmt_ci(est, lo, hi, dec=1):
    return f"{fmt_num(est, dec)} ({fmt_num(lo, dec)} to {fmt_num(hi, dec)})"


def fmt_p(p):
    if pd.isna(p):
        return "—"
    if p < 0.001:
        return "< 0.001"
    return f"= {p:.3f}"


# ---------------------------------------------------------------------------
# Independent REML + Modified Hartung-Knapp Meta-Analysis Engine
# ---------------------------------------------------------------------------
def estimate_tau2_reml(y, v):
    y = np.asarray(y, dtype=float)
    v = np.asarray(v, dtype=float)
    if len(y) < 2 or np.ptp(y) == 0:
        return 0.0
    scale = max(np.ptp(y) ** 2, np.max(v))
    ys = (y - y[0]) / np.sqrt(scale)
    vs = v / scale

    def neg_reml(t2):
        w = 1.0 / (vs + t2)
        mu = np.sum(w * ys) / np.sum(w)
        r = ys - mu
        return 0.5 * (np.sum(np.log(vs + t2)) + np.log(np.sum(w)) + np.sum(w * r ** 2))

    def score(t2):
        w = 1.0 / (vs + t2)
        mu = np.sum(w * ys) / np.sum(w)
        r = ys - mu
        return np.sum(w) - np.sum(w ** 2) / np.sum(w) - np.sum((w * r) ** 2)

    grid = np.concatenate([[0.0], np.exp(np.linspace(np.log(max(np.min(vs) * 1e-7, 1e-17)), np.log(64.0), 300))])
    sc = np.array([score(t) for t in grid])
    cands = [0.0]
    for i in range(len(grid) - 1):
        if sc[i] < 0 and sc[i + 1] >= 0:
            cands.append(optimize.brentq(score, grid[i], grid[i + 1], xtol=1e-15, rtol=1e-15))
    best = min(cands, key=neg_reml)
    return float(scale * best)


def pool_reml(y, v, kind):
    y = np.asarray(y, dtype=float)
    v = np.asarray(v, dtype=float)
    k = len(y)
    df = k - 1
    tau2 = estimate_tau2_reml(y, v)
    w = 1.0 / (v + tau2)
    mu = np.sum(w * y) / np.sum(w)
    q_re = np.sum(w * (y - mu) ** 2)
    w_fe = 1.0 / v
    mu_fe = np.sum(w_fe * y) / np.sum(w_fe)
    q = np.sum(w_fe * (y - mu_fe) ** 2)
    hk = max(1.0, q_re / df)
    se = math.sqrt(hk / np.sum(w))
    tcrit = stats.t.ppf(0.975, df)
    t_stat = mu / se
    p_overall = 2.0 * stats.t.sf(abs(t_stat), df)
    ci_lo, ci_hi = mu - tcrit * se, mu + tcrit * se
    i2 = max(0.0, 100.0 * (q - df) / q) if q > df else 0.0
    if k >= 3:
        tpi = stats.t.ppf(0.975, k - 2)
        pi_lo = mu - tpi * math.sqrt(tau2 + se ** 2)
        pi_hi = mu + tpi * math.sqrt(tau2 + se ** 2)
    else:
        pi_lo, pi_hi = np.nan, np.nan
    tr = math.tanh if kind in ("pearson", "spearman") else (lambda x: x)
    weights = 100.0 * w / np.sum(w)
    return dict(
        k=k, df=df, mu=mu, se=se, t_stat=t_stat, p_overall=p_overall,
        estimate=tr(mu), low=tr(ci_lo), high=tr(ci_hi),
        pi_low=tr(pi_lo) if not pd.isna(pi_lo) else np.nan,
        pi_high=tr(pi_hi) if not pd.isna(pi_hi) else np.nan,
        tau2=tau2, i2=i2, q=q, q_p=stats.chi2.sf(q, df), hk=hk, weights=weights
    )


def clean_study_label(report_id, raw_label):
    """Standardize author-year labels consistently (e.g., 'Rodrigues et al., 2024')."""
    # Map exact clean citation labels for journal clarity
    label_map = {
        "FT002": "Kahlaee et al., 2017",
        "FT008": "Rodrigues et al., 2024",
        "FT009": "Shahidi et al., 2012",
        "FT013": "Telci et al., 2020",
        "FT014": "Alahmari et al., 2019",
        "FT015": "Amiri Arimi et al., 2018",
        "FT016": "Pardos-Aguilella et al., 2023",
        "FT017": "Kandakurti et al., 2021",
        "FT020": "Reddy et al., 2021",
        "FT021": "Ghamkhar et al., 2020",
        "FT024": "Wint & Hiruntrakul, 2022",
        "FT025": "De Pauw et al., 2018",
        "FT032": "Ghamkhar & Kahlaee, 2017",
        "FT033": "Harris et al., 2005",
        "FT037": "Guru et al., 2013",
        "FT040": "Martins et al., 2018",
        "FT041": "Grondin et al., 2022",
        "FT043": "Juul et al., 2013",
        "FT045": "López-de-Uralde-Villanueva et al., 2017",
        "FT047": "Kim & Shin, 2024",
        "FT049": "Şekeröz et al., 2019",
        "FT050": "Reddy et al., 2022",
        "FT057": "Ghamkhar et al., 2018",
        "FT058": "Peolsson & Kjellman, 2007",
        "FT064": "Desai & Ansari, 2022",
        "FT066": "Subbarayalu & Ameer, 2017",
        "FT071": "Piper, 2009",
        "FT073": "Kanda et al., 2021",
    }
    m = re.match(r"^(FT\d+)", str(report_id))
    ft = m.group(1) if m else str(report_id)
    return label_map.get(ft, str(raw_label))


def get_group_stats_str(groups_df, report_id, families, kind):
    rows = groups_df[
        (groups_df["Report ID"] == report_id)
        & (groups_df["Effect measure"] == kind)
        & (groups_df["Protocol family"].isin(families))
    ]
    n1 = int(rows["Pain n"].sum())
    n0 = int(rows["Control n"].sum())
    if len(rows) == 1:
        r = rows.iloc[0]
        p_str = f"{n1:>3d}   {r['Pain mean']:5.1f} ± {r['Pain SD']:5.1f}"
        c_str = f"{n0:>3d}   {r['Control mean']:5.1f} ± {r['Control SD']:5.1f}"
        is_strat = False
    else:
        p_str = f"{n1:>3d}   Stratified*"
        c_str = f"{n0:>3d}   Stratified*"
        is_strat = True
    return n1, n0, p_str, c_str, is_strat


# ---------------------------------------------------------------------------
# Forest plot builder for group comparisons
# ---------------------------------------------------------------------------
def save_fig(fig, stem, out_dirs, copies=None):
    first_pdf = None
    first_png = None
    for d in out_dirs:
        os.makedirs(d, exist_ok=True)
        p_pdf = os.path.join(d, f"{stem}.pdf")
        p_png = os.path.join(d, f"{stem}.png")
        if first_pdf is None:
            fig.savefig(p_pdf, bbox_inches="tight", pad_inches=0.14)
            fig.savefig(p_png, dpi=600, bbox_inches="tight", pad_inches=0.14)
            first_pdf, first_png = p_pdf, p_png
        else:
            shutil.copy2(first_pdf, p_pdf)
            shutil.copy2(first_png, p_png)
    if copies and first_pdf is not None:
        for dest_dir, dest_stem in copies:
            os.makedirs(dest_dir, exist_ok=True)
            shutil.copy2(first_pdf, os.path.join(dest_dir, f"{dest_stem}.pdf"))
            shutil.copy2(first_png, os.path.join(dest_dir, f"{dest_stem}.png"))
    plt.close(fig)


def draw_group_forest(
    rows_data,
    pooled_res,
    title,
    subtitle,
    xlabel,
    xlim,
    xticks,
    dec=1,
    unit_short="s",
    effect_unit="s",
    draw_pi_bar=True,
    sensitivity_row=None,
    subgroups=None,
    footnotes=None,
    favors_left="Shorter in neck pain",
    favors_right="Shorter in controls",
    stem="forest",
    out_dirs=(".",),
    copies=None,
):
    """Draw a tabular forest plot using Matplotlib."""
    display = []
    if subgroups is not None:
        for sg_title, sg_rows, sg_pool in subgroups:
            display.append({"type": "subgroup_hdr", "label": sg_title})
            for r in sg_rows:
                display.append({"type": "study", **r})
            display.append({"type": "subgroup_pool", "label": f"Subgroup REML ({sg_pool['k']} studies)", "res": sg_pool})
            display.append({"type": "spacer"})
    else:
        for r in rows_data:
            display.append({"type": "study", **r})

    display.append({"type": "rule"})
    display.append({"type": "overall", "label": f"Random-effects model (k = {pooled_res['k']})", "res": pooled_res})
    if draw_pi_bar and not pd.isna(pooled_res["pi_low"]):
        display.append({"type": "pi_row", "label": "95% Prediction interval", "res": pooled_res})
    if sensitivity_row is not None:
        display.append({"type": "sensitivity", **sensitivity_row})

    n_rows = len(display)
    row_h = 0.275
    top_margin_in = 1.08
    bot_margin_in = 1.25 + (0.20 * len(footnotes) if footnotes else 0.0)
    fig_h = max(4.3, top_margin_in + bot_margin_in + n_rows * row_h)
    fig_w = 10.6

    fig = plt.figure(figsize=(fig_w, fig_h))
    plot_x0 = 0.515
    plot_w = 0.275
    ax_bottom = bot_margin_in / fig_h
    ax_top = 1.0 - (top_margin_in / fig_h)
    ax_h = ax_top - ax_bottom

    y_bot_lim = -0.65
    y_top_lim = n_rows + 0.88

    ax_tbl = fig.add_axes([0.0, ax_bottom, 1.0, ax_h])
    ax_tbl.set_xlim(0.0, 1.0)
    ax_tbl.set_ylim(y_bot_lim, y_top_lim)
    ax_tbl.axis("off")

    ax = fig.add_axes([plot_x0, ax_bottom, plot_w, ax_h])
    ax.set_facecolor("none")
    ax.set_xlim(xlim[0], xlim[1])
    ax.set_ylim(y_bot_lim, y_top_lim)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.9)
    ax.spines["bottom"].set_color(COL_RULE)
    ax.yaxis.set_visible(False)
    ax.set_xticks(xticks)
    ax.xaxis.set_ticks_position("bottom")
    ax.tick_params(axis="x", labelsize=7.8, pad=3)

    # Title block
    fig.text(0.015, 1.0 - 0.25 / fig_h, title, fontsize=10.5, fontweight="bold", ha="left", va="top", color=COL_TEXT)
    if subtitle:
        fig.text(0.015, 1.0 - 0.52 / fig_h, subtitle, fontsize=8.3, ha="left", va="top", color=COL_MUTED)

    # Column x-positions in ax_tbl coordinates [0..1]
    x_study = 0.015
    x_pain_n = 0.264
    x_pain_ms = 0.372
    x_ctrl_n = 0.405
    x_ctrl_ms = 0.502
    x_wt = 0.848
    x_est = 0.985

    # Column headers with clean breathing room
    y_rule_top = n_rows + 0.72
    y_rule_hdr = n_rows - 0.48
    y_hdr_top = n_rows + 0.36
    y_hdr_mid = n_rows + 0.12
    y_hdr_sub = n_rows - 0.14

    ax_tbl.plot([0.012, 0.988], [y_rule_top, y_rule_top], color=COL_RULE, lw=1.0, clip_on=False)
    ax_tbl.plot([0.012, 0.988], [y_rule_hdr, y_rule_hdr], color=COL_RULE, lw=0.75, clip_on=False)

    ax_tbl.text(x_study, y_hdr_mid, "Study", fontsize=8.3, fontweight="bold", ha="left", va="center")
    ax_tbl.text(0.315, y_hdr_top, "Neck Pain", fontsize=8.2, fontweight="bold", ha="center", va="center")
    ax_tbl.text(x_pain_n, y_hdr_sub, "n", fontsize=7.6, fontstyle="italic", ha="right", va="center", color=COL_MUTED)
    ax_tbl.text(x_pain_ms, y_hdr_sub, f"Mean ± SD ({unit_short})" if unit_short else "Mean ± SD", fontsize=7.6, ha="right", va="center", color=COL_MUTED)

    ax_tbl.text(0.452, y_hdr_top, "Pain-Free Control", fontsize=8.2, fontweight="bold", ha="center", va="center")
    ax_tbl.text(x_ctrl_n, y_hdr_sub, "n", fontsize=7.6, fontstyle="italic", ha="right", va="center", color=COL_MUTED)
    ax_tbl.text(x_ctrl_ms, y_hdr_sub, f"Mean ± SD ({unit_short})" if unit_short else "Mean ± SD", fontsize=7.6, ha="right", va="center", color=COL_MUTED)

    ax_tbl.text(plot_x0 + plot_w / 2, y_hdr_mid, xlabel, fontsize=8.2, fontweight="bold", ha="center", va="center")
    ax_tbl.text(x_wt, y_hdr_mid, "Weight", fontsize=8.2, fontweight="bold", ha="right", va="center")
    ax_tbl.text(x_est, y_hdr_mid, f"{'MD' if dec == 1 else 'Hedges’ g'} (95% CI)", fontsize=8.2, fontweight="bold", ha="right", va="center")

    # Clipped vertical reference lines strictly inside data body
    ax.plot([0.0, 0.0], [y_bot_lim, y_rule_hdr], color=COL_NULL, ls="--", lw=0.85, zorder=1)
    ax.plot([pooled_res["estimate"], pooled_res["estimate"]], [y_bot_lim, y_rule_hdr], color=COL_POOLED_LINE, ls=":", lw=0.8, zorder=1)

    # Render each row
    total_n1 = sum(r["n1"] for r in rows_data)
    total_n0 = sum(r["n0"] for r in rows_data)

    for idx, item in enumerate(display):
        y = n_rows - 1.0 - idx
        rtype = item["type"]

        if rtype == "spacer":
            continue
        elif rtype == "rule":
            ax_tbl.plot([0.012, 0.988], [y + 0.18, y + 0.18], color=COL_RULE, lw=0.75)
            continue
        elif rtype == "subgroup_hdr":
            ax_tbl.text(x_study, y, item["label"], fontsize=8.3, fontweight="bold", ha="left", va="center", color=COL_TEXT)
        elif rtype == "study":
            ax_tbl.text(x_study, y, item["label"], fontsize=8.0, ha="left", va="center", color=COL_TEXT)
            ax_tbl.text(x_pain_n, y, f"{item['n1']}", fontsize=7.8, ha="right", va="center", color=COL_TEXT)
            ax_tbl.text(x_pain_ms, y, item["pain_ms"], fontsize=7.8, ha="right", va="center", color=COL_TEXT)
            ax_tbl.text(x_ctrl_n, y, f"{item['n0']}", fontsize=7.8, ha="right", va="center", color=COL_TEXT)
            ax_tbl.text(x_ctrl_ms, y, item["ctrl_ms"], fontsize=7.8, ha="right", va="center", color=COL_TEXT)
            ax_tbl.text(x_wt, y, f"{item['weight']:.1f}%", fontsize=7.8, ha="right", va="center", color=COL_TEXT)
            ax_tbl.text(x_est, y, fmt_ci(item["est"], item["lo"], item["hi"], dec), fontsize=7.8, ha="right", va="center", color=COL_TEXT)

            # Plot whisker + proportional square
            lo_c = max(item["lo"], xlim[0])
            hi_c = min(item["hi"], xlim[1])
            ax.plot([lo_c, hi_c], [y, y], color=COL_WHISKER, lw=1.05, zorder=2)
            # Arrowheads if clipped
            if item["lo"] < xlim[0]:
                ax.plot(xlim[0], y, marker="<", markersize=3.8, color=COL_WHISKER, zorder=3)
            if item["hi"] > xlim[1]:
                ax.plot(xlim[1], y, marker=">", markersize=3.8, color=COL_WHISKER, zorder=3)
            ms = 3.2 + math.sqrt(max(item["weight"], 0.5)) * 1.15
            ax.plot(item["est"], y, marker="s", markersize=ms, color=COL_SQUARE, markeredgecolor=COL_SQUARE, zorder=4)

        elif rtype == "subgroup_pool":
            res = item["res"]
            ax_tbl.text(x_study + 0.008, y, item["label"], fontsize=8.0, fontweight="bold", fontstyle="italic", ha="left", va="center", color=COL_MUTED)
            ax_tbl.text(x_est, y, fmt_ci(res["estimate"], res["low"], res["high"], dec), fontsize=7.9, fontweight="bold", ha="right", va="center", color=COL_MUTED)
            # Draw subgroup diamond
            dh = 0.28
            poly = Polygon(
                [[res["low"], y], [res["estimate"], y + dh], [res["high"], y], [res["estimate"], y - dh]],
                closed=True, facecolor=COL_DIAMOND_SUB, edgecolor=COL_DIAMOND_SUB, lw=0.6, zorder=4, alpha=0.85
            )
            ax.add_patch(poly)

        elif rtype == "overall":
            res = item["res"]
            ax_tbl.text(x_study, y, item["label"], fontsize=8.3, fontweight="bold", ha="left", va="center", color=COL_TEXT)
            ax_tbl.text(x_pain_n, y, f"{total_n1}", fontsize=8.0, fontweight="bold", ha="right", va="center", color=COL_TEXT)
            ax_tbl.text(x_ctrl_n, y, f"{total_n0}", fontsize=8.0, fontweight="bold", ha="right", va="center", color=COL_TEXT)
            ax_tbl.text(x_wt, y, "100.0%", fontsize=8.0, fontweight="bold", ha="right", va="center", color=COL_TEXT)
            ax_tbl.text(x_est, y, fmt_ci(res["estimate"], res["low"], res["high"], dec), fontsize=8.1, fontweight="bold", ha="right", va="center", color=COL_TEXT)
            # Overall solid diamond
            dh = 0.34
            poly = Polygon(
                [[res["low"], y], [res["estimate"], y + dh], [res["high"], y], [res["estimate"], y - dh]],
                closed=True, facecolor=COL_DIAMOND, edgecolor=COL_DIAMOND, lw=0.7, zorder=5
            )
            ax.add_patch(poly)

        elif rtype == "pi_row":
            res = item["res"]
            ax_tbl.text(x_study + 0.006, y, item["label"], fontsize=7.9, fontstyle="italic", ha="left", va="center", color=COL_PI)
            ax_tbl.text(x_est, y, f"[{fmt_num(res['pi_low'], dec)} to {fmt_num(res['pi_high'], dec)}]", fontsize=7.9, fontstyle="italic", ha="right", va="center", color=COL_PI)
            pi_lo_c = max(res["pi_low"], xlim[0])
            pi_hi_c = min(res["pi_high"], xlim[1])
            ax.plot([pi_lo_c, pi_hi_c], [y, y], color=COL_PI, lw=2.0, solid_capstyle="butt", zorder=4)
            # End caps or arrows
            cap = 0.18
            if res["pi_low"] >= xlim[0]:
                ax.plot([pi_lo_c, pi_lo_c], [y - cap, y + cap], color=COL_PI, lw=1.2, zorder=4)
            else:
                ax.plot(xlim[0], y, marker="<", markersize=4.2, color=COL_PI, zorder=5)
            if res["pi_high"] <= xlim[1]:
                ax.plot([pi_hi_c, pi_hi_c], [y - cap, y + cap], color=COL_PI, lw=1.2, zorder=4)
            else:
                ax.plot(xlim[1], y, marker=">", markersize=4.2, color=COL_PI, zorder=5)

        elif rtype == "sensitivity":
            res = item["res"]
            ax_tbl.plot([0.012, 0.988], [y + 0.48, y + 0.48], color=COL_LIGHT_RULE, lw=0.6, ls="--")
            ax_tbl.text(x_study, y, item["label"], fontsize=7.9, fontstyle="italic", ha="left", va="center", color=COL_MUTED)
            ax_tbl.text(x_pain_n, y, f"{item['n1']}", fontsize=7.8, ha="right", va="center", color=COL_MUTED)
            ax_tbl.text(x_ctrl_n, y, f"{item['n0']}", fontsize=7.8, ha="right", va="center", color=COL_MUTED)
            ax_tbl.text(x_est, y, fmt_ci(res["estimate"], res["low"], res["high"], dec), fontsize=7.9, fontstyle="italic", ha="right", va="center", color=COL_MUTED)
            dh = 0.28
            poly = Polygon(
                [[res["low"], y], [res["estimate"], y + dh], [res["high"], y], [res["estimate"], y - dh]],
                closed=True, facecolor="white", edgecolor=COL_DIAMOND, lw=1.1, zorder=5
            )
            ax.add_patch(poly)

    # Bottom table rule
    ax_tbl.plot([0.012, 0.988], [-0.65, -0.65], color=COL_RULE, lw=0.9, clip_on=False)

    # Axis label & directional annotations under plot
    ax.set_xlabel(xlabel, fontsize=8.3, labelpad=4)
    # Place directional cues neatly below x-axis ticks
    y_dir = ax_bottom - (0.48 / fig_h)
    zero_frac = (0.0 - xlim[0]) / (xlim[1] - xlim[0])
    zero_fig_x = plot_x0 + zero_frac * plot_w
    left_mid = plot_x0 + max(0.08, min(zero_frac * 0.5, 0.42)) * plot_w
    right_mid = plot_x0 + min(0.95, max(zero_frac + (1 - zero_frac) * 0.5, 0.62)) * plot_w
    fig.text(plot_x0, y_dir, f"\u2190 {favors_left}", fontsize=7.4, ha="left", va="top", color=COL_MUTED)
    fig.text(plot_x0 + plot_w, y_dir, f"{favors_right} \u2192", fontsize=7.4, ha="right", va="top", color=COL_MUTED)

    # Heterogeneity & overall test footer
    if pooled_res["tau2"] >= 1000:
        tau_fmt = f"{pooled_res['tau2']:,.1f}"
    elif pooled_res["tau2"] >= 10:
        tau_fmt = f"{pooled_res['tau2']:.1f}"
    else:
        tau_fmt = f"{pooled_res['tau2']:.2f}"
    pi_txt = (
        f"  |  95% PI: {fmt_num(pooled_res['pi_low'], dec)} to {fmt_num(pooled_res['pi_high'], dec)}"
        + (f" {effect_unit}" if effect_unit else "")
        if not pd.isna(pooled_res["pi_low"]) else ""
    )
    stat_line = (
        f"Heterogeneity: \u03c4\u00b2 = {tau_fmt}, Q = {pooled_res['q']:.2f} (df = {pooled_res['df']}, p {fmt_p(pooled_res['q_p'])}), "
        f"I\u00b2 = {pooled_res['i2']:.1f}%  |  Overall effect: t({pooled_res['df']}) = {fmt_num(pooled_res['t_stat'], 2)}, "
        f"p {fmt_p(pooled_res['p_overall'])}{pi_txt}"
    )
    y_foot = ax_bottom - (0.76 / fig_h)
    fig.text(0.015, y_foot, stat_line, fontsize=7.6, ha="left", va="top", color=COL_TEXT)
    if footnotes:
        for i, fn in enumerate(footnotes):
            fig.text(0.015, y_foot - ((i + 1) * 0.19 / fig_h), fn, fontsize=7.3, ha="left", va="top", color=COL_MUTED)

    save_fig(fig, stem, out_dirs, copies=copies)


# ---------------------------------------------------------------------------
# Correlation Forest Plot Builder (Spearman rho / Pearson r)
# ---------------------------------------------------------------------------
def draw_corr_forest(
    rows_data,
    pooled_res,
    title,
    subtitle,
    metric_label,
    xlim,
    xticks,
    draw_pi_bar=True,
    footnotes=None,
    stem="corr_forest",
    out_dirs=(".",),
    copies=None,
):
    display = [{"type": "study", **r} for r in rows_data]
    display.append({"type": "rule"})
    display.append({"type": "overall", "label": f"Random-effects model (k = {pooled_res['k']})", "res": pooled_res})
    if draw_pi_bar and not pd.isna(pooled_res["pi_low"]):
        display.append({"type": "pi_row", "label": "95% Prediction interval", "res": pooled_res})

    n_rows = len(display)
    row_h = 0.30
    top_margin_in = 1.00
    bot_margin_in = 1.25 + (0.20 * len(footnotes) if footnotes else 0.0)
    fig_h = max(3.6, top_margin_in + bot_margin_in + n_rows * row_h)
    fig_w = 9.2

    fig = plt.figure(figsize=(fig_w, fig_h))
    plot_x0 = 0.365
    plot_w = 0.385
    ax_bottom = bot_margin_in / fig_h
    ax_top = 1.0 - (top_margin_in / fig_h)
    ax_h = ax_top - ax_bottom

    y_bot_lim = -0.65
    y_top_lim = n_rows + 0.55

    ax_tbl = fig.add_axes([0.0, ax_bottom, 1.0, ax_h])
    ax_tbl.set_xlim(0.0, 1.0)
    ax_tbl.set_ylim(y_bot_lim, y_top_lim)
    ax_tbl.axis("off")

    ax = fig.add_axes([plot_x0, ax_bottom, plot_w, ax_h])
    ax.set_facecolor("none")
    ax.set_xlim(xlim[0], xlim[1])
    ax.set_ylim(y_bot_lim, y_top_lim)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.9)
    ax.spines["bottom"].set_color(COL_RULE)
    ax.yaxis.set_visible(False)
    ax.set_xticks(xticks)
    ax.tick_params(axis="x", labelsize=8.0, pad=3)

    fig.text(0.018, 1.0 - 0.24 / fig_h, title, fontsize=10.2, fontweight="bold", ha="left", va="top", color=COL_TEXT)
    if subtitle:
        fig.text(0.018, 1.0 - 0.50 / fig_h, subtitle, fontsize=8.2, ha="left", va="top", color=COL_MUTED)

    x_study = 0.018
    x_n = 0.335
    x_wt = 0.825
    x_est = 0.982

    y_rule_top = n_rows + 0.42
    y_rule_hdr = n_rows - 0.38
    y_hdr = n_rows + 0.02
    ax_tbl.plot([0.015, 0.985], [y_rule_top, y_rule_top], color=COL_RULE, lw=1.0, clip_on=False)
    ax_tbl.plot([0.015, 0.985], [y_rule_hdr, y_rule_hdr], color=COL_RULE, lw=0.75, clip_on=False)

    ax_tbl.text(x_study, y_hdr, "Study", fontsize=8.3, fontweight="bold", ha="left", va="center")
    ax_tbl.text(x_n, y_hdr, "n", fontsize=8.3, fontweight="bold", fontstyle="italic", ha="right", va="center")
    ax_tbl.text(plot_x0 + plot_w / 2, y_hdr, metric_label, fontsize=8.3, fontweight="bold", ha="center", va="center")
    ax_tbl.text(x_wt, y_hdr, "Weight", fontsize=8.3, fontweight="bold", ha="right", va="center")
    ax_tbl.text(x_est, y_hdr, f"{metric_label} (95% CI)", fontsize=8.3, fontweight="bold", ha="right", va="center")

    ax.plot([0.0, 0.0], [y_bot_lim, y_rule_hdr], color=COL_NULL, ls="--", lw=0.85, zorder=1)
    ax.plot([pooled_res["estimate"], pooled_res["estimate"]], [y_bot_lim, y_rule_hdr], color=COL_POOLED_LINE, ls=":", lw=0.8, zorder=1)

    total_n = sum(r["n"] for r in rows_data)
    for idx, item in enumerate(display):
        y = n_rows - 1.0 - idx
        rtype = item["type"]
        if rtype == "rule":
            ax_tbl.plot([0.015, 0.985], [y + 0.18, y + 0.18], color=COL_RULE, lw=0.75)
        elif rtype == "study":
            ax_tbl.text(x_study, y, item["label"], fontsize=8.1, ha="left", va="center")
            ax_tbl.text(x_n, y, f"{item['n']}", fontsize=8.0, ha="right", va="center")
            ax_tbl.text(x_wt, y, f"{item['weight']:.1f}%", fontsize=8.0, ha="right", va="center")
            ax_tbl.text(x_est, y, fmt_ci(item["est"], item["lo"], item["hi"], 2), fontsize=8.0, ha="right", va="center")
            ax.plot([item["lo"], item["hi"]], [y, y], color=COL_WHISKER, lw=1.1, zorder=2)
            ms = 3.5 + math.sqrt(max(item["weight"], 1.0)) * 0.75
            ax.plot(item["est"], y, marker="s", markersize=ms, color=COL_SQUARE, zorder=4)
        elif rtype == "overall":
            res = item["res"]
            ax_tbl.text(x_study, y, item["label"], fontsize=8.3, fontweight="bold", ha="left", va="center")
            ax_tbl.text(x_n, y, f"{total_n}", fontsize=8.1, fontweight="bold", ha="right", va="center")
            ax_tbl.text(x_wt, y, "100.0%", fontsize=8.1, fontweight="bold", ha="right", va="center")
            ax_tbl.text(x_est, y, fmt_ci(res["estimate"], res["low"], res["high"], 2), fontsize=8.2, fontweight="bold", ha="right", va="center")
            dh = 0.30
            poly = Polygon(
                [[res["low"], y], [res["estimate"], y + dh], [res["high"], y], [res["estimate"], y - dh]],
                closed=True, facecolor=COL_DIAMOND, edgecolor=COL_DIAMOND, lw=0.7, zorder=5
            )
            ax.add_patch(poly)
        elif rtype == "pi_row":
            res = item["res"]
            ax_tbl.text(x_study + 0.008, y, item["label"], fontsize=7.9, fontstyle="italic", ha="left", va="center", color=COL_PI)
            ax_tbl.text(x_est, y, f"[{fmt_num(res['pi_low'], 2)} to {fmt_num(res['pi_high'], 2)}]", fontsize=7.9, fontstyle="italic", ha="right", va="center", color=COL_PI)
            pi_lo_c = max(res["pi_low"], xlim[0])
            pi_hi_c = min(res["pi_high"], xlim[1])
            ax.plot([pi_lo_c, pi_hi_c], [y, y], color=COL_PI, lw=2.0, zorder=4)
            cap = 0.16
            if res["pi_low"] >= xlim[0]:
                ax.plot([pi_lo_c, pi_lo_c], [y - cap, y + cap], color=COL_PI, lw=1.2, zorder=4)
            else:
                ax.plot(xlim[0], y, marker="<", markersize=4.0, color=COL_PI, zorder=5)
            if res["pi_high"] <= xlim[1]:
                ax.plot([pi_hi_c, pi_hi_c], [y - cap, y + cap], color=COL_PI, lw=1.2, zorder=4)
            else:
                ax.plot(xlim[1], y, marker=">", markersize=4.0, color=COL_PI, zorder=5)

    ax_tbl.plot([0.015, 0.985], [-0.65, -0.65], color=COL_RULE, lw=0.9, clip_on=False)
    ax.set_xlabel(metric_label, fontsize=8.3, labelpad=4)

    y_dir = ax_bottom - (0.48 / fig_h)
    fig.text(plot_x0, y_dir, "\u2190 Inverse association", fontsize=7.4, ha="left", va="top", color=COL_MUTED)
    fig.text(plot_x0 + plot_w, y_dir, "Positive association \u2192", fontsize=7.4, ha="right", va="top", color=COL_MUTED)

    stat_line = (
        f"Heterogeneity (Fisher-z scale): \u03c4\u00b2 = {pooled_res['tau2']:.4f}, Q = {pooled_res['q']:.2f} "
        f"(df = {pooled_res['df']}, p {fmt_p(pooled_res['q_p'])}), I\u00b2 = {pooled_res['i2']:.1f}%  |  "
        f"Overall effect: t({pooled_res['df']}) = {fmt_num(pooled_res['t_stat'], 2)}, p {fmt_p(pooled_res['p_overall'])}"
    )
    y_foot = ax_bottom - (0.76 / fig_h)
    fig.text(0.018, y_foot, stat_line, fontsize=7.5, ha="left", va="top", color=COL_TEXT)
    if footnotes:
        for i, fn in enumerate(footnotes):
            fig.text(0.018, y_foot - ((i + 1) * 0.19 / fig_h), fn, fontsize=7.2, ha="left", va="top", color=COL_MUTED)

    save_fig(fig, stem, out_dirs, copies=copies)


# ---------------------------------------------------------------------------
# Contour-enhanced funnel plot (Figure S6)
# ---------------------------------------------------------------------------
def draw_funnel_plot(se_df, pooled_res, egger_int, egger_se, egger_p, stem, out_dirs, copies=None):
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    y_eff = se_df["Study effect on analysis scale"].values
    se = np.sqrt(se_df["Sampling variance"].values)
    labels = [clean_study_label(r, l) for r, l in zip(se_df["Report ID"], se_df["Study label"])]

    ymax = math.ceil(np.max(se) * 1.15)
    se_grid = np.linspace(0, ymax, 300)
    mu = pooled_res["estimate"]

    # Contour-enhanced significance regions centered at null (0) (Peters et al., 2008)
    z90 = stats.norm.ppf(0.95)
    z95 = stats.norm.ppf(0.975)
    z99 = stats.norm.ppf(0.995)

    xlim = (-85, 22)
    ax.set_xlim(xlim)
    ax.set_ylim(ymax, 0.0)

    # Background shading for significance contours around null = 0
    ax.axvspan(xlim[0], xlim[1], color="#F2F4F7", zorder=0)  # p < 0.01 outer
    ax.fill_betweenx(se_grid, -z99 * se_grid, z99 * se_grid, color="#E2E8F0", zorder=1, label="0.01 \u2264 p < 0.05")
    ax.fill_betweenx(se_grid, -z95 * se_grid, z95 * se_grid, color="#CBD5E1", zorder=1.5, label="0.05 \u2264 p < 0.10")
    ax.fill_betweenx(se_grid, -z90 * se_grid, z90 * se_grid, color="white", zorder=2, label="p \u2265 0.10")

    # Classic pseudo-95% CI funnel centered on REML pooled estimate
    ax.axvline(0.0, color="#999999", ls=":", lw=0.75, zorder=2.5)
    ax.axvline(mu, color=COL_TEXT, ls="-", lw=1.0, zorder=3, label=f"Pooled REML MD ({fmt_num(mu, 1)} s)")
    ax.plot(mu - z95 * se_grid, se_grid, color=COL_TEXT, ls="--", lw=0.95, zorder=3, label="Pseudo-95% CI funnel")
    ax.plot(mu + z95 * se_grid, se_grid, color=COL_TEXT, ls="--", lw=0.95, zorder=3)

    # Study points
    ax.scatter(y_eff, se, s=34, color=COL_SQUARE, edgecolor="white", linewidth=0.5, zorder=5)

    # Annotate notable outliers cleanly without crossing funnel lines
    for yi, sei, lbl in zip(y_eff, se, labels):
        if "Piper" in lbl:
            ax.annotate(lbl, (yi, sei), xytext=(6, -10), textcoords="offset points", fontsize=7.5, color=COL_TEXT)
        elif "Kanda" in lbl:
            ax.annotate(lbl, (yi, sei), xytext=(-7, 5), textcoords="offset points", fontsize=7.5, ha="right", color=COL_TEXT)
        elif "Martins" in lbl:
            ax.annotate(lbl, (yi, sei), xytext=(-7, -10), textcoords="offset points", fontsize=7.2, ha="right", color=COL_MUTED)

    ax.set_xlabel("Mean difference in holding time (seconds)", fontsize=9.0, labelpad=5)
    ax.set_ylabel("Standard error (seconds)", fontsize=9.0, labelpad=5)
    ax.set_title("Contour-Enhanced Funnel Plot: Supine Flexor Head-Lift Test (k = 15)", fontsize=10.0, fontweight="bold", loc="left", pad=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Legend with clean custom patches
    handles = [
        Line2D([0], [0], color=COL_TEXT, lw=1.0, label=f"REML pooled MD ({fmt_num(mu, 1)} s)"),
        Line2D([0], [0], color=COL_TEXT, lw=0.95, ls="--", label="Pseudo-95% CI limits"),
        Rectangle((0, 0), 1, 1, facecolor="white", edgecolor="#999999", lw=0.5, label="p \u2265 0.10 (white)"),
        Rectangle((0, 0), 1, 1, facecolor="#CBD5E1", edgecolor="#999999", lw=0.5, label="0.05 \u2264 p < 0.10"),
        Rectangle((0, 0), 1, 1, facecolor="#E2E8F0", edgecolor="#999999", lw=0.5, label="0.01 \u2264 p < 0.05"),
        Rectangle((0, 0), 1, 1, facecolor="#F2F4F7", edgecolor="#999999", lw=0.5, label="p < 0.01"),
    ]
    ax.legend(handles=handles, loc="upper left", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=7.4)

    # Egger's regression box
    egger_txt = f"Egger’s regression test\nIntercept = {fmt_num(egger_int, 2)} (SE {egger_se:.2f})\np = {egger_p:.3f}"
    ax.text(
        0.03, 0.05, egger_txt, transform=ax.transAxes, fontsize=7.8,
        va="bottom", ha="left", color=COL_TEXT,
        bbox=dict(boxstyle="square,pad=0.45", facecolor="white", edgecolor="#BBBBBB", lw=0.7)
    )

    save_fig(fig, stem, out_dirs, copies=copies)


# ---------------------------------------------------------------------------
# Leave-one-out sensitivity plot (Figure S7)
# ---------------------------------------------------------------------------
def draw_loo_figure(loo_df, se_df, pooled_hl, pooled_f2, stem, out_dirs):
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(9.4, 8.2),
        gridspec_kw={"height_ratios": [15, 6], "hspace": 0.50}
    )

    def plot_panel(ax, model_name, full_res, panel_title, xlim, xticks):
        sub = loo_df[loo_df["Analysis"] == model_name].copy()
        k = len(sub)
        y = np.arange(k)[::-1]
        lbls = [f"Omitting {clean_study_label(r, '')}" for r in sub["Omitted report"]]

        ax.axvline(full_res["estimate"], color=COL_DIAMOND, lw=0.95, ls="-", zorder=1)
        ax.axvspan(full_res["low"], full_res["high"], color="#E8EEF5", alpha=0.8, zorder=0)
        ax.axvline(0.0, color=COL_NULL, lw=0.8, ls="--", zorder=1)

        ax.hlines(y, sub["95% CI lower"], sub["95% CI upper"], color=COL_WHISKER, lw=1.1, zorder=2)
        ax.plot(sub["Estimate"], y, "s", markersize=4.5, color=COL_SQUARE, zorder=3)

        ax.set_yticks(y)
        ax.set_yticklabels(lbls, fontsize=7.8)
        ax.set_xlim(xlim)
        ax.set_xticks(xticks)
        ax.set_ylim(-0.7, k - 0.3)
        # Left-align panel title with study labels above plot to prevent overlap with right column header
        ax.text(
            -0.68, 1.07 if k > 10 else 1.15, panel_title,
            transform=ax.transAxes, fontsize=9.1, fontweight="bold",
            ha="left", va="bottom", color=COL_TEXT, clip_on=False
        )
        ax.set_xlabel("Pooled mean difference (seconds) with 95% CI", fontsize=8.2)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        # Right-side numeric annotations (MD [95% CI] and I2)
        x_txt = xlim[1] + (xlim[1] - xlim[0]) * 0.04
        ax.text(x_txt, k - 0.15, "MD (95% CI)  |  I\u00b2", fontsize=7.6, fontweight="bold", ha="left", va="bottom", clip_on=False)
        for yi, (_, row) in zip(y, sub.iterrows()):
            txt = f"{fmt_ci(row['Estimate'], row['95% CI lower'], row['95% CI upper'], 1)}  |  {row['I² (%)']:.1f}%"
            ax.text(x_txt, yi, txt, fontsize=7.5, ha="left", va="center", color=COL_TEXT, clip_on=False)

    plot_panel(
        ax1, "Supine flexor head lift", pooled_hl,
        "A. Supine Flexor Head-Lift Test (Full model: MD \u221218.5 s, 95% CI \u221228.8 to \u22128.1; I\u00b2 = 88.4%)",
        xlim=(-36, 2), xticks=[-35, -30, -25, -20, -15, -10, -5, 0]
    )
    plot_panel(
        ax2, "Prone extension, fixed 2 kg", pooled_f2,
        "B. Prone Cervical Extension, Fixed 2-kg Load (Full model: MD \u221278.6 s, 95% CI \u221293.2 to \u221264.1; I\u00b2 = 75.6%)",
        xlim=(-110, -45), xticks=[-110, -100, -90, -80, -70, -60, -50]
    )

    fig.subplots_adjust(left=0.31, right=0.70, top=0.92, bottom=0.08)
    fig.text(
        0.02, 0.012,
        "Shaded vertical band and solid vertical line denote the full-model REML pooled estimate and modified Hartung\u2013Knapp 95% CI.",
        fontsize=7.5, color=COL_MUTED
    )
    save_fig(fig, stem, out_dirs)


# ---------------------------------------------------------------------------
# JBI domain summary plot (Figure S8)
# ---------------------------------------------------------------------------
def draw_jbi_summary(bias_ov, stem, out_dirs):
    domains = [
        ("D1 Inclusion criteria", "D1. Clearly defined inclusion criteria"),
        ("D2 Sample and setting", "D2. Detailed description of subjects & setting"),
        ("D3 Exposure measurement", "D3. Valid & reliable exposure measurement"),
        ("D4 Condition measurement", "D4. Objective, standard criteria for condition"),
        ("D5 Confounders identified", "D5. Confounding factors identified"),
        ("D6 Confounders addressed", "D6. Strategies to deal with confounding stated"),
        ("D7 Outcome measurement", "D7. Valid & reliable outcome measurement"),
        ("D8 Statistical analysis", "D8. Appropriate statistical analysis"),
    ]
    n_tot = len(bias_ov)
    yes_pct, unc_pct, no_pct, labels = [], [], [], []
    for col, lbl in domains:
        vc = bias_ov[col].value_counts()
        yes_pct.append(100.0 * vc.get("Yes", 0) / n_tot)
        unc_pct.append(100.0 * vc.get("Unclear", 0) / n_tot)
        no_pct.append(100.0 * vc.get("No", 0) / n_tot)
        labels.append(lbl)

    yes_pct = np.array(yes_pct)
    unc_pct = np.array(unc_pct)
    no_pct = np.array(no_pct)

    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    y = np.arange(len(domains))[::-1]
    bar_h = 0.62

    # Muted robvis/Cochrane traffic-light palette
    c_yes = "#4D9A6A"
    c_unc = "#E5B94E"
    c_no = "#C95A52"

    ax.barh(y, yes_pct, height=bar_h, color=c_yes, edgecolor="white", lw=0.6, label="Yes (Low concern)")
    ax.barh(y, unc_pct, left=yes_pct, height=bar_h, color=c_unc, edgecolor="white", lw=0.6, label="Unclear")
    ax.barh(y, no_pct, left=yes_pct + unc_pct, height=bar_h, color=c_no, edgecolor="white", lw=0.6, label="No (High concern)")

    for yi, yp, up, np_ in zip(y, yes_pct, unc_pct, no_pct):
        if yp >= 8:
            ax.text(yp / 2, yi, f"{yp:.1f}%", ha="center", va="center", fontsize=7.6, fontweight="bold", color="white")
        if up >= 8:
            ax.text(yp + up / 2, yi, f"{up:.1f}%", ha="center", va="center", fontsize=7.6, fontweight="bold", color="#222222")
        if np_ >= 8:
            ax.text(yp + up + np_ / 2, yi, f"{np_:.1f}%", ha="center", va="center", fontsize=7.6, fontweight="bold", color="white")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.2)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"], fontsize=8.0)
    ax.set_xlabel(f"Percentage of included reports (n = {n_tot})", fontsize=8.5, labelpad=5)
    ax.set_title(f"Joanna Briggs Institute (JBI) Analytical Cross-Sectional Appraisal Summary (n = {n_tot})", fontsize=9.6, fontweight="bold", loc="left", pad=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=3, frameon=False, fontsize=8.2)

    save_fig(fig, stem, out_dirs)


# ---------------------------------------------------------------------------
# Main Driver
# ---------------------------------------------------------------------------
def main():
    base = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base, "data")
    r_out = os.path.join(base, "Cervical_Endurance_R_Results")
    out_fig = os.path.join(base, "Figures")
    out_rfig = os.path.join(r_out, "figures")
    os.makedirs(out_fig, exist_ok=True)
    os.makedirs(out_rfig, exist_ok=True)

    required_files = [
        os.path.join(data_dir, "Group_model_inputs.csv"),
        os.path.join(data_dir, "Correlation_model_inputs.csv"),
        os.path.join(data_dir, "Bias_overview.csv"),
        os.path.join(r_out, "effects.csv"),
        os.path.join(r_out, "results.csv"),
        os.path.join(r_out, "leave_one_out.csv"),
    ]
    missing = [path for path in required_files if not os.path.isfile(path)]
    if missing:
        raise FileNotFoundError(
            "Required input file(s) not found. Run Cervical_Endurance_Analysis.R first:\n"
            + "\n".join(missing)
        )

    groups = pd.read_csv(os.path.join(data_dir, "Group_model_inputs.csv"))
    corrs = pd.read_csv(os.path.join(data_dir, "Correlation_model_inputs.csv"))
    bias_ov = pd.read_csv(os.path.join(data_dir, "Bias_overview.csv"))

    effects_raw = pd.read_csv(os.path.join(r_out, "effects.csv"))
    results_raw = pd.read_csv(os.path.join(r_out, "results.csv"))
    loo_raw = pd.read_csv(os.path.join(r_out, "leave_one_out.csv"))

    se_all = effects_raw.rename(columns={
        "model": "Analysis", "kind": "Effect measure", "study": "Report ID",
        "yi": "Study effect on analysis scale", "vi": "Sampling variance",
        "label": "Study label", "estimate": "Estimate", "low": "95% CI lower",
        "high": "95% CI upper", "weight_pct": "Random-effects weight (%)"
    })
    pooled_ref = results_raw.rename(columns={
        "model": "Analysis", "kind": "Effect measure", "k": "Studies (k)",
        "estimate": "Estimate", "low": "95% CI lower", "high": "95% CI upper",
        "pi_low": "95% PI lower", "pi_high": "95% PI upper", "tau2": "Tau²",
        "i2": "I² (%)", "q": "Q", "q_p": "Q p-value", "primary": "Core output flag (1 = selected)",
        "analysis_scale_se": "SE on analysis scale", "hk_scale": "H–K adjustment",
        "egger_intercept": "Egger intercept", "egger_se": "Egger SE", "egger_p": "Egger p-value"
    })
    loo_all = loo_raw.rename(columns={
        "model": "Analysis", "kind": "Effect measure", "omitted": "Omitted report",
        "k": "Studies (k)", "estimate": "Estimate", "low": "95% CI lower",
        "high": "95% CI upper", "analysis_scale_se": "SE on analysis scale",
        "pi_low": "95% PI lower", "pi_high": "95% PI upper", "tau2": "Tau²",
        "i2": "I² (%)", "q": "Q", "q_p": "Q p-value", "hk_scale": "H–K adjustment",
        "egger_intercept": "Egger intercept", "egger_se": "Egger SE", "egger_p": "Egger p-value"
    })

    # 1. Verify all 41 models independently
    max_err = 0.0
    for _, prow in pooled_ref.iterrows():
        sub = se_all[(se_all["Analysis"] == prow["Analysis"]) & (se_all["Effect measure"] == prow["Effect measure"])]
        res = pool_reml(sub["Study effect on analysis scale"].values, sub["Sampling variance"].values, prow["Effect measure"])
        max_err = max(max_err, abs(res["estimate"] - prow["Estimate"]), abs(res["low"] - prow["95% CI lower"]), abs(res["high"] - prow["95% CI upper"]))
    assert max_err < 1e-8, f"Verification failed: max_err={max_err}"
    print(f"[VERIFIED] {len(pooled_ref)} meta-analyses reproduced independently (max abs error = {max_err:.2e}).")

    # Helper to build study rows for group models
    def build_group_rows(model_name, kind, families, mark_cluster=None):
        sub = se_all[(se_all["Analysis"] == model_name) & (se_all["Effect measure"] == kind)].copy()
        res = pool_reml(sub["Study effect on analysis scale"].values, sub["Sampling variance"].values, kind)
        rows = []
        for (_, r), wt in zip(sub.iterrows(), res["weights"]):
            rid = r["Report ID"]
            n1, n0, p_str, c_str, is_strat = get_group_stats_str(groups, rid, families, kind)
            # Extract just Mean ± SD without leading n
            p_ms = p_str.split("   ", 1)[1].strip()
            c_ms = c_str.split("   ", 1)[1].strip()
            lbl = clean_study_label(rid, r["Study label"])
            if mark_cluster and rid in mark_cluster:
                lbl = f"{lbl}\u2021"
            rows.append(dict(
                rid=rid, label=lbl, n1=n1, n0=n0, pain_ms=p_ms, ctrl_ms=c_ms,
                est=r["Estimate"], lo=r["95% CI lower"], hi=r["95% CI upper"], weight=wt
            ))
        return rows, res

    # --- FIGURE 2: Supine flexor head lift (MD, k = 15) ---
    rows_hl, res_hl = build_group_rows("Supine flexor head lift", "MD", ["headlift"])
    draw_group_forest(
        rows_hl, res_hl,
        title="Supine Flexor Head-Lift Test: Nonspecific Neck Pain vs. Pain-Free Controls",
        subtitle="Mean difference in holding time (seconds); inverse-variance REML model with modified Hartung\u2013Knapp 95% CI",
        xlabel="Mean difference (seconds)",
        xlim=(-96, 26), xticks=[-90, -75, -60, -45, -30, -15, 0, 15],
        dec=1, unit_short="s", effect_unit="s", draw_pi_bar=True,
        footnotes=[
            "*Peolsson & Kjellman (2007; sex strata) and Kanda et al. (2021; age strata) were combined at the report level via inverse-variance weighting prior to pooling.",
            "Negative values indicate shorter holding time in adults with nonspecific neck pain. Red bar denotes the 95% prediction interval (\u221256.8 to 19.8 s)."
        ],
        stem="Figure_2_Supine_Flexor_Head_Lift_Forest",
        out_dirs=(out_fig,),
        copies=[(out_rfig, "Supine_flexor_head_lift_forest")],
    )

    # --- FIGURE 3: Prone extension, fixed 2 kg (MD, k = 6) + Cluster-exclusion sensitivity ---
    cluster_ids = {"FT014", "FT017", "FT050"}
    rows_f2, res_f2 = build_group_rows("Prone extension, fixed 2 kg", "MD", ["prone2kg"], mark_cluster=cluster_ids)
    sub_f2 = se_all[(se_all["Analysis"] == "Prone extension, fixed 2 kg") & (se_all["Effect measure"] == "MD")]
    sub_f2_excl = sub_f2[~sub_f2["Report ID"].isin(cluster_ids)]
    res_f2_excl = pool_reml(sub_f2_excl["Study effect on analysis scale"].values, sub_f2_excl["Sampling variance"].values, "MD")
    sens_n1 = sum(r["n1"] for r in rows_f2 if r["rid"] not in cluster_ids)
    sens_n0 = sum(r["n0"] for r in rows_f2 if r["rid"] not in cluster_ids)
    assert sens_n1 == 69 and sens_n0 == 70, f"Unexpected N={sens_n1}+{sens_n0}"
    sens_row = dict(
        label=f"Sensitivity excl. cluster\u2021 (k = 3; I\u00b2 = {res_f2_excl['i2']:.1f}%)",
        n1=sens_n1, n0=sens_n0, res=res_f2_excl
    )

    draw_group_forest(
        rows_f2, res_f2,
        title="Prone Cervical Extension (Fixed 2-kg Load): Nonspecific Neck Pain vs. Pain-Free Controls",
        subtitle="Mean difference in holding time (seconds); inverse-variance REML model with modified Hartung\u2013Knapp 95% CI",
        xlabel="Mean difference (seconds)",
        xlim=(-175, 12), xticks=[-160, -140, -120, -100, -80, -60, -40, -20, 0],
        dec=1, unit_short="s", effect_unit="s", draw_pi_bar=True, sensitivity_row=sens_row,
        footnotes=[
            "\u2021Overlapping research group reporting unusually narrow within-group SDs (9.0\u201326.7 s; MD SE 2.4\u20136.4 s) vs. independent cohorts (Alahmari et al., 2019; Kandakurti et al., 2021; Reddy et al., 2022).",
            "Open diamond shows exploratory sensitivity model excluding those 3 reports (k = 3, N = 139: MD \u221270.6 s, 95% CI \u2212122.0 to \u221219.2; I\u00b2 = 4.8%; 95% PI \u2212292.6 to 151.4 s, wide owing to df = 1)."
        ],
        stem="Figure_3_Prone_Extension_Fixed_2kg_Forest",
        out_dirs=(out_fig,),
        copies=[(out_rfig, "Prone_extension_fixed_2_kg_forest")],
    )

    # --- FIGURE S1: Prone extension, sex-specific 2/4 kg (MD, k = 4) ---
    rows_ss, res_ss = build_group_rows("Prone extension, sex-specific load", "MD", ["prone2_4kg"])
    draw_group_forest(
        rows_ss, res_ss,
        title="Prone Cervical Extension (Sex-Specific 2/4-kg Load): Neck Pain vs. Controls",
        subtitle="Mean difference in holding time (seconds); inverse-variance REML model with modified Hartung\u2013Knapp 95% CI",
        xlabel="Mean difference (seconds)",
        xlim=(-450, 110), xticks=[-400, -300, -200, -100, 0, 100],
        dec=1, unit_short="s", effect_unit="s", draw_pi_bar=False,
        footnotes=[
            "*Peolsson & Kjellman (2007) sex strata (2 kg women, 4 kg men) were combined via inverse-variance weighting prior to pooling.",
            "95% prediction interval (\u2212820.7 to 516.8 s) exceeds plotted axis range due to extreme heterogeneity (\u03c4\u00b2 = 19,060.4, I\u00b2 = 96.1%) and k = 4."
        ],
        stem="Figure_S1_Prone_Extension_Sex_Specific_Forest",
        out_dirs=(out_fig,),
        copies=[(out_rfig, "Prone_extension_sex-specific_load_forest")],
    )

    # --- FIGURE S2: Prone extension, all external loads (Hedges' g, k = 10, stratified by protocol) ---
    rows_g, res_g = build_group_rows("Prone extension, all external loads", "g", ["prone2kg", "prone2_4kg"])
    sub_g_f2 = se_all[(se_all["Analysis"] == "All external loads, fixed 2 kg only") & (se_all["Effect measure"] == "g")]
    res_g_f2 = pool_reml(sub_g_f2["Study effect on analysis scale"].values, sub_g_f2["Sampling variance"].values, "g")
    sub_g_ss = se_all[(se_all["Analysis"] == "All external loads, sex-specific load only") & (se_all["Effect measure"] == "g")]
    res_g_ss = pool_reml(sub_g_ss["Study effect on analysis scale"].values, sub_g_ss["Sampling variance"].values, "g")

    f2_rids = set(sub_g_f2["Report ID"])
    rows_g_f2 = [r for r in rows_g if r["rid"] in f2_rids]
    rows_g_ss = [r for r in rows_g if r["rid"] not in f2_rids]
    subgroups_g = [
        ("Fixed 2-kg external load protocol", rows_g_f2, res_g_f2),
        ("Sex-specific 2/4-kg external load protocol", rows_g_ss, res_g_ss),
    ]
    draw_group_forest(
        rows_g, res_g,
        title="Exploratory Standardized Synthesis: All Externally Loaded Prone Extension Tests",
        subtitle="Hedges’ g (small-sample corrected SMD); inverse-variance REML model with modified Hartung\u2013Knapp 95% CI",
        xlabel="Hedges’ g",
        xlim=(-9.5, 3.6), xticks=[-8, -6, -4, -2, 0, 2],
        dec=2, unit_short="s", effect_unit="", draw_pi_bar=True, subgroups=subgroups_g,
        footnotes=[
            "*Peolsson & Kjellman (2007) sex strata combined via inverse-variance weighting prior to pooling. Weights shown are from the overall k = 10 model.",
            "Sensitivity excluding Kandakurti et al. (2021) and Reddy et al. (2022) (k = 8, N = 633): Hedges’ g = \u22121.39 (95% CI \u22122.42 to \u22120.37; I\u00b2 = 90.7%)."
        ],
        stem="Figure_S2_Prone_Extension_All_External_Loads_Forest",
        out_dirs=(out_fig,),
        copies=[(out_rfig, "Prone_extension_all_external_loads_forest")],
    )

    # Helper for correlation models
    def build_corr_rows(model_name, kind):
        sub = se_all[(se_all["Analysis"] == model_name) & (se_all["Effect measure"] == kind)].copy()
        res = pool_reml(sub["Study effect on analysis scale"].values, sub["Sampling variance"].values, kind)
        rows = []
        for (_, r), wt in zip(sub.iterrows(), res["weights"]):
            rid_str = str(r["Report ID"])
            m = re.match(r"^(FT\d+)", rid_str)
            ft = m.group(1) if m else rid_str
            c_match = corrs[
                (corrs["Report ID"] == rid_str) & (corrs["Coefficient type"] == kind)
                & (corrs["Analyses using this component"].apply(lambda s: model_name in str(s).split(" | ")))
            ]
            n_val = int(c_match.iloc[0]["n"])
            rows.append(dict(
                rid=ft, label=clean_study_label(ft, r["Study label"]),
                n=n_val, est=r["Estimate"], lo=r["95% CI lower"], hi=r["95% CI upper"], weight=wt
            ))
        return rows, res

    # --- FIGURE S3: Head-lift time & pain intensity (Spearman rho, k = 4) ---
    rows_hp, res_hp = build_corr_rows("Head-lift time and pain intensity, Spearman", "spearman")
    draw_corr_forest(
        rows_hp, res_hp,
        title="Within-Group Association: Supine Head-Lift Holding Time and Pain Intensity",
        subtitle="Spearman rank correlation (\u03c1); Fisher-z REML model with Bonett\u2013Wright variance and modified Hartung\u2013Knapp 95% CI",
        metric_label="Spearman \u03c1",
        xlim=(-0.55, 0.55), xticks=[-0.5, -0.25, 0.0, 0.25, 0.5],
        draw_pi_bar=True,
        footnotes=["Negative values indicate shorter holding times associated with higher pain intensity. Red bar denotes 95% PI (\u22120.37 to 0.20)."],
        stem="Figure_S3_Head_Lift_Pain_Intensity_Spearman_Forest",
        out_dirs=(out_fig,),
        copies=[(out_rfig, "Head-lift_time_and_pain_intensity_Spearman_forest")],
    )

    # --- FIGURE S4: Head-lift time & NDI (Spearman rho, k = 5) ---
    rows_hn, res_hn = build_corr_rows("Head-lift time and NDI, Spearman", "spearman")
    draw_corr_forest(
        rows_hn, res_hn,
        title="Within-Group Association: Supine Head-Lift Holding Time and Neck Disability Index",
        subtitle="Spearman rank correlation (\u03c1); Fisher-z REML model with Bonett\u2013Wright variance and modified Hartung\u2013Knapp 95% CI",
        metric_label="Spearman \u03c1",
        xlim=(-0.65, 0.45), xticks=[-0.6, -0.4, -0.2, 0.0, 0.2, 0.4],
        draw_pi_bar=True,
        footnotes=[
            "Negative values indicate shorter holding times associated with higher Neck Disability Index (NDI) scores. Red bar denotes 95% PI (\u22120.46 to 0.02).",
            "Leave-one-out omission of Ghamkhar et al. (2018) yielded \u03c1 = \u22120.23 (95% CI \u22120.48 to 0.06)."
        ],
        stem="Figure_S4_Head_Lift_NDI_Spearman_Forest",
        out_dirs=(out_fig,),
        copies=[(out_rfig, "Head-lift_time_and_NDI_Spearman_forest")],
    )

    # --- FIGURE S5: CCFT performance index & pain intensity (Pearson r, k = 3) ---
    rows_cp, res_cp = build_corr_rows("CCFT performance index and pain intensity, Pearson", "pearson")
    draw_corr_forest(
        rows_cp, res_cp,
        title="Within-Group Association: CCFT Performance Index and Pain Intensity",
        subtitle="Pearson correlation (r); Fisher-z REML model with modified Hartung\u2013Knapp 95% CI",
        metric_label="Pearson r",
        xlim=(-1.05, 1.05), xticks=[-1.0, -0.5, 0.0, 0.5, 1.0],
        draw_pi_bar=False,
        footnotes=[
            "Negative values indicate lower CCFT performance index associated with higher pain intensity.",
            "Extreme heterogeneity (\u03c4\u00b2 = 0.3594, I\u00b2 = 91.0%) and k = 3 produce a wide 95% PI (\u22121.00 to 1.00). Desai & Ansari (2022) had an internal table/text discrepancy."
        ],
        stem="Figure_S5_CCFT_Pain_Intensity_Pearson_Forest",
        out_dirs=(out_fig,),
        copies=[(out_rfig, "CCFT_performance_index_and_pain_intensity_Pearson_forest")],
    )

    # --- FIGURE S6: Funnel plot for Supine flexor head lift (k = 15) ---
    sub_hl = se_all[(se_all["Analysis"] == "Supine flexor head lift") & (se_all["Effect measure"] == "MD")]
    p_hl_row = pooled_ref[pooled_ref["Analysis"] == "Supine flexor head lift"].iloc[0]
    draw_funnel_plot(
        sub_hl, res_hl,
        p_hl_row["Egger intercept"], p_hl_row["Egger SE"], p_hl_row["Egger p-value"],
        stem="Figure_S6_Supine_Head_Lift_Funnel",
        out_dirs=(out_fig,),
        copies=[(out_rfig, "Supine_flexor_head_lift_funnel")],
    )

    # --- FIGURE S7: Leave-One-Out Sensitivity Analysis (Head Lift + Fixed 2 kg) ---
    draw_loo_figure(loo_all, se_all, res_hl, res_f2, stem="Figure_S7_Leave_One_Out_Sensitivity", out_dirs=(out_fig,))

    # --- FIGURE S8: JBI Critical Appraisal Summary (n = 62) ---
    draw_jbi_summary(bias_ov, stem="Figure_S8_JBI_Critical_Appraisal_Summary", out_dirs=(out_fig,))

    print(f"[DONE] Figures saved in:\n  - {out_fig}\n  - {out_rfig}")


if __name__ == "__main__":
    main()

"""Render audit figures from release-level metadata and aggregate results."""
from pathlib import Path
import argparse
import csv
import json
from textwrap import fill

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image, ImageDraw, ImageFont

INPUT = Path(__file__).resolve().parent
INK = "#14263d"
BLUE = "#225679"
DARK = "#334c60"
PAPER = "white"


def rows(name):
    with (INPUT / name).open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp))


def release_figure(out):
    data = rows("evidence_coverage.csv")
    purposes = rows("analysis_purposes.csv")
    assert len(data) == 7 and len(purposes) == 3
    canvas = Image.new("RGB", (3600, 3540), PAPER)
    draw = ImageDraw.Draw(canvas)

    def font(size, bold=False):
        filename = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
        return ImageFont.truetype(str(Path(matplotlib.get_data_path()) / "fonts" / "ttf" / filename), size)

    def cell(x, y, w, h, value, size=70, bold=False, align="center", color=INK):
        s = value.replace("|", "\n")
        for pts in range(size, 53, -1):
            f = font(pts, bold)
            box = draw.multiline_textbbox((0, 0), s, font=f, spacing=11, align=align)
            width, height = box[2] - box[0], box[3] - box[1]
            if width < w - 42 and height < h - 14:
                break
        else:
            raise ValueError("Cell overflow in " + s)
        tx = x + (22 if align == "left" else (w - width) / 2) - box[0]
        ty = y + (h - height) / 2 - box[1]
        draw.multiline_text((tx, ty), s, font=f, fill=color, spacing=11, align=align)

    cell(90, 50, 3430, 155, "A   Data available in each release", 102, True, "left")
    edges = [105, 653, 1112, 1552, 2128, 3495]
    columns = ["Release", "Stool", "Blood", "COPD|label", "What limits the comparison"]
    for j, title in enumerate(columns):
        draw.rectangle((edges[j], 268, edges[j+1], 478), fill="#e7eff5", outline="#b4c1c9", width=2)
        cell(edges[j], 268, edges[j+1]-edges[j], 210, title, 72, True)
    for i, row in enumerate(data):
        y = 478 + 226*i
        for j, key in enumerate(("release", "stool", "blood", "copd_label", "restriction")):
            value = row[key]
            fill_color = "#f7f9fb" if i % 2 else PAPER
            if 1 <= j <= 3:
                fill_color = "#dbeaf1" if value in ("Yes", "Cases and|controls") else "#eef1f4"
                if row["release"] == "AECOPD":
                    fill_color = "#f6edd7"
            draw.rectangle((edges[j], y, edges[j+1], y+226), fill=fill_color, outline="#b4c1c9", width=2)
            cell(edges[j], y, edges[j+1]-edges[j], 226, value, 68 if j != 4 else 66,
                 align="left" if j in (0, 4) else "center")
    notes = [
        "ST001639 and ST002088 share a source. People were not linked across releases.",
        "The AECOPD workbook has a possible blood block for cases only.",
        "No release pairs stool and blood in both COPD cases and controls."
    ]
    for i, line in enumerate(notes):
        cell(90, 2100 + i*109, 3430, 104, line, 72, align="left")
    cell(90, 2500, 3430, 155, "B   Purpose of the analyses", 102, True, "left")
    for i, line in enumerate(purposes):
        y = 2710 + i*255
        draw.rectangle((105, y, 913, y+222), fill="#e7eff5")
        cell(105, y, 808, 222, line["purpose"], 70, True, "left")
        cell(934, y, 2561, 222, line["comparisons"], 68, align="left")
    canvas.save(out / "Figure_1.tif", dpi=(600, 600), compression="tiff_lzw")


def flow_figure(out):
    audit = json.loads((INPUT / "audit_extract.json").read_text(encoding="utf-8"))
    p, a = audit["audit"]["st001639"], audit["audit"]["arivale"]
    s, b = audit["copd_stool_audit"], audit["bowerman_stool_audit"]
    f, x = audit["spiromics_fev1_audit"], audit["xuq_original_source_audit"]
    c = audit["aecopd_paired_audit"]
    n7 = next(r["n_complete"] for r in rows("S7.csv") if r["metabolite"] == "hippurate")
    n3, n5 = [set(r["n_complete"] for r in rows(name)) for name in ("S3.csv", "S5.csv")]
    assert len(n3) == len(n5) == 1
    assert p["case"] + p["control"] + p["excluded_missing_copd"] == p["matrix_samples"]
    assert s["stool_copd_cases"] + s["stool_controls"] == s["stool_rows"]
    assert b["bowerman_copd_n"] + b["bowerman_control_n"] == b["source_sample_columns"]
    assert c["case_keys_exactly_match_all_omics"]
    data = [
        ("ST001639\nPlasma", f'{p["clinical_rows"]} metadata rows\n{p["matrix_samples"]} keyed samples',
         f'{p["case"]} case labels\n{p["control"]} control labels', f'{n7} records for\nhippurate'),
        ("Arivale\nStool and blood", f'{a["gut_rows"]} stool IDs\n{a["plasma_rows"]} blood IDs',
         f'{a["matched_rows"]} matched pairs', 'No verified\nCOPD group'),
        ("DATA2873\nStool", f'{s["clinical_rows"]} clinical records\n{s["stool_rows"]} stool matches',
         f'{s["stool_copd_cases"]} cases\n{s["stool_controls"]} controls',
         f'{n3.pop()} records for COPD\n{s["fev1_complete_case_n"]} cases for FEV₁ % pred.'),
        ("Bowerman\nStool", f'{b["source_variant_rows"]} ASVs\n{b["source_sample_columns"]} samples',
         f'{b["bowerman_copd_n"]} cases\n{b["bowerman_control_n"]} controls', 'No matched blood\nin these tables'),
        ("ST002088\nPlasma", f'{f["metabolite_samples"]} assayed',
         f'{f["clinical_samples"]} matched\nclinical records', f'{n5.pop()} records for FEV₁\nNo COPD label'),
        ("AECOPD\nSelected signals", f'{c["case_n"]} cases\n{c["control_n"]} controls',
         f'{c["case_n"]} cases linked\nto X and F blocks',
         f'{c["metabolite_control_n"]} controls with\nmetabolite data'),
        ("XuQ\nFamily study", f'{x["bundle_matched_source_metadata_and_plasma"]} paired records',
         f'{x["control_labels"]} labelled Control\n{x["eligible_control_no_recorded_disease_no_recent_antibiotic"]} met restrictions',
         f'{x["bacteroides_hippurate_source_adjusted"]["n"]} records for the\nadjusted key pair')
    ]
    fig, ax = plt.subplots(figsize=(10.8, 7.3))
    fig.subplots_adjust(left=0.012, right=0.988, bottom=0.012, top=0.988)
    ax.set_xlim(0, 12)
    ax.set_ylim(-0.85, 8.15)
    ax.axis("off")
    ax.text(0.05, 7.78, "Samples linked within each release", fontsize=17, weight="bold", color=INK)
    ax.text(0.05, 7.37, "ST001639 and ST002088 share a source. The counts refer to records within each release.", fontsize=11.3, color=DARK)
    for i, (label, *values) in enumerate(data):
        y = 6.62 - i * 1.01
        ax.text(0.05, y, label, va="center", color=INK, weight="bold", fontsize=10.2)
        for left, val, color in zip((2.05, 5.46, 8.87), values, ("#e9f1f7", "#dcece7", "#f4eee1")):
            ax.add_patch(FancyBboxPatch((left, y-0.375), 2.88, 0.75, boxstyle="round,pad=0.035,rounding_size=0.06",
                                       facecolor=color, edgecolor="#91a6b6", linewidth=0.8))
            ax.text(left+1.44, y, val, color=INK, va="center", ha="center", fontsize=10.3)
        for left in (4.96, 8.37):
            ax.annotate("", xy=(left+0.463, y), xytext=(left, y), arrowprops=dict(arrowstyle="->", color=DARK))
    ax.text(0.05, -0.22, "Each ST001639 block also had a column without a sample key. These values were excluded.", color=DARK, fontsize=10.1)
    ax.text(0.05, -0.58, "The AECOPD specimen assignments are inferred. The XuQ key pair is Bacteroides and hippurate.", color=DARK, fontsize=10.1)
    fig.savefig(out / "Figure_S2.png", dpi=600, facecolor=PAPER)
    plt.close(fig)


def correlation_figure(out):
    d = rows("S12.csv")
    assert len(d) == 40 and {r["n"] for r in d} == {"22"}
    displayed = sorted(d, key=lambda r: float(r["p"]))[:10][::-1]
    fig, ax = plt.subplots(figsize=(9.0, 6.1))
    fig.subplots_adjust(left=0.395, bottom=0.155, top=0.91, right=0.875)
    ax.scatter([float(r["spearman_rho"]) for r in displayed], range(len(displayed)), color=BLUE, s=45)
    ax.axvline(0, color=DARK, linewidth=0.85)
    names = [fill(r["metabolite"], width=32) for r in displayed]
    ax.set_yticks(range(len(displayed)), names, fontsize=10)
    ax.set_xlim(-1, 1)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1])
    ax.set_ylim(-0.58, 9.65)
    ax.set_xlabel("Spearman ρ for the X and F blocks in 22 AECOPD cases", fontsize=10.6, labelpad=7)
    ax.spines[["right", "top"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.text(0.5, 1.04, "Ten pairs with the lowest nominal P values", ha="center",
            transform=ax.transAxes, color=INK, weight="bold", fontsize=12)
    ax.text(1.035, 1.04, "BH q", transform=ax.transAxes, color=INK, weight="bold", fontsize=10)
    for i, r in enumerate(displayed):
        ax.text(1.07, i, f'{float(r["q_BH_40"]):.3f}', va="center", color=INK, fontsize=10)
    fig.text(0.5, 0.025, "Serum (X) and faecal (F) origins are inferred. Adjustment includes all 40 pairs.",
             ha="center", color=DARK, fontsize=10.4)
    fig.savefig(out / "Figure_S6.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def plasma_figure(out):
    values = rows("mwtab_five.csv")
    hip = next(r for r in values if r["feature"] == "hippurate")
    m = sum(r["status"] == "ok" for r in rows("mwtab_all.csv"))
    fig, ax = plt.subplots(figsize=(8.2, 4.2))
    fig.subplots_adjust(left=.275, right=.965, bottom=.275, top=.86)
    ax.axvline(0, linewidth=1, color="#788591")
    for i, r in enumerate(values[::-1]):
        lo, beta, hi = [float(r[k]) for k in ("lo95","beta","hi95")]
        ax.errorbar(beta, i, xerr=[[beta-lo], [hi-beta]], fmt="o", color=BLUE, capsize=4, ms=6, lw=1.6)
    ax.set_yticks(range(len(values)), [r["feature"] for r in values[::-1]], fontsize=11)
    ax.set_ylim(-.55, len(values)-.45)
    ax.set_xlim(-.26,.415)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("Case minus control in log₂ plasma signal (SD)", fontsize=10.8)
    fig.text(.5,.93,"Plasma differences by deposited COPD label in ST001639",ha="center",weight="bold",color=INK,fontsize=13)
    fig.text(.5,.092, f'Hippurate   •   q = {float(hip["q_five"]):.4f} for five candidates   •   q = {float(hip["q_wide_HC3"]):.4f} for {m} features',
             ha="center",fontsize=10.5,color=INK)
    fig.text(.5,.036,"Whiskers show 95% HC3 intervals. Age and clinical kidney function were unavailable.",
             ha="center",fontsize=10,color=DARK)
    fig.savefig(out / "Figure_2.tif", dpi=600, pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)


def spirometry_figure(out):
    values = rows("S5.csv")
    assert len(values) == 5 and len({r["n_complete"] for r in values}) == 1
    fig, ax = plt.subplots(figsize=(8.35, 4.15))
    fig.subplots_adjust(left=.262, right=.937, bottom=.285, top=.85)
    ax.axvline(0, linewidth=1, color="#788591")
    for i, r in enumerate(values[::-1]):
        lo, beta, hi = [float(r[k]) for k in ("lo", "beta_l_per_sd", "hi")]
        assert lo < beta < hi
        ax.errorbar(beta, i, xerr=[[beta-lo], [hi-beta]], fmt="o", color=BLUE, capsize=4, ms=6, lw=1.6)
    ax.set_yticks(range(len(values)), [r["metabolite"] for r in values[::-1]], fontsize=11)
    ax.set_ylim(-.55, len(values)-.45)
    ax.set_xlim(-.10, .161)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("Difference in post-bronchodilator FEV₁ (L) per SD of log₂ signal", fontsize=10.5)
    fig.text(.5,.93,"Plasma metabolites and absolute FEV₁ in ST002088",ha="center",weight="bold",color=INK,fontsize=13)
    fig.text(.5,.092,f'{values[0]["n_complete"]} complete records   •   Whiskers show 95% HC3 intervals.',
             ha="center",fontsize=10.5,color=INK)
    fig.text(.5,.036,"The outcome is in litres. Height and FEV₁ as a percentage of predicted were unavailable.",
             ha="center",fontsize=10,color=DARK)
    fig.savefig(out / "Figure_5.tif", dpi=600, pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)


def xuq_figure(out):
    values = [r for r in rows("S16.csv") if r["population"] == "control_label_only"]
    n = json.loads((INPUT / "audit_extract.json").read_text(encoding="utf-8"))["audit"]["arivale"]["matched_rows"]
    n_xuq = [int(r["n"]) for r in values]
    assert len(values) == len({(r["genus"],r["metabolite"]) for r in values}) == 115
    fig, ax = plt.subplots(figsize=(8.75,6.05))
    fig.subplots_adjust(left=.125, right=.705, bottom=.235, top=.885)
    symbols = [("o", "#286895"),("s", "#ba641d"),("^", "#008673"),("D", "#784986"),("v", "#b72e50")]
    names = list(dict.fromkeys(r["metabolite"] for r in values))
    assert len(names) == len(symbols)
    ax.axhline(0, color="#a7b7bf", lw=1, zorder=0)
    ax.axvline(0, color="#a7b7bf", lw=1, zorder=0)
    for name, (shape, color) in zip(names, symbols):
        data = [r for r in values if r["metabolite"] == name]
        assert len(data) == 23
        ax.scatter([float(r["arivale_beta"]) for r in data], [float(r["xuq_beta"]) for r in data],
                   color=color, marker=shape, alpha=.83, s=38, edgecolors="white", linewidths=.4, label=name)
    ax.legend(loc="center left", bbox_to_anchor=(1.005,.5),frameon=False,fontsize=10.1)
    ax.set_xlim(-.33,.20)
    ax.set_ylim(-.60,.37)
    ax.set_xlabel(f"Arivale adjusted coefficient ({n} linked records)",fontsize=10.8)
    ax.set_ylabel("XuQ age-adjusted coefficient (Control label)",fontsize=10.8)
    ax.spines[["top","right"]].set_visible(False)
    fig.text(.5,.94,"Stool and blood associations for 115 matched labels",ha="center",weight="bold",color=INK,fontsize=13)
    fig.text(.5,.102,f'Each point is a coefficient pair for one stool feature and one metabolite. XuQ included {min(n_xuq)}–{max(n_xuq)} records per model.',
             ha="center",fontsize=10,color=DARK)
    fig.text(.5,.056,"Descriptive estimates only. The XuQ models shown here did not account for family clustering.",
             ha="center",fontsize=10.4,color=INK)
    fig.savefig(out / "Figure_S1.png",dpi=600,facecolor=PAPER)
    plt.close(fig)


def ranked_figure(out):
    data = rows("mwtab_all.csv")
    fig, axes = plt.subplots(1,2,figsize=(10,4.75),sharey=True)
    fig.subplots_adjust(left=.09,right=.97,bottom=.27,top=.83,wspace=.12)
    for ax, qfield, title in zip(axes, ("q_wide_HC3","q_wide_contrast"),
                                 ("A   Full HC3 covariance", "B   Contrast-specific sensitivity")):
        items = sorted([r for r in data if r[qfield]], key=lambda r: float(r["p"]))
        m = len(items)
        x = list(range(1,m+1))
        values = [float(r["p"]) for r in items]
        assert all(v>0 for v in values)
        k = next(i for i,r in enumerate(items) if r["feature"]=="hippurate")
        q = [float(r[qfield]) for r in items]
        ax.plot(x,values,lw=1.7,color=BLUE,label="Observed P")
        ax.plot(x,[.05*i/m for i in x],color="#944414",ls="--",lw=1.55,label="BH threshold at 0.05")
        ax.scatter([k+1],[values[k]],color="#84274b",s=41,zorder=3)
        ax.annotate(f"Hippurate, rank {k+1}",xy=(k+1,values[k]),xytext=(1.3,.165),fontsize=10.2,
                    arrowprops={"arrowstyle":"->","color":DARK},color=INK)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(.85,1300)
        ax.set_ylim(.00003,1.35)
        ax.set_title(title,fontsize=12.2,weight="bold",color=INK,pad=25)
        ax.text(.5,1.035,f'{m} features   •   minimum q = {min(q):.4f}   •   {sum(a < .05 for a in q)} below 0.05',
                transform=ax.transAxes,ha="center",color=DARK,fontsize=10)
        ax.set_xlabel("Rank by nominal P",fontsize=10.5)
        ax.spines[["top","right"]].set_visible(False)
    axes[0].set_ylabel("Nominal P",fontsize=10.5)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center",bbox_to_anchor=(.5,.065),frameon=False,ncol=2)
    fig.text(.5,.026,"The sensitivity analysis retains 31 additional contrasts affected by unit leverage.",ha="center",color=DARK,fontsize=10)
    fig.savefig(out / "Figure_S3.png",dpi=600,facecolor=PAPER)
    plt.close(fig)


def terminal(row):
    """Keep the archived spelling for matching and exclusion."""
    return row["taxon"].rsplit(".", 1)[-1]


def display_name(key):
    return key.replace("_", " ")


def stool_sets():
    """Use the complete testing families, then select rows for display."""
    all_pairs = rows("S2.csv")
    assert len(all_pairs) == 355 and {r["n_complete"] for r in all_pairs} == {"456"}
    hits = [r for r in all_pairs if r["metabolite"] == "hippurate" and float(r["q_bh_all"]) < .05]
    named = [r for r in hits if terminal(r) not in ("nan", "")]
    assert len(hits) == 29 and len(named) == 26
    hip = sorted(named, key=lambda r: float(r["p"]))[:8]

    # q_bh_all is the Arivale q value in BOTH overlap tables.
    # The ordering variable is the nominal P in DATA2873.
    contrasts, spirometry = rows("S4.csv"), rows("S15.csv")
    assert len(contrasts) == len(spirometry) == 38
    copd = [r for r in contrasts if float(r["q_bh_all"]) < .05]
    fev = [r for r in spirometry if float(r["q_bh_all"]) < .05]
    assert len(copd) == 11 and len(fev) == 9
    copd.sort(key=lambda r: float(r["p_stool"]))
    fev.sort(key=lambda r: float(r["p"]))
    return hip, copd[:10], fev


def forest(out, filename, records, labels, fields, limits, ticks, height, title, xlabel, notes):
    fig, ax = plt.subplots(figsize=(7.5, height))
    fig.subplots_adjust(left=.401, right=.966, bottom=1.12/height, top=1-.54/height)
    ax.axvline(0, linewidth=1, color="#788591")
    for i, r in enumerate(records):
        lo, beta, hi = (float(r[k]) for k in fields)
        assert limits[0] < lo < beta < hi < limits[1]
        ax.errorbar(beta, i, xerr=[[beta-lo], [hi-beta]], fmt="o",
                    color=BLUE, capsize=4, ms=6, lw=1.6)
    ax.set_yticks(range(len(records)), [display_name(k) for k in labels], fontsize=10.8)
    ax.set_ylim(len(records)-.45, -.55)
    ax.set_xticks(ticks)
    ax.set_xlim(*limits)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel(xlabel, fontsize=10.6, labelpad=5)
    fig.text(.5, 1-.29/height, title, ha="center", weight="bold", color=INK, fontsize=13)
    fig.text(.5, .39/height, notes[0], ha="center", fontsize=10.5, color=INK)
    fig.text(.5, .15/height, notes[1], ha="center", fontsize=10.3, color=DARK)
    fig.savefig(out / filename, dpi=600, pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)


def stool_figures(out):
    hip, copd, fev = stool_sets()
    stool, lung = rows("S3.csv"), rows("S14.csv")
    assert len(stool) == 85 and len(lung) == 86
    assert {r["n_complete"] for r in stool+copd} == {"61"}
    assert {r["n_complete"] for r in lung+fev} == {"41"}
    assert min(float(r["q_bh_stool"]) for r in stool) >= .05
    minq = min(float(r["q_bh_case_genera"]) for r in lung)
    forest(out, "Figure_3.tif", hip, [terminal(r) for r in hip],
           ("lo", "beta", "hi"), (-.45, .45), [-.4, -.2, 0, .2, .4], 5.1,
           "Stool features and plasma hippurate in Arivale",
           "Log₂ hippurate (SD) per SD of stool CLR",
           (f'{hip[0]["n_complete"]} linked records   •   Whiskers show 95% HC3 intervals.',
            "All eight associations had q < 0.05 across 355 tests. COPD status was unverified."))
    forest(out, "Figure_4.tif", copd, [r["genus"] for r in copd],
           ("lo_stool", "beta_stool", "hi_stool"), (-1.2, 1.4), [-1, -.5, 0, .5, 1], 5.7,
           "Stool differences by COPD status in DATA2873",
           "Case minus control in stool CLR (SD)",
           (f'{copd[0]["n_complete"]} complete records   •   Whiskers show 95% HC3 intervals.',
            f'None of the {len(stool)} tests had q < 0.05. No paired blood measurements were available.'))
    forest(out, "Figure_S7.tif", fev, [r["genus"] for r in fev],
           ("lo", "beta_fev1_pct_points_per_genus_sd", "hi"), (-14, 9.5), [-10, -5, 0, 5], 5.6,
           "Stool features and FEV₁ in DATA2873 cases",
           "FEV₁ % predicted (percentage points) per SD of stool CLR",
           (f'{fev[0]["n_complete"]} complete cases   •   Whiskers show 95% HC3 intervals.',
            f'The lowest q across {len(lung)} tests was {minq:.3f}. Selection used Arivale indolepropionate results.'))


def stool_comparison(out):
    rows20 = rows("S20.csv")
    assert len(rows20) == 26 and len({r["genus"] for r in rows20}) == 26
    assert {(r["n_bowerman"], r["n_data2873"]) for r in rows20} == {("57", "65")}
    fig, ax = plt.subplots(figsize=(7.5, 5.6))
    fig.subplots_adjust(left=.141, right=.951, bottom=.22, top=.885)
    ax.axhline(0, lw=1, color="#a7b7bf", zorder=0)
    ax.axvline(0, lw=1, color="#a7b7bf", zorder=0)
    groups = {True: [], False: []}
    for r in rows20:
        x, y = (float(r["beta_copd_minus_control_sd_"+s]) for s in ("bowerman", "data2873"))
        assert -.94 < x < .94 and -.62 < y < .57 and x*y != 0
        same = x*y > 0
        assert str(same) == r["same_direction"]
        groups[same].append((x,y))
        if r["genus"] in ("Bacteroides", "Streptococcus"):
            right = r["genus"] == "Streptococcus"
            ax.annotate(r["genus"], (x, y), xytext=(-6 if right else 6, 7),
                        textcoords="offset points", ha="right" if right else "left",
                        color=INK, fontsize=10.6)
    assert len(groups[True]) == 8
    for key, marker, color, label in [(True, "o", BLUE, "Same sign"),
                                      (False, "^", "#b13e42", "Opposite signs")]:
        x, y = zip(*groups[key])
        ax.scatter(x, y, s=52, marker=marker, color=color, edgecolors="white", lw=.55,
                   label=f"{label} ({len(x)})")
    ax.set_xlim(-.94, .94)
    ax.set_ylim(-.62, .57)
    ax.set_xticks([-.8, -.4, 0, .4, .8])
    ax.set_xlabel("Bowerman case minus control (SD)", fontsize=10.8)
    ax.set_ylabel("DATA2873 case minus control (SD)", fontsize=10.8)
    ax.spines[["top","right"]].set_visible(False)
    fig.text(.5,.94,"Unadjusted stool contrasts for 26 shared genus labels",
             ha="center",weight="bold",color=INK,fontsize=13)
    fig.legend(loc="lower center", bbox_to_anchor=(.5,.06), frameon=False, ncol=2, fontsize=10.5)
    fig.text(.5,.03,"Estimates use within-release SDs for Bowerman (n = 57) and DATA2873 (n = 65).",
             ha="center", color=DARK, fontsize=10.3)
    fig.savefig(out / "Figure_S4.png", dpi=600, facecolor=PAPER)
    plt.close(fig)


def creatinine_figure(out):
    data = rows("S21.csv")
    names = list(dict.fromkeys(r["metabolite"] for r in data))
    assert len(data) == 10 and len(names) == 5
    assert {r["n_complete"] for r in data if r["metabolite"] == "indolepropionate"} == {"609"}
    assert {r["n_complete"] for r in data if r["metabolite"] != "indolepropionate"} == {"623"}
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    fig.subplots_adjust(left=.278, right=.963, bottom=.268, top=.881)
    ax.axvline(0, linewidth=1, color="#788591")
    specs = [("original_covariates", -.125, "o", BLUE, "Original covariates"),
             ("plus_creatinine_relative_signal", .125, "s", "#b95b19", "With relative creatinine signal")]
    for spec, offset, marker, color, label in specs:
        group = {r["metabolite"]:r for r in data if r["specification"] == spec}
        for i, name in enumerate(names):
            lo, beta, hi = (float(group[name][k]) for k in ("lo", "beta", "hi"))
            assert -.26 < lo < beta < hi < .415
            ax.errorbar(beta, i+offset, xerr=[[beta-lo], [hi-beta]], fmt=marker,
                        color=color, capsize=3.5, ms=5.6, lw=1.55, label=label if i == 0 else None)
    ax.set_yticks(range(len(names)), names, fontsize=10.8)
    ax.set_ylim(len(names)-.45, -.55)
    ax.set_xlim(-.26, .415)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("Case minus control in log₂ plasma signal (SD)", fontsize=10.8)
    fig.text(.5,.93,"Adjustment for the relative creatinine signal in ST001639",
             ha="center",weight="bold",color=INK,fontsize=13)
    fig.legend(loc="lower center", bbox_to_anchor=(.5,.069), frameon=False, ncol=2, fontsize=10.4)
    fig.text(.5,.031,"95% HC3 intervals   •   609 records for indolepropionate and 623 for each other signal",
             ha="center",color=DARK,fontsize=10.2)
    fig.savefig(out / "Figure_S5.png", dpi=600, facecolor=PAPER)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path, help="Destination for the figures")
    folder = ap.parse_args().directory
    folder.mkdir(parents=True, exist_ok=True)
    release_figure(folder)
    plasma_figure(folder)
    stool_figures(folder)
    spirometry_figure(folder)
    xuq_figure(folder)
    flow_figure(folder)
    ranked_figure(folder)
    stool_comparison(folder)
    creatinine_figure(folder)
    correlation_figure(folder)

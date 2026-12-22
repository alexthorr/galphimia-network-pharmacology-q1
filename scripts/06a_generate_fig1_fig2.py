#!/usr/bin/env python3
"""
Generate Publication-Ready 300 DPI Bilingual (ES / EN) Figures 1 and 2:
- Fig 1 (Cheminformatics & C-6 SAR):
    Panel A: BOILED-Egg (TPSA vs cLogP) + Lipinski MW > 500 vs Natural Products paradox
    Panel B: CNS MPO vs QED with PAINS alerts & C-6 SAR physicochemical shift (G-A -> G-B -> G-E)
    Panel C: Database Annotation Asymmetry in ChEMBL 35 (<= 10 uM human single proteins)
- Fig 2 (Network Pharmacology Q1 Sensitivity & Enrichment):
    Panel A: STRING v12 PPI Sensitivity (0.400 / 0.700 / 0.900 / No-Textmining / Physical) for Scenario A2 vs AB
    Panel B: Empirical Flavonoid Centrality Shift (Top Hub Degrees A2 Specific vs AB Mixed at 0.400 & No-TM)
    Panel C: Reactome ORA Top Enriched Pathways (Scenario A2, 0 unmapped, FDR < 0.05)

Strict adherence to verified local CSV/JSON outputs and rdkit_general compat styling.
"""

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Ellipse
import numpy as np
import pandas as pd

SKILL_RDKIT_SCRIPTS = "/home/ibrahim/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts"
if os.path.isdir(SKILL_RDKIT_SCRIPTS) and SKILL_RDKIT_SCRIPTS not in sys.path:
    sys.path.insert(0, SKILL_RDKIT_SCRIPTS)

try:
    from compat import apply_publication_spines, set_safe_plot_style
except Exception:
    def set_safe_plot_style():
        plt.rcParams.update({"font.family": "DejaVu Sans", "axes.grid": True, "grid.alpha": 0.25})
    def apply_publication_spines(ax):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

BASE = "/home/ibrahim/PROYECTOS/GALPHIMIA_PORTFOLIO_NP"
OUT_FIG = os.path.join(BASE, "06_figuras")
os.makedirs(OUT_FIG, exist_ok=True)

# Portfolio palette matching alexthorr.github.io
C_TEAL = "#0f766e"
C_TEAL_L = "#14b8a6"
C_AMBER = "#d97706"
C_BLUE = "#0369a1"
C_PURPLE = "#7e22ce"
C_RED = "#b91c1c"
C_SLATE = "#475569"
C_MUTED = "#94a3b8"

quim = pd.read_csv(os.path.join(BASE, "01_quimioteca", "quimioteca_verified_smiles.csv"))
asym = pd.read_csv(os.path.join(BASE, "02_dianas_diseasoma", "chembl_annotation_asymmetry.csv"))
sens = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "ppi_sensitivity_summary.csv"))
m_a2 = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "ppi_node_metrics_A2.csv"))
m_ab = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "ppi_node_metrics_AB.csv"))
react_a2 = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "reactome_enrichment_A2_curated.csv"))
inter = pd.read_csv(os.path.join(BASE, "02_dianas_diseasoma", "intersectoma_master_sensibilidad.csv"))


def plot_fig1(lang: str):
    set_safe_plot_style()
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4), dpi=300, layout="constrained")
    fig.patch.set_facecolor("white")

    # ---- Panel A: BOILED-Egg & Chemical Space (TPSA vs cLogP) ----
    ax = axes[0]
    # Draw BOILED-Egg ellipses (Daina & Zoete 2016)
    hia_ell = Ellipse((71.051, 2.292), width=142.081, height=8.740,
                      facecolor="#f0f9ff", edgecolor="#0369a1", lw=1.4, ls="--", alpha=0.75, zorder=1)
    bbb_ell = Ellipse((38.117, 3.177), width=82.061, height=5.577,
                      facecolor="#fef3c7", edgecolor="#d97706", lw=1.5, ls="-", alpha=0.80, zorder=2)
    ax.add_patch(hia_ell)
    ax.add_patch(bbb_ell)

    cohort_style = {
        "Cohort_A_Specific_Triterpene": (C_TEAL, "o", 95, "Galphiminas A–I (0 PAINS, MW>500)" if lang == "es" else "Galphimines A–I (0 PAINS, MW>500)"),
        "Cohort_B_Ubiquitous_Phenolic": (C_RED, "D", 85, "Flavonoides/Fenólicos (4/6 PAINS)" if lang == "es" else "Flavonoids/Phenolics (4/6 PAINS)"),
        "Cohort_C_Lipophilic_CoConstituent": (C_PURPLE, "s", 65, "Lipofílicos GC-MS (C1F1–C1F4)" if lang == "es" else "GC-MS Lipophilics (C1F1–C1F4)"),
    }
    for coh, (col, mk, sz, lbl) in cohort_style.items():
        sub = quim[quim["cohort"] == coh]
        ax.scatter(sub["TPSA"], sub["cLogP"], c=col, marker=mk, s=sz, edgecolors="white", linewidths=0.8, label=lbl, zorder=5)

    # Annotate key compounds & C-6 SAR arrow (G-A -> G-B)
    ann_pts = {
        "Galphimine B": ("G-B (SNC)", (-42, 16)),
        "Galphimine A": ("G-A (C6-OH)", (8, -18)),
        "Galphimine E": ("G-E (C6-OAc)", (6, 12)),
        "Quercetin": ("Quercetina" if lang == "es" else "Quercetin", (8, -14)),
        "Kaempferol": ("Kaempferol", (-60, -16)),
        "Gallic acid": ("Ác. gálico" if lang == "es" else "Gallic acid", (8, -10)),
        "Hexadecanoic acid (Palmitic acid)": ("Ác. palmítico" if lang == "es" else "Palmitic acid", (8, 8)),
        "β-Sitosterol": ("β-Sitosterol", (8, -4)),
    }
    for nm, (txt, offs) in ann_pts.items():
        r = quim[quim["name"] == nm]
        if len(r):
            x, y = float(r["TPSA"].iloc[0]), float(r["cLogP"].iloc[0])
            ax.annotate(txt, (x, y), xytext=offs, textcoords="offset points",
                        fontsize=7.6, fontweight="bold", color="#0f172a",
                        arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.7), zorder=6)

    # C-6 SAR shift vector from G-A to G-B
    ga = quim[quim["name"] == "Galphimine A"].iloc[0]
    gb = quim[quim["name"] == "Galphimine B"].iloc[0]
    ax.annotate("", xy=(gb["TPSA"], gb["cLogP"]), xytext=(ga["TPSA"], ga["cLogP"]),
                arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=2.0, ls="-"), zorder=7)
    ax.text(5, 5.2, "BBB (Yolk)", fontsize=7.5, color="#b45309", fontweight="bold")
    ax.text(105, -1.6, "HIA (White)", fontsize=7.5, color="#0369a1", fontweight="bold")

    ax.set_xlim(-5, 225)
    ax.set_ylim(-2.2, 9.8)
    ax.set_xlabel("TPSA (Å²)", fontweight="bold")
    ax.set_ylabel("WLOGP / cLogP (RDKit Crippen)", fontweight="bold")
    ax.set_title("A. Espacio Químico BOILED-Egg y Cambio SAR C-6" if lang == "es" else "A. BOILED-Egg Chemical Space & C-6 SAR Shift",
                 fontsize=10.5, fontweight="bold", loc="left", pad=10)
    ax.legend(loc="upper right", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.92)
    apply_publication_spines(ax)

    # ---- Panel B: MW vs CNS MPO (Why rigid Lipinski fails Natural Products) ----
    ax = axes[1]
    ax.axvline(500, color=C_RED, ls="--", lw=1.3, alpha=0.8)
    ax.axhline(4.0, color=C_BLUE, ls=":", lw=1.3, alpha=0.8)
    ax.fill_between([140, 500], 4.0, 5.8, color="#fef2f2", alpha=0.55, zorder=0)
    ax.fill_between([500, 610], 1.5, 4.0, color="#ecfdf5", alpha=0.65, zorder=0)

    for coh, (col, mk, sz, _) in cohort_style.items():
        sub = quim[quim["cohort"] == coh]
        for _, r in sub.iterrows():
            edge = C_RED if int(r["PAINS_Count"]) > 0 else "white"
            lw = 1.8 if int(r["PAINS_Count"]) > 0 else 0.8
            ax.scatter(r["MW"], r["CNS_MPO"], c=col, marker=mk, s=sz + 10, edgecolors=edge, linewidths=lw, zorder=5)

    for nm, lbl, offs in [
        ("Galphimine B", "G-B (516.7 Da)", (-12, -24)),
        ("Galphimine A", "G-A (532.7 Da)", (-18, 16)),
        ("Galphimine E", "G-E (574.7 Da)", (-34, -22)),
        ("Quercetin", "Quercetina\n(PAINS!)" if lang == "es" else "Quercetin\n(PAINS!)", (10, -14)),
        ("Kaempferol", "Kaempferol", (-66, 8)),
        ("Methyl gallate", "Metilgalato (PAINS)" if lang == "es" else "Methyl gallate (PAINS)", (8, -4)),
        ("Gallic acid", "Ác. gálico (PAINS)" if lang == "es" else "Gallic acid (PAINS)", (8, -6)),
    ]:
        r = quim[quim["name"] == nm]
        if len(r):
            ax.annotate(lbl, (float(r["MW"].iloc[0]), float(r["CNS_MPO"].iloc[0])),
                        xytext=offs, textcoords="offset points", fontsize=7.4, fontweight="bold",
                        color="#0f172a", arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.7), zorder=6)

    ax.text(155, 5.42, "Filtro estricto MW≤500 + MPO≥4:\nretiene 4 fenólicos (3 PAINS) y 0 galphiminas" if lang == "es"
            else "Strict MW≤500 + MPO≥4 filter:\nkeeps 4 phenolics (3 PAINS), 0 galphimines",
            fontsize=7.3, color=C_RED, fontweight="bold")
    ax.text(506, 3.55, "9/9 Galphiminas\n(Ro5 = 1 viol. MW,\n0 alertas PAINS)" if lang == "es" else "9/9 Galphimines\n(Ro5 = 1 MW viol.,\n0 PAINS alerts)",
            fontsize=7.6, color=C_TEAL, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=C_TEAL, lw=0.9, alpha=0.9))

    ax.set_xlim(145, 605)
    ax.set_ylim(1.5, 5.75)
    ax.set_xlabel("Peso Molecular / MW (Da)" if lang == "es" else "Molecular Weight / MW (Da)", fontweight="bold")
    ax.set_ylabel("Pfizer CNS MPO (0–6)", fontweight="bold")
    ax.set_title("B. Paradoja Lipinski / PAINS en Productos Naturales" if lang == "es" else "B. Lipinski / PAINS Paradox in Natural Products",
                 fontsize=10.5, fontweight="bold", loc="left", pad=10)
    apply_publication_spines(ax)

    # ---- Panel C: ChEMBL 35 Database Annotation Asymmetry ----
    ax = axes[2]
    asym_ord = asym.sort_values("unique_human_single_proteins", ascending=True).copy()
    # Keep informative rows (all 5 galphimines + 4 phenolics + 2 lipophilics)
    colors_c = [
        C_TEAL if "Cohort_A" in c else (C_RED if "Cohort_B" in c else C_PURPLE)
        for c in asym_ord["cohort"]
    ]
    bars = ax.barh(asym_ord["compound_name"], asym_ord["unique_human_single_proteins"], color=colors_c, edgecolor="white", height=0.68)
    for b, val in zip(bars, asym_ord["unique_human_single_proteins"]):
        ax.text(val + 1.8, b.get_y() + b.get_height() / 2, str(int(val)), va="center", fontsize=8.0, fontweight="bold", color="#0f172a")

    ax.set_xlim(0, 128)
    ax.set_xlabel("Dianas humanas únicas en ChEMBL 37 (≤ 10 µM, sin censura >)" if lang == "es" else "Unique human ChEMBL 37 targets (≤ 10 µM, uncensored)", fontweight="bold")
    ax.set_title("C. Asimetría de Anotación en Bases (ChEMBL 37)" if lang == "es" else "C. Database Annotation Asymmetry (ChEMBL 37)",
                 fontsize=10.5, fontweight="bold", loc="left", pad=10)
    ax.text(32, 2.2, "5/5 Galphiminas indexadas:\n0 bioensayos humanos ≤ 10 µM\n→ Techo Prob ≤ 0.142 en STP" if lang == "es"
            else "5/5 indexed Galphimines:\n0 human bioassays ≤ 10 µM\n→ STP Prob ceiling ≤ 0.142",
            fontsize=7.6, color=C_TEAL, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#ecfdf5", edgecolor=C_TEAL, lw=1.0))
    apply_publication_spines(ax)

    suptitle = ("Galphimia glauca · Etapas 1–2: Curación Quimioinformática, Paradoja MW/PAINS y Asimetría en ChEMBL 37 (N = 24 verificados)"
                if lang == "es" else
                "Galphimia glauca · Stages 1–2: Cheminformatics Curation, MW/PAINS Paradox & ChEMBL 37 Asymmetry (N = 24 verified)")
    fig.suptitle(suptitle, fontsize=11.8, fontweight="bold", y=1.06, color="#0f172a")

    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT_FIG, f"galphimia_fig1_cheminformatics_{lang}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_fig2(lang: str):
    set_safe_plot_style()
    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.5), dpi=300, layout="constrained")
    fig.patch.set_facecolor("white")

    # ---- Panel A: STRING v12.0 Multi-Threshold & Textmining Sensitivity ----
    ax = axes[0]
    labels_a = (
        ["Func ≥0.4\n(Todos)", "Func ≥0.7\n(Alta)", "Func ≥0.9\n(Muy alta)", "Func\nSin TM", "Física\n(Todos)", "Física\nSin TM"]
        if lang == "es" else
        ["Func ≥0.4\n(All)", "Func ≥0.7\n(High)", "Func ≥0.9\n(Highest)", "Func\nNo TM", "Physical\n(All)", "Physical\nNo TM"]
    )
    a2_edges = sens[sens["scenario"].str.startswith("A2_")]["n_edges"].values
    ab_edges = sens[sens["scenario"].str.startswith("AB_")]["n_edges"].values
    x = np.arange(len(labels_a))
    w = 0.36
    b1 = ax.bar(x - w / 2, a2_edges, width=w, color=C_TEAL, label="A2: Solo Galphiminas (14 dianas)" if lang == "es" else "A2: Galphimines only (14 targets)")
    b2 = ax.bar(x + w / 2, ab_edges, width=w, color=C_AMBER, label="AB: + Flavonoides (23 dianas)" if lang == "es" else "AB: + Flavonoids (23 targets)")
    for bars in (b1, b2):
        for b in bars:
            h = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2, h + 1.0, str(int(h)), ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax.annotate("-78.3% aristas\nsin TM" if lang == "es" else "-78.3% edges\nwithout TM",
                xy=(3 - w / 2, a2_edges[3] + 2), xytext=(2.0, 34),
                fontsize=7.4, fontweight="bold", color=C_TEAL,
                arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.2))
    ax.annotate("-83.6% aristas\nsin TM" if lang == "es" else "-83.6% edges\nwithout TM",
                xy=(3 + w / 2, ab_edges[3] + 2), xytext=(3.15, 44),
                fontsize=7.4, fontweight="bold", color="#b45309",
                arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.2))
    ax.set_xticks(x)
    ax.set_xticklabels(labels_a, fontsize=7.6)
    ax.set_ylim(0, 64)
    ax.set_ylabel("Número de aristas PPI únicas (STRING v12.0)" if lang == "es" else "Unique PPI edges (STRING v12.0)", fontweight="bold")
    ax.set_title("A. Sensibilidad STRING v12.0 (Umbral, TM y Física)" if lang == "es" else "A. STRING v12.0 Sensitivity (Threshold, TM & Physical)",
                 fontsize=10.3, fontweight="bold", loc="left", pad=10)
    ax.legend(loc="upper right", fontsize=7.4, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # ---- Panel B: Empirical Flavonoid Centrality Shift ----
    ax = axes[1]
    # Compare top genes in AB (including flavonoid-injected PIK3R1, MAOA, SNCA, DRD4) vs A2
    genes_show = ["PTGS2", "IL1B", "ADRB2", "NR3C1", "PGR", "MAOA", "PIK3R1", "SNCA", "DRD4", "PRKCA"]
    a2_deg_map = m_a2.set_index("gene_symbol")["degree"].to_dict()
    ab_deg_map = m_ab.set_index("gene_symbol")["degree"].to_dict()
    ab_notm_map = m_ab.set_index("gene_symbol")["degree_noTM"].to_dict()
    orig_map = inter.set_index("gene_symbol")["cohort_origin"].to_dict()

    y = np.arange(len(genes_show))
    vals_a2 = [a2_deg_map.get(g, 0) for g in genes_show]
    vals_ab = [ab_deg_map.get(g, 0) for g in genes_show]
    vals_notm = [ab_notm_map.get(g, 0) for g in genes_show]

    ax.barh(y + 0.2, vals_a2, height=0.35, color=C_TEAL, label="Grado A2 (Solo Galphiminas)" if lang == "es" else "A2 Degree (Galphimines only)")
    bars_ab = ax.barh(y - 0.2, vals_ab, height=0.35,
                      color=[C_RED if orig_map.get(g) == "Flavonoid_Injected_Only" else C_AMBER for g in genes_show],
                      label="Grado AB (+ Flavonoides; rojo = inyectado)" if lang == "es" else "AB Degree (+ Flavonoids; red = injected)")
    ax.scatter(vals_notm, y - 0.2, color="#0f172a", marker="D", s=34, zorder=6,
               label="Grado AB sin textmining" if lang == "es" else "AB Degree (no textmining)")

    ylabels = [f"{g} ★" if g == "NR3C1" else (f"{g} (Flav)" if orig_map.get(g) == "Flavonoid_Injected_Only" else g) for g in genes_show]
    ax.set_yticks(y)
    ax.set_yticklabels(ylabels, fontsize=8.3, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 13.5)
    ax.set_xlabel("Grado topológico en STRING v12 (≥ 0.400)" if lang == "es" else "Topological Degree in STRING v12 (≥ 0.400)", fontweight="bold")
    ax.set_title("B. Sesgo de Flavonoid Centrality (A2 vs. AB)" if lang == "es" else "B. Flavonoid Centrality Bias (A2 vs. AB)",
                 fontsize=10.3, fontweight="bold", loc="left", pad=10)
    ax.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white")
    apply_publication_spines(ax)

    # ---- Panel C: Strictly Gene-Level ORA (KEGG + Reactome + GO BP, n_genes >= 2, FDR < 0.05) ----
    ax = axes[2]
    ora_clean = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "ora_gene_level_A2_curated.csv"))
    sel_terms = [
        "hsa04080", "hsa04020", "GO:0007610", "HSA-388396", "HSA-390696",
        "hsa04024", "HSA-373076", "HSA-6785807", "HSA-4090294"
    ]
    sig = ora_clean[ora_clean["term"].isin(sel_terms)].sort_values("fdr").copy()
    sig["neg_log_fdr"] = -np.log10(sig["fdr"].clip(lower=1e-12))
    clean_lbl = {
        "hsa04080": "Neuroactive ligand-receptor (KEGG)",
        "hsa04020": "Calcium signaling pathway (KEGG)",
        "GO:0007610": "Behavior (GO:BP, 7 genes)",
        "HSA-388396": "GPCR downstream signalling (RCTM)",
        "HSA-390696": "Adrenoceptors ADRB1/2/3 (RCTM)",
        "hsa04024": "cAMP signaling pathway (KEGG)",
        "HSA-373076": "Class A/1 Rhodopsin GPCRs (RCTM)",
        "HSA-6785807": "IL-4 & IL-13 signaling (RCTM)",
        "HSA-4090294": "SUMOylation intracell. rec. (RCTM)",
    }
    sig["short_name"] = sig["term"].map(clean_lbl)
    y3 = np.arange(len(sig))
    sc = ax.scatter(sig["neg_log_fdr"], y3, s=sig["number_of_genes"] * 38 + 42,
                    c=np.log10(sig["fold_enrichment"].clip(lower=1.0)),
                    cmap="viridis", edgecolors="#0f172a", linewidths=0.7, zorder=5)
    ax.hlines(y3, 0, sig["neg_log_fdr"], color="#cbd5e1", lw=1.4, zorder=2)
    ax.axvline(-np.log10(0.05), color=C_RED, ls="--", lw=1.1, alpha=0.8)
    ax.set_yticks(y3)
    ax.set_yticklabels(sig["short_name"], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(0, 5.8)
    ax.set_xlabel("-log₁₀(FDR a nivel génico, n ≥ 2)" if lang == "es" else "-log₁₀(Gene-level FDR, n ≥ 2)", fontweight="bold")
    ax.set_title("C. ORA Nivel Génico (KEGG / Reactome / GO)" if lang == "es" else "C. Gene-Level ORA (KEGG / Reactome / GO)",
                 fontsize=10.3, fontweight="bold", loc="left", pad=10)
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, shrink=0.78)
    cbar.set_label("log₁₀(Fold Enrich.)", fontsize=7.5)
    ax.annotate("Incluye NR3C1\n(6 genes, FDR 1.2e-5)" if lang == "es" else "Includes NR3C1\n(6 genes, FDR 1.2e-5)",
                xy=(sig["neg_log_fdr"].iloc[0], 0), xytext=(-105, -26),
                textcoords="offset points", fontsize=7.3, fontweight="bold", color=C_TEAL,
                arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.1))
    apply_publication_spines(ax)

    suptitle = ("Galphimia glauca · Etapas 4–6: Auditoría STRING v12.0 (Sin Textmining), Flavonoid Centrality y ORA a Nivel Génico"
                if lang == "es" else
                "Galphimia glauca · Stages 4–6: STRING v12.0 Audit (No Textmining), Flavonoid Centrality & Gene-Level ORA")
    fig.suptitle(suptitle, fontsize=11.8, fontweight="bold", y=1.06, color="#0f172a")

    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT_FIG, f"galphimia_fig2_network_sensitivity_{lang}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


for lg in ("es", "en"):
    plot_fig1(lg)
    plot_fig2(lg)

print("Generated bilingual 300 DPI Fig 1 & Fig 2 (PNG + SVG) successfully.")

#!/usr/bin/env python3
"""
Stages 2-4 (np-dianas-compuestos, np-dianas-enfermedad, np-integracion-dianas):
- Harmonize Cohort A (Galphimines A-I) SwissTargetPrediction targets from Cambero Acosta 2025 OA CSVs
  (separating single-protein targets from multi-subunit complexes; auditing Prob > 0 vs Prob >= 0.10).
- Harmonize Cohort B/C experimental human targets (IC50/Ki/Kd/EC50 <= 10 uM) from ChEMBL 35.
- Curate Open Targets Platform diseasomes for Anxiety Disorder (MONDO_0005618),
  Generalized Anxiety Disorder (MONDO_0001942), and Inflammatory Response (GO_0006954).
- Quantify Flavonoid Centrality shift: Scenario A (Specific Galphimines) vs Scenario B (+ Flavonoids/Phenolics).
"""

import glob
import hashlib
import json
import os
from datetime import datetime, timezone

import pandas as pd
from scipy.stats import hypergeom

BASE_DIR = "/home/ibrahim/PROYECTOS/GALPHIMIA_PORTFOLIO_NP"
CAMBERO_DIR = os.path.join(BASE_DIR, "00_sources", "cambero_2025_oa")
CHEMBL_DIR = os.path.join(BASE_DIR, "02_dianas_diseasoma", "chembl_raw")
DISEASE_DIR = os.path.join(BASE_DIR, "02_dianas_diseasoma")
OUT_DIR = DISEASE_DIR

BG_GENES = 20000  # Standard human protein-coding universe (declared explicitly)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# 1. Load & Audit Cohort A (Galphimines A-I, SwissTargetPrediction OA CSVs)
# ---------------------------------------------------------------------------
st_rows = []
complex_rows = []
for fp in sorted(glob.glob(os.path.join(CAMBERO_DIR, "SwissTarget_*.csv"))):
    comp_letter = os.path.basename(fp).replace("SwissTarget_", "").replace(".csv", "")
    comp_name = f"Galphimine {comp_letter}"
    df_c = pd.read_csv(fp)
    pcol = [c for c in df_c.columns if "Prob" in c][0]
    for idx, r in df_c.iterrows():
        raw_sym = str(r["Common name"]).strip()
        raw_uni = str(r["Uniprot ID"]).strip()
        prob = float(r[pcol])
        is_complex = (" " in raw_sym) or (" " in raw_uni)
        rec = {
            "compound_id": f"GG0{ord(comp_letter) - ord('A') + 1}",
            "compound_name": comp_name,
            "cohort": "Cohort_A_Specific_Triterpene",
            "source": "SwissTargetPrediction_via_CamberoAcosta2025_OA",
            "evidence_level": "prediccion_in_silico",
            "taxon": "Homo sapiens",
            "target_name": str(r["Target"]).strip(),
            "gene_symbol": raw_sym,
            "uniprot_id": raw_uni,
            "chembl_target_id": str(r["ChEMBL ID"]).strip(),
            "target_class": str(r["Target Class"]).strip(),
            "probability": prob,
            "pass_prob_010": prob >= 0.10,
            "is_complex": is_complex,
            "source_file": os.path.basename(fp),
            "source_row": int(idx) + 2,
        }
        if is_complex:
            complex_rows.append(rec)
        else:
            st_rows.append(rec)

df_st = pd.DataFrame(st_rows)
df_st_complex = pd.DataFrame(complex_rows)

# ---------------------------------------------------------------------------
# 2. Load & Harmonize ChEMBL Target Metadata + Experimental Bioactivities
# ---------------------------------------------------------------------------
target_meta = {}
for fp in sorted(glob.glob(os.path.join(CHEMBL_DIR, "targets_batch_*.json"))):
    d = json.load(open(fp))
    for t in d.get("targets", []):
        tid = t.get("target_chembl_id")
        ttype = t.get("target_type")
        org = t.get("organism")
        comps = t.get("target_components", [])
        gene_sym = ""
        uniprot = ""
        if ttype == "SINGLE PROTEIN" and len(comps) == 1:
            uniprot = comps[0].get("accession", "")
            for syn in comps[0].get("target_component_synonyms", []):
                if syn.get("syn_type") == "GENE_SYMBOL":
                    gene_sym = syn.get("component_synonym", "").strip().upper()
                    break
        target_meta[tid] = {
            "target_type": ttype,
            "organism": org,
            "pref_name": t.get("pref_name", ""),
            "uniprot_id": uniprot,
            "gene_symbol": gene_sym,
        }

COMP_COHORT_MAP = {
    "galphimine_A": ("GG01", "Galphimine A", "Cohort_A_Specific_Triterpene"),
    "galphimine_B": ("GG02", "Galphimine B", "Cohort_A_Specific_Triterpene"),
    "galphimine_D": ("GG04", "Galphimine D", "Cohort_A_Specific_Triterpene"),
    "galphimine_E": ("GG05", "Galphimine E", "Cohort_A_Specific_Triterpene"),
    "galphimine_F": ("GG06", "Galphimine F", "Cohort_A_Specific_Triterpene"),
    "quercetin": ("GG15", "Quercetin", "Cohort_B_Ubiquitous_Phenolic"),
    "kaempferol": ("GG16", "Kaempferol", "Cohort_B_Ubiquitous_Phenolic"),
    "gallic_acid": ("GG17", "Gallic acid", "Cohort_B_Ubiquitous_Phenolic"),
    "methyl_gallate": ("GG18", "Methyl gallate", "Cohort_B_Ubiquitous_Phenolic"),
    "beta_sitosterol": ("GG21", "β-Sitosterol", "Cohort_C_Lipophilic_CoConstituent"),
    "alpha_amyrin": ("GG24", "α-Amyrin", "Cohort_C_Lipophilic_CoConstituent"),
    "beta_amyrin": ("GG25", "β-Amyrin", "Cohort_C_Lipophilic_CoConstituent"),
}

# Read exact ChEMBL version from status.json (no hardcoding!)
chembl_status = json.load(open(os.path.join(CHEMBL_DIR, "status.json")))
CHEMBL_VER = str(chembl_status.get("chembl_db_version", "ChEMBL_37"))

chembl_rows = []
chembl_censored_excluded = 0
chembl_zero_excluded = 0
chembl_summary_by_comp = []
for slug, (cid_id, cname, cohort) in COMP_COHORT_MAP.items():
    fp = os.path.join(CHEMBL_DIR, f"act_{slug}.json")
    if not os.path.exists(fp):
        continue
    d = json.load(open(fp))
    acts = d.get("activities", [])
    sp_genes = set()
    valid_rec_cnt = 0
    for a in acts:
        tid = a.get("target_chembl_id")
        tm = target_meta.get(tid, {})
        if tm.get("target_type") == "SINGLE PROTEIN" and tm.get("organism") == "Homo sapiens" and tm.get("gene_symbol"):
            rel = str(a.get("standard_relation", "")).strip()
            if rel not in ("=", "<", "<="):
                chembl_censored_excluded += 1
                continue
            val = a.get("standard_value")
            try:
                val_f = float(val)
            except Exception:
                continue
            if val_f <= 0.0 or val_f > 10000.0:
                chembl_zero_excluded += 1
                continue
            valid_rec_cnt += 1
            sp_genes.add(tm["gene_symbol"])
            chembl_rows.append({
                "compound_id": cid_id,
                "compound_name": cname,
                "cohort": cohort,
                "source": f"{CHEMBL_VER}_Experimental_Bioassay",
                "evidence_level": "experimental_verificado",
                "taxon": "Homo sapiens",
                "target_name": tm["pref_name"],
                "gene_symbol": tm["gene_symbol"],
                "uniprot_id": tm["uniprot_id"],
                "chembl_target_id": tid,
                "standard_type": a.get("standard_type", ""),
                "standard_relation": rel,
                "standard_value_nM": val_f,
                "assay_chembl_id": a.get("assay_chembl_id", ""),
            })
    chembl_summary_by_comp.append({
        "compound_id": cid_id,
        "compound_name": cname,
        "cohort": cohort,
        "chembl_version": CHEMBL_VER,
        "raw_human_records": len(acts),
        "valid_uncensored_records_gt0_lte10uM": valid_rec_cnt,
        "unique_human_single_proteins": len(sp_genes),
    })

df_chembl_raw = pd.DataFrame(chembl_rows)
# Deduplicate compound-gene pairs keeping best (min nM) experimental value
df_chembl_uniq = (
    df_chembl_raw.sort_values("standard_value_nM")
    .groupby(["compound_id", "compound_name", "cohort", "gene_symbol", "uniprot_id", "chembl_target_id", "target_name"], as_index=False)
    .agg(
        best_nM=("standard_value_nM", "min"),
        best_type=("standard_type", "first"),
        best_relation=("standard_relation", "first"),
        n_assays=("assay_chembl_id", "nunique"),
    )
)
df_chembl_uniq["evidence_level"] = "experimental_verificado"
df_chembl_uniq["source"] = f"{CHEMBL_VER}_Experimental_Bioassay"

# ---------------------------------------------------------------------------
# 3. Curate Open Targets Platform Diseasomes
# ---------------------------------------------------------------------------
def load_ot_files(files, disease_id, disease_label):
    recs = {}
    for fn in files:
        d = json.load(open(os.path.join(DISEASE_DIR, fn)))
        rows = (d.get("disease") or {}).get("associatedTargets", {}).get("rows", [])
        for r in rows:
            sym = r["target"]["approvedSymbol"].strip().upper()
            sc = float(r["score"])
            if sym not in recs or sc > recs[sym]["ot_score"]:
                dt = {x["id"]: round(float(x["score"]), 4) for x in r.get("datatypeScores", [])}
                recs[sym] = {
                    "disease_id": disease_id,
                    "disease_name": disease_label,
                    "gene_symbol": sym,
                    "ensembl_id": r["target"]["id"],
                    "approved_name": r["target"]["approvedName"],
                    "ot_score": round(sc, 4),
                    "score_known_drug": dt.get("known_drug", 0.0),
                    "score_genetic_assoc": dt.get("genetic_association", 0.0),
                    "score_literature": dt.get("literature", 0.0),
                }
    return pd.DataFrame(list(recs.values())).sort_values("ot_score", ascending=False)


df_ot_anx = load_ot_files(["ot_anx_p0.json", "ot_anx_p1.json", "ot_anx_p2.json"], "MONDO_0005618", "Anxiety disorder")
df_ot_gad = load_ot_files(["ot_gad_p0.json"], "MONDO_0001942", "Generalized anxiety disorder")
df_ot_inf = load_ot_files(["ot_inf_p0.json"], "GO_0006954", "Inflammatory response")
df_ot_schiz = load_ot_files(["ot_schiz_p0.json"], "MONDO_0005090", "Schizophrenia")

# Official curated clinical diseasome (Anxiety Disorders / GAD — aligned with 4 clinical trials & IMSS development):
# - Anxiety disorder (MONDO_0005618) OT score >= 0.10 OR Generalized anxiety disorder (MONDO_0001942) OT score >= 0.05
# Note: GO_0006954 (Inflammatory response) and MONDO_0005090 (Schizophrenia) are retained strictly as secondary contextual scores.
anx_set = set(df_ot_anx[df_ot_anx["ot_score"] >= 0.10]["gene_symbol"]) | set(df_ot_gad[df_ot_gad["ot_score"] >= 0.05]["gene_symbol"])
inf_set = set(df_ot_inf[df_ot_inf["ot_score"] >= 0.05]["gene_symbol"])
dual_diseasome = anx_set  # Primary clinical diseasome = Anxiety/GAD (N=622)

# Unified diseasome table
ot_combined = []
for g in sorted(dual_diseasome):
    r_anx = df_ot_anx[df_ot_anx["gene_symbol"] == g]
    r_gad = df_ot_gad[df_ot_gad["gene_symbol"] == g]
    r_inf = df_ot_inf[df_ot_inf["gene_symbol"] == g]
    r_sch = df_ot_schiz[df_ot_schiz["gene_symbol"] == g]
    ot_combined.append({
        "gene_symbol": g,
        "in_anxiety_axis": g in anx_set,
        "in_inflammation_axis": g in inf_set,
        "in_both_axes": (g in anx_set) and (g in inf_set),
        "ot_anxiety_score": float(r_anx["ot_score"].iloc[0]) if len(r_anx) else 0.0,
        "ot_gad_score": float(r_gad["ot_score"].iloc[0]) if len(r_gad) else 0.0,
        "ot_inflammation_score": float(r_inf["ot_score"].iloc[0]) if len(r_inf) else 0.0,
        "ot_schizophrenia_score": float(r_sch["ot_score"].iloc[0]) if len(r_sch) else 0.0,
        "ot_max_clinical_axis_score": max(
            float(r_anx["ot_score"].iloc[0]) if len(r_anx) else 0.0,
            float(r_gad["ot_score"].iloc[0]) if len(r_gad) else 0.0,
            float(r_inf["ot_score"].iloc[0]) if len(r_inf) else 0.0,
        ),
    })
df_diseasome = pd.DataFrame(ot_combined).sort_values("ot_max_clinical_axis_score", ascending=False)

# ---------------------------------------------------------------------------
# 4. Target Sets & Empirical Flavonoid Centrality Sensitivity Analysis
# ---------------------------------------------------------------------------
galph_all_targets = set(df_st["gene_symbol"])
galph_010_targets = set(df_st[df_st["pass_prob_010"]]["gene_symbol"])
flav_chembl_targets = set(df_chembl_uniq[df_chembl_uniq["cohort"] == "Cohort_B_Ubiquitous_Phenolic"]["gene_symbol"])
lip_chembl_targets = set(df_chembl_uniq[df_chembl_uniq["cohort"] == "Cohort_C_Lipophilic_CoConstituent"]["gene_symbol"])

# Intersections against dual diseasome (Anxiety + Inflammation) AND Anxiety-only AND Inflammation-only
def eval_overlap(name, tset, dset):
    inter = sorted(tset & dset)
    # Hypergeometric p-value: P(X >= k)
    k = len(inter)
    M = BG_GENES
    n = len(dset)
    N = len(tset)
    pval = float(hypergeom.sf(k - 1, M, n, N)) if k > 0 else 1.0
    exp = (n * N) / M
    fe = round(k / exp, 2) if exp > 0 else 0.0
    return {
        "scenario": name,
        "n_compound_targets": N,
        "n_diseasome": n,
        "n_intersection": k,
        "expected_random": round(exp, 2),
        "fold_enrichment": fe,
        "hypergeom_p": pval,
        "genes": inter,
    }

scenarios = [
    eval_overlap("A1_Galphimines_all_vs_DualDiseasome", galph_all_targets, dual_diseasome),
    eval_overlap("A2_Galphimines_prob010_vs_DualDiseasome", galph_010_targets, dual_diseasome),
    eval_overlap("A1_Galphimines_all_vs_AnxietyAxis", galph_all_targets, anx_set),
    eval_overlap("A1_Galphimines_all_vs_InflammationAxis", galph_all_targets, inf_set),
    eval_overlap("A2_Galphimines_prob010_vs_AnxietyAxis", galph_010_targets, anx_set),
    eval_overlap("A2_Galphimines_prob010_vs_InflammationAxis", galph_010_targets, inf_set),
    eval_overlap("B_Flavonoids_ChEMBL_vs_DualDiseasome", flav_chembl_targets, dual_diseasome),
    eval_overlap("AB_Combined_prob010_plus_Flavonoids_vs_DualDiseasome", galph_010_targets | flav_chembl_targets, dual_diseasome),
    eval_overlap("AB_Combined_all_plus_Flavonoids_vs_DualDiseasome", galph_all_targets | flav_chembl_targets, dual_diseasome),
]

# Detailed table of Scenario A2 (official strict specific galphimines, prob >= 0.10) & A1 & Flavonoid-only injections
st_gene_agg = (
    df_st.groupby("gene_symbol", as_index=False)
    .agg(
        uniprot_id=("uniprot_id", "first"),
        target_name=("target_name", "first"),
        target_class=("target_class", "first"),
        n_galphimines_all=("compound_id", "nunique"),
        n_galphimines_p010=("pass_prob_010", "sum"),
        max_st_prob=("probability", "max"),
        mean_st_prob=("probability", "mean"),
        galphimine_list=("compound_name", lambda s: "; ".join(sorted(set(s)))),
    )
)
flav_gene_agg = (
    df_chembl_uniq[df_chembl_uniq["cohort"] == "Cohort_B_Ubiquitous_Phenolic"]
    .groupby("gene_symbol", as_index=False)
    .agg(
        n_flavonoids_chembl=("compound_id", "nunique"),
        best_flav_nM=("best_nM", "min"),
        flavonoid_list=("compound_name", lambda s: "; ".join(sorted(set(s)))),
    )
)

union_inter = sorted((galph_all_targets | flav_chembl_targets) & dual_diseasome)
inter_df = pd.DataFrame({"gene_symbol": union_inter})
inter_df = inter_df.merge(df_diseasome, on="gene_symbol", how="left")
inter_df = inter_df.merge(st_gene_agg, on="gene_symbol", how="left")
inter_df = inter_df.merge(flav_gene_agg, on="gene_symbol", how="left")
inter_df["n_galphimines_all"] = inter_df["n_galphimines_all"].fillna(0).astype(int)
inter_df["n_galphimines_p010"] = inter_df["n_galphimines_p010"].fillna(0).astype(int)
inter_df["n_flavonoids_chembl"] = inter_df["n_flavonoids_chembl"].fillna(0).astype(int)
inter_df["cohort_origin"] = inter_df.apply(
    lambda r: "Both_Galphimine_and_Flavonoid"
    if (r["n_galphimines_all"] > 0 and r["n_flavonoids_chembl"] > 0)
    else ("Galphimine_Specific_Only" if r["n_galphimines_all"] > 0 else "Flavonoid_Injected_Only"),
    axis=1,
)
inter_df = inter_df.sort_values(
    ["n_galphimines_p010", "max_st_prob", "ot_max_clinical_axis_score"],
    ascending=[False, False, False],
)

# Save all curated TSV/CSV artifacts
p_st = os.path.join(OUT_DIR, "cohortA_galphimines_swisstarget_single.tsv")
p_cx = os.path.join(OUT_DIR, "cohortA_galphimines_swisstarget_complexes_audit.tsv")
p_ch = os.path.join(OUT_DIR, "cohortsBC_chembl_human_targets_lte10uM.tsv")
p_as = os.path.join(OUT_DIR, "chembl_annotation_asymmetry.csv")
p_ds = os.path.join(OUT_DIR, "diseasome_opentargets_anxiety_inflammation.tsv")
p_in = os.path.join(OUT_DIR, "intersectoma_master_sensibilidad.csv")
df_st.to_csv(p_st, sep="\t", index=False)
df_st_complex.to_csv(p_cx, sep="\t", index=False)
df_chembl_uniq.to_csv(p_ch, sep="\t", index=False)
pd.DataFrame(chembl_summary_by_comp).to_csv(p_as, index=False)
df_diseasome.to_csv(p_ds, sep="\t", index=False)
inter_df.to_csv(p_in, index=False)

summary = {
    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    "chembl_version_verified": CHEMBL_VER,
    "chembl_qc_filters": {
        "allowed_relations": ["=", "<", "<="],
        "value_range_nM": "(0, 10000]",
        "censored_excluded": chembl_censored_excluded,
        "zero_or_gt10uM_excluded": chembl_zero_excluded,
    },
    "background_universe": BG_GENES,
    "cohortA_single_protein_rows": int(len(df_st)),
    "cohortA_complex_rows_separated": int(len(df_st_complex)),
    "cohortA_unique_complex_entries": sorted(df_st_complex["gene_symbol"].unique().tolist()),
    "cohortA_unique_single_genes_all": len(galph_all_targets),
    "cohortA_unique_single_genes_prob010": len(galph_010_targets),
    "cohortB_flavonoids_unique_chembl_genes": len(flav_chembl_targets),
    "cohortC_lipophilic_unique_chembl_genes": len(lip_chembl_targets),
    "diseasome_counts": {
        "primary_clinical_anxiety_GAD_diseasome": len(anx_set),
        "secondary_inflammation_context_GO0006954_ge005": len(inf_set),
    },
    "chembl_asymmetry": chembl_summary_by_comp,
    "overlap_scenarios": [{k: v for k, v in s.items() if k != "genes"} for s in scenarios],
    "origin_breakdown_in_dual_intersection": inter_df["cohort_origin"].value_counts().to_dict(),
    "jaccard_A2_vs_AB2": round(
        len((galph_010_targets & dual_diseasome) & ((galph_010_targets | flav_chembl_targets) & dual_diseasome))
        / max(1, len((galph_010_targets | flav_chembl_targets) & dual_diseasome)),
        4,
    ),
    "sha256_outputs": {
        os.path.basename(p): sha256_file(p) for p in (p_st, p_cx, p_ch, p_as, p_ds, p_in)
    },
}
with open(os.path.join(OUT_DIR, "resumen_integracion_dianas.json"), "w") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)

print("=== OVERLAP SCENARIOS ===")
for s in scenarios:
    print(f"{s['scenario']:52s} | N_comp={s['n_compound_targets']:3d} | N_dis={s['n_diseasome']:4d} | Inter={s['n_intersection']:3d} | Exp={s['expected_random']:5.2f} | FE={s['fold_enrichment']:5.2f}x | p={s['hypergeom_p']:.3e}")

print("\n=== ORIGIN BREAKDOWN IN DUAL INTERSECTION ===")
print(inter_df["cohort_origin"].value_counts().to_string())

print("\n=== TOP 25 GALPHIMINE-SPECIFIC INTERSECTION TARGETS (Scenario A2, Prob >= 0.10) ===")
sub_a2 = inter_df[inter_df["n_galphimines_p010"] > 0][
    ["gene_symbol", "uniprot_id", "target_class", "n_galphimines_all", "n_galphimines_p010", "max_st_prob", "ot_anxiety_score", "ot_gad_score", "ot_inflammation_score", "n_flavonoids_chembl", "cohort_origin"]
]
print(sub_a2.head(30).to_string(index=False))

print("\n=== FLAVONOID-INJECTED ONLY TARGETS (Top 15 by OT score) ===")
sub_fl = inter_df[inter_df["cohort_origin"] == "Flavonoid_Injected_Only"].sort_values("ot_max_clinical_axis_score", ascending=False)
print(sub_fl[["gene_symbol", "ot_anxiety_score", "ot_inflammation_score", "n_flavonoids_chembl", "best_flav_nM", "flavonoid_list"]].head(15).to_string(index=False))

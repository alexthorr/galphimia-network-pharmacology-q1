#!/usr/bin/env python3
"""
Export verified Cytoscape.js interactive network payload (JSON) for Galphimia glauca:
- Supports live toggles in galphimia-network.html:
    1) Cohort mode: 'specific' (Scenario A2: Galphimines A-I -> 14 targets -> top pathways)
                    vs 'mixed' (Scenario AB: + Ubiquitous Flavonoids -> 23 targets -> Flavonoid Centrality shift)
    2) PPI filter: 'all' (STRING >= 0.400 all channels)
                   vs 'no_tm' (STRING >= 0.400 recalculated WITHOUT textmining)
                   vs 'physical' (STRING physical subnetwork >= 0.400)
"""

import json
import os
import pandas as pd

BASE = "/home/ibrahim/PROYECTOS/GALPHIMIA_PORTFOLIO_NP"
quim = pd.read_csv(os.path.join(BASE, "01_quimioteca", "quimioteca_galphimia_curada.csv"))
st = pd.read_csv(os.path.join(BASE, "02_dianas_diseasoma", "cohortA_galphimines_swisstarget_single.tsv"), sep="\t")
ch = pd.read_csv(os.path.join(BASE, "02_dianas_diseasoma", "cohortsBC_chembl_human_targets_lte10uM.tsv"), sep="\t")
inter = pd.read_csv(os.path.join(BASE, "02_dianas_diseasoma", "intersectoma_master_sensibilidad.csv"))
ppi_ab = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "ppi_edges_AB_curated.tsv"), sep="\t")
ppi_ab_phys = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "string_AB_phys_400.tsv"), sep="\t")
m_a2 = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "ppi_node_metrics_A2.csv"))
m_ab = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "ppi_node_metrics_AB.csv"))
ora_a2 = pd.read_csv(os.path.join(BASE, "03_ppi_enriquecimiento", "ora_gene_level_A2_curated.csv"))

# Physical edge pairs set (distinguishing all-channel physical vs no-TM physical)
phys_pairs = set()
for _, r in ppi_ab_phys.iterrows():
    a, b = str(r["preferredName_A"]).strip().upper(), str(r["preferredName_B"]).strip().upper()
    if a != b and float(r["score"]) >= 0.400:
        phys_pairs.add(tuple(sorted((a, b))))

# Pick top 6 clean, gene-level verified pathways (n_genes >= 2, FDR < 0.05, zero 1-gene artifacts)
TOP_PW_IDS = [
    "hsa04080",     # Neuroactive ligand-receptor interaction (6 genes, KEGG, FDR 1.2e-5)
    "hsa04020",     # Calcium signaling pathway (5 genes, KEGG, FDR 1.3e-5)
    "GO:0007610",   # Behavior (7 genes, GO BP, FDR 5.7e-5)
    "HSA-388396",   # GPCR downstream signalling (7 genes, Reactome, FDR 1.1e-4)
    "HSA-6785807",  # IL-4 and IL-13 signaling (3 genes, Reactome, FDR 0.0132)
    "HSA-4090294",  # SUMOylation of intracellular receptors (NR3C1, PGR, Reactome, FDR 0.0394)
]
pw_sel = ora_a2[ora_a2["term"].isin(TOP_PW_IDS)].copy()

nodes = []
edges = []

# 1. Compound nodes: Galphimines with >=1 target in A2 (A, B, C, D, E, F, H) + Flavonoids (Quercetin, Kaempferol, Gallic acid)
a2_genes = set(inter[inter["n_galphimines_p010"] > 0]["gene_symbol"])
ab_genes = set(inter["gene_symbol"])

st_a2 = st[(st["pass_prob_010"]) & (st["gene_symbol"].isin(a2_genes))].copy()
ch_ab = ch[(ch["cohort"] == "Cohort_B_Ubiquitous_Phenolic") & (ch["gene_symbol"].isin(ab_genes))].copy()

active_comp_ids = sorted(set(st_a2["compound_id"]) | set(ch_ab["compound_id"]))
for cid in active_comp_ids:
    qr = quim[quim["compound_id"] == cid].iloc[0]
    is_galph = qr["cohort"] == "Cohort_A_Specific_Triterpene"
    nodes.append({
        "data": {
            "id": cid,
            "label": qr["name"],
            "type": "compound_galphimine" if is_galph else "compound_flavonoid",
            "cohort": "specific" if is_galph else "flavonoid_injected",
            "pubchem_cid": str(qr["pubchem_cid"]),
            "mw": float(qr["MW"]),
            "clogp": float(qr["cLogP"]),
            "tpsa": float(qr["TPSA"]),
            "cns_mpo": float(qr["CNS_MPO"]),
            "pains": int(qr["PAINS_Count"]),
            "lipinski_viol": int(qr["Lipinski_Violations"]),
            "sar_note": str(qr["pharmacological_SAR_note"]),
        }
    })

# 2. Target nodes (all 23 in AB, tagged whether in specific A2 or flavonoid-injected)
a2_map = m_a2.set_index("gene_symbol").to_dict(orient="index")
ab_map = m_ab.set_index("gene_symbol").to_dict(orient="index")
for _, r in inter.iterrows():
    g = r["gene_symbol"]
    in_a2 = g in a2_genes
    orig = r["cohort_origin"]
    ma2 = a2_map.get(g, {})
    mab = ab_map.get(g, {})
    nodes.append({
        "data": {
            "id": g,
            "label": g,
            "type": "target_specific" if in_a2 else "target_flavonoid",
            "cohort": "specific" if in_a2 else "flavonoid_injected",
            "origin": orig,
            "uniprot": str(r["uniprot_id"]) if pd.notna(r["uniprot_id"]) else "",
            "target_class": str(r["target_class"]) if pd.notna(r["target_class"]) else "ChEMBL Experimental Target",
            "ot_anxiety": round(float(r["ot_anxiety_score"]), 3),
            "ot_gad": round(float(r["ot_gad_score"]), 3),
            "n_galph_p010": int(r["n_galphimines_p010"]),
            "max_st_prob": round(float(r["max_st_prob"]), 4) if pd.notna(r["max_st_prob"]) else 0.0,
            "deg_a2_all": int(ma2.get("degree", 0)),
            "deg_a2_notm": int(ma2.get("degree_noTM", 0)),
            "deg_a2_phys": int(ma2.get("degree_physical", 0)),
            "deg_ab_all": int(mab.get("degree", 0)),
            "deg_ab_notm": int(mab.get("degree_noTM", 0)),
            "is_docking_target": g == "NR3C1",
        }
    })

# 3. Pathway nodes (top 6 gene-level verified KEGG/Reactome/GO pathways from A2)
for _, r in pw_sel.iterrows():
    pid = r["term"]
    nodes.append({
        "data": {
            "id": pid,
            "label": f"{r['description']} ({r['category']})",
            "type": "pathway",
            "cohort": "specific",
            "fdr": f"{float(r['fdr']):.2e}",
            "fe": float(r["fold_enrichment"]),
            "genes": str(r["inputGenes"]).replace(",", "; "),
        }
    })

# 4. Compound -> Target edges
for _, r in st_a2.iterrows():
    edges.append({
        "data": {
            "id": f"ct_{r['compound_id']}_{r['gene_symbol']}",
            "source": r["compound_id"],
            "target": r["gene_symbol"],
            "etype": "ct_pred_galphimine",
            "cohort": "specific",
            "score": round(float(r["probability"]), 4),
            "evidence": "prediccion_in_silico (SwissTargetPrediction)",
        }
    })

for _, r in ch_ab.iterrows():
    edges.append({
        "data": {
            "id": f"ct_{r['compound_id']}_{r['gene_symbol']}",
            "source": r["compound_id"],
            "target": r["gene_symbol"],
            "etype": "ct_exp_flavonoid",
            "cohort": "flavonoid_injected",
            "score": round(float(r["best_nM"]), 1),
            "evidence": f"experimental_verificado (ChEMBL {r['best_type']}={r['best_nM']:.0f} nM)",
        }
    })

# 5. PPI edges (annotated with score, score_no_tm, is_physical, cohort)
for _, r in ppi_ab.iterrows():
    a, b = r["nodeA"], r["nodeB"]
    in_a2_edge = (a in a2_genes) and (b in a2_genes)
    pair = tuple(sorted((a, b)))
    edges.append({
        "data": {
            "id": f"ppi_{a}_{b}",
            "source": a,
            "target": b,
            "etype": "ppi",
            "cohort": "specific" if in_a2_edge else "flavonoid_injected",
            "score": round(float(r["score"]), 3),
            "score_no_tm": round(float(r["score_no_tm"]), 3),
            "survives_no_tm": float(r["score_no_tm"]) >= 0.400,
            "is_physical": pair in phys_pairs,
            "tm_exclusive": bool(r["tm_exclusive"]),
        }
    })

# 6. Target -> Pathway edges
for _, r in pw_sel.iterrows():
    pid = r["term"]
    for g in [x.strip() for x in str(r["inputGenes"]).split(",") if x.strip()]:
        if g in ab_genes:
            edges.append({
                "data": {
                    "id": f"tp_{g}_{pid}",
                    "source": g,
                    "target": pid,
                    "etype": "target_pathway",
                    "cohort": "specific",
                    "evidence": f"{r['category']} gene-level ORA (FDR={float(r['fdr']):.2e})",
                }
            })

payload = {"nodes": nodes, "edges": edges}
out_path = os.path.join(BASE, "03_ppi_enriquecimiento", "cytoscape_galphimia_network.json")
with open(out_path, "w") as f:
    json.dump(payload, f, indent=2, ensure_ascii=False)
print(f"Wrote Cytoscape.js JSON: {len(nodes)} nodes, {len(edges)} edges -> {out_path}")

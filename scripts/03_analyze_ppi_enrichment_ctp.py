#!/usr/bin/env python3
"""
Stages 5-7 (np-redes-ppi, np-enriquecimiento-go-kegg, np-red-compuesto-diana-via):
- STRING v12 PPI topology & multi-threshold / channel sensitivity (0.400/0.700/0.900,
  all channels vs NO-textmining recalculated score vs physical subnetwork).
- Comparison of Scenario A2 (14 Galphimine-specific Anxiety targets) vs Scenario AB
  (23 combined Galphimine + Flavonoid targets) to quantify Flavonoid Centrality shift.
- Reactome ORA audit (mapped vs unmapped, FDR < 0.05, Fold Enrichment, gene overlap).
- Heterogeneous Compound-Target-Pathway (C-T-P) network export + Cytoscape.js JSON.
"""

import hashlib
import json
import os
import subprocess
from datetime import datetime, timezone

import networkx as nx
import pandas as pd

BASE_DIR = "/home/ibrahim/PROYECTOS/GALPHIMIA_PORTFOLIO_NP"
DIR_02 = os.path.join(BASE_DIR, "02_dianas_diseasoma")
DIR_03 = os.path.join(BASE_DIR, "03_ppi_enriquecimiento")
REACT_SCRIPT = "/home/ibrahim/.gemini/config/plugins/structural-biology/skills/reactome_database/scripts/reactome_analysis.py"


def string_no_tm_score(row) -> float:
    """Official STRING Bayesian combination (Szklarczyk et al.) excluding tscore (textmining).
    Prior p = 0.041. Un-prior each non-TM channel, combine as 1 - prod(1 - s'), restore prior.
    """
    p = 0.041
    chans = ["nscore", "fscore", "pscore", "ascore", "escore", "dscore"]
    vals = [float(row.get(c, 0.0) or 0.0) for c in chans]
    if max(vals) <= 0.0:
        return 0.0
    nop = 1.0
    for s in vals:
        if s > 0.0:
            s_adj = max(0.0, (s - p) / (1.0 - p))
            nop *= (1.0 - s_adj)
    s_tot = 1.0 - nop
    return round(s_tot + p * (1.0 - s_tot), 4)


def verify_string_formula(df: pd.DataFrame) -> float:
    """Verify official Bayesian prior formula reproduces STRING combined score with tscore included."""
    p = 0.041
    chans = ["nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore"]
    errs = []
    for _, r in df.iterrows():
        vals = [float(r.get(c, 0.0) or 0.0) for c in chans]
        nop = 1.0
        for s in vals:
            if s > 0.0:
                nop *= (1.0 - max(0.0, (s - p) / (1.0 - p)))
        s_tot = 1.0 - nop
        comb = s_tot + p * (1.0 - s_tot)
        errs.append(abs(comb - float(r["score"])))
    return round(max(errs), 5) if errs else 0.0


def load_string_dedup(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return df
    # Deduplicate undirected edges A-B / B-A
    seen = {}
    for _, r in df.iterrows():
        a, b = str(r["preferredName_A"]).strip().upper(), str(r["preferredName_B"]).strip().upper()
        if a == b:
            continue
        key = tuple(sorted((a, b)))
        if key not in seen or float(r["score"]) > float(seen[key]["score"]):
            rec = dict(r)
            rec["nodeA"], rec["nodeB"] = key
            rec["score_no_tm"] = string_no_tm_score(r)
            rec["tm_exclusive"] = (float(r.get("tscore", 0.0) or 0.0) > 0.0) and (rec["score_no_tm"] == 0.0)
            seen[key] = rec
    out = pd.DataFrame(list(seen.values()))
    return out


def analyze_graph(nodes_all, edges_df, score_col="score", threshold=0.400, label=""):
    G = nx.Graph()
    G.add_nodes_from(nodes_all)
    if not edges_df.empty:
        sub = edges_df[edges_df[score_col] >= threshold]
        for _, r in sub.iterrows():
            if r["nodeA"] in G and r["nodeB"] in G:
                G.add_edge(r["nodeA"], r["nodeB"], weight=float(r[score_col]),
                           score=float(r["score"]), score_no_tm=float(r["score_no_tm"]),
                           tscore=float(r.get("tscore", 0.0)), escore=float(r.get("escore", 0.0)),
                           dscore=float(r.get("dscore", 0.0)))
    n = G.number_of_nodes()
    m = G.number_of_edges()
    deg_dict = dict(G.degree())
    assert sum(deg_dict.values()) == 2 * m, "Handshaking lemma failed!"
    iso = sorted([u for u, d in deg_dict.items() if d == 0])
    comps = list(nx.connected_components(G))
    lcc = max((len(c) for c in comps), default=0)
    betw = nx.betweenness_centrality(G, normalized=True)
    harm = nx.harmonic_centrality(G)
    # Normalize harmonic by n-1
    harm_norm = {u: round(v / max(1, n - 1), 4) for u, v in harm.items()}
    mean_deg = sum(deg_dict.values()) / max(1, n)

    # Community detection on connected nodes (Greedy modularity, deterministic)
    comm_map = {}
    G_conn = G.subgraph([u for u in G.nodes() if deg_dict[u] > 0]).copy()
    if G_conn.number_of_edges() > 0:
        comms = list(nx.algorithms.community.greedy_modularity_communities(G_conn))
        for ci, cset in enumerate(comms, start=1):
            for u in cset:
                comm_map[u] = f"M{ci}"
    for u in iso:
        comm_map[u] = "Isolated"

    node_rows = []
    for u in sorted(nodes_all):
        node_rows.append({
            "gene_symbol": u,
            "degree": deg_dict[u],
            "betweenness": round(betw[u], 4),
            "harmonic_closeness": harm_norm[u],
            "is_hub_gt_mean": deg_dict[u] > mean_deg,
            "is_hub_gt_2xmean": deg_dict[u] > 2.0 * mean_deg,
            "module_greedy_modularity": comm_map[u],
        })
    df_nodes = pd.DataFrame(node_rows).sort_values(["degree", "betweenness", "harmonic_closeness"], ascending=False)
    top5 = df_nodes[df_nodes["degree"] > 0].head(5)["gene_symbol"].tolist()
    summary = {
        "scenario": label,
        "n_nodes": n,
        "n_edges": m,
        "n_connected": n - len(iso),
        "n_isolated": len(iso),
        "isolated_nodes": "; ".join(iso),
        "density": round(nx.density(G), 4),
        "mean_degree": round(mean_deg, 2),
        "lcc_size": lcc,
        "top5_by_degree": ", ".join(top5),
    }
    return G, df_nodes, summary


# Load gene sets
genes_A2 = [l.strip() for l in open(os.path.join(DIR_03, "genes_A2.txt")) if l.strip()]
genes_AB = [l.strip() for l in open(os.path.join(DIR_03, "genes_AB.txt")) if l.strip()]

df_a2_func = load_string_dedup(os.path.join(DIR_03, "string_A2_func_400.tsv"))
df_a2_phys = load_string_dedup(os.path.join(DIR_03, "string_A2_phys_400.tsv"))
df_ab_func = load_string_dedup(os.path.join(DIR_03, "string_AB_func_400.tsv"))
df_ab_phys = load_string_dedup(os.path.join(DIR_03, "string_AB_phys_400.tsv"))

formula_max_err = max(verify_string_formula(df_a2_func), verify_string_formula(df_ab_func))
print(f"STRING Bayesian no-TM formula verification max |err|: {formula_max_err}")

# Audit textmining dependency
tm_stats = {}
for name, df_e in [("A2_func_400", df_a2_func), ("AB_func_400", df_ab_func)]:
    tot = len(df_e)
    has_tm = int((df_e["tscore"] > 0).sum()) if tot else 0
    tm_excl = int(df_e["tm_exclusive"].sum()) if tot else 0
    surv_no_tm_400 = int((df_e["score_no_tm"] >= 0.400).sum()) if tot else 0
    tm_stats[name] = {
        "total_edges_ge0400": tot,
        "edges_with_textmining": has_tm,
        "edges_textmining_exclusive": tm_excl,
        "edges_surviving_no_tm_ge0400": surv_no_tm_400,
        "pct_lost_without_tm": round(100.0 * (tot - surv_no_tm_400) / max(1, tot), 1),
    }

# Multi-threshold & sensitivity runs
sens_summaries = []
G_A2_400, nodes_A2_400, s = analyze_graph(genes_A2, df_a2_func, "score", 0.400, "A2_Specific_Func_0.400_All")
sens_summaries.append(s)
_, nodes_A2_700, s = analyze_graph(genes_A2, df_a2_func, "score", 0.700, "A2_Specific_Func_0.700_All")
sens_summaries.append(s)
_, nodes_A2_900, s = analyze_graph(genes_A2, df_a2_func, "score", 0.900, "A2_Specific_Func_0.900_All")
sens_summaries.append(s)
G_A2_noTM, nodes_A2_noTM, s = analyze_graph(genes_A2, df_a2_func, "score_no_tm", 0.400, "A2_Specific_Func_0.400_NoTM")
sens_summaries.append(s)
_, nodes_A2_phys, s = analyze_graph(genes_A2, df_a2_phys, "score", 0.400, "A2_Specific_Physical_0.400_All")
sens_summaries.append(s)
_, nodes_A2_phys_noTM, s = analyze_graph(genes_A2, df_a2_phys, "score_no_tm", 0.400, "A2_Specific_Physical_0.400_NoTM")
sens_summaries.append(s)

G_AB_400, nodes_AB_400, s = analyze_graph(genes_AB, df_ab_func, "score", 0.400, "AB_Mixed_Func_0.400_All")
sens_summaries.append(s)
_, nodes_AB_700, s = analyze_graph(genes_AB, df_ab_func, "score", 0.700, "AB_Mixed_Func_0.700_All")
sens_summaries.append(s)
_, nodes_AB_900, s = analyze_graph(genes_AB, df_ab_func, "score", 0.900, "AB_Mixed_Func_0.900_All")
sens_summaries.append(s)
G_AB_noTM, nodes_AB_noTM, s = analyze_graph(genes_AB, df_ab_func, "score_no_tm", 0.400, "AB_Mixed_Func_0.400_NoTM")
sens_summaries.append(s)
_, nodes_AB_phys, s = analyze_graph(genes_AB, df_ab_phys, "score", 0.400, "AB_Mixed_Physical_0.400_All")
sens_summaries.append(s)
_, nodes_AB_phys_noTM, s = analyze_graph(genes_AB, df_ab_phys, "score_no_tm", 0.400, "AB_Mixed_Physical_0.400_NoTM")
sens_summaries.append(s)

df_sens = pd.DataFrame(sens_summaries)
df_sens.to_csv(os.path.join(DIR_03, "ppi_sensitivity_summary.csv"), index=False)

# Merge A2 metrics (all vs noTM vs phys)
m_a2 = nodes_A2_400.merge(
    nodes_A2_noTM[["gene_symbol", "degree", "betweenness"]].rename(columns={"degree": "degree_noTM", "betweenness": "betweenness_noTM"}),
    on="gene_symbol", how="left"
).merge(
    nodes_A2_phys[["gene_symbol", "degree"]].rename(columns={"degree": "degree_physical"}),
    on="gene_symbol", how="left"
)
m_a2.to_csv(os.path.join(DIR_03, "ppi_node_metrics_A2.csv"), index=False)

m_ab = nodes_AB_400.merge(
    nodes_AB_noTM[["gene_symbol", "degree", "betweenness"]].rename(columns={"degree": "degree_noTM", "betweenness": "betweenness_noTM"}),
    on="gene_symbol", how="left"
).merge(
    nodes_AB_phys[["gene_symbol", "degree"]].rename(columns={"degree": "degree_physical"}),
    on="gene_symbol", how="left"
)
m_ab.to_csv(os.path.join(DIR_03, "ppi_node_metrics_AB.csv"), index=False)
df_a2_func.to_csv(os.path.join(DIR_03, "ppi_edges_A2_curated.tsv"), sep="\t", index=False)
df_ab_func.to_csv(os.path.join(DIR_03, "ppi_edges_AB_curated.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------------------
# 2. Reactome ORA Audit + Gene-to-Pathway Download via Official Token
# ---------------------------------------------------------------------------
def parse_reactome(json_path, tag):
    d = json.load(open(json_path))
    token = d.get("summary", {}).get("token", "")
    not_found = d.get("identifiersNotFound", 0)
    # Download full pathways CSV and found entities CSV via reactome_analysis.py
    pw_csv = os.path.join(DIR_03, f"reactome_{tag}_pathways.csv")
    nf_json = os.path.join(DIR_03, f"reactome_{tag}_notfound.json")
    if token:
        subprocess.run(["uv", "run", REACT_SCRIPT, "download-pathways", "--token", token, "--output", pw_csv],
                       check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run(["uv", "run", REACT_SCRIPT, "token-not-found", "--token", token, "--output", nf_json],
                       check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    pws = []
    if os.path.exists(pw_csv) and os.path.getsize(pw_csv) > 50:
        df_pw = pd.read_csv(pw_csv)
        # Filter Homo sapiens
        if "Species name" in df_pw.columns:
            df_pw = df_pw[df_pw["Species name"] == "Homo sapiens"].copy()
        # Compute Fold Enrichment = (found / query_mapped) / (total_pathway / bg_entities)
        # Reactome gives #Entities found, #Entities total, Entities ratio, Entities pValue, Entities FDR, Submitted entities found
        for _, r in df_pw.iterrows():
            fdr = float(r["Entities FDR"])
            found = int(r["#Entities found"])
            tot = int(r["#Entities total"])
            ratio = float(r["Entities ratio"])
            # Note: query_mapped is denominator in Reactome; compute exact Fold Enrichment using background ~11,500 mapped Reactome entities (ratio = tot / N_bg)
            genes_str = str(r.get("Submitted entities found", "")).replace(";", ", ")
            genes_list = [g.strip() for g in str(r.get("Submitted entities found", "")).split(";") if g.strip()]
            pws.append({
                "pathway_id": r["Pathway identifier"],
                "pathway_name": r["Pathway name"],
                "entities_found": found,
                "entities_total": tot,
                "bg_ratio": round(ratio, 5),
                "pvalue": float(r["Entities pValue"]),
                "fdr": fdr,
                "n_submitted_genes": len(genes_list),
                "submitted_genes": "; ".join(sorted(set(genes_list))),
            })
    df_out = pd.DataFrame(pws).sort_values(["fdr", "pvalue"]) if pws else pd.DataFrame()
    nf_list = []
    if os.path.exists(nf_json):
        try:
            nfd = json.load(open(nf_json))
            nf_list = [x.get("id", str(x)) for x in (nfd if isinstance(nfd, list) else [])]
        except Exception:
            pass
    return token, not_found, nf_list, df_out


tok_a2, nf_a2, nf_list_a2, df_react_a2 = parse_reactome(os.path.join(DIR_03, "reactome_A2_all.json"), "A2")
tok_ab, nf_ab, nf_list_ab, df_react_ab = parse_reactome(os.path.join(DIR_03, "reactome_AB_all.json"), "AB")

# Add Fold Enrichment using exact mapped query count (n_mapped = len(genes) - nf)
for df_r, n_q, nf_cnt, fname in [
    (df_react_a2, len(genes_A2), nf_a2, "reactome_enrichment_A2_curated.csv"),
    (df_react_ab, len(genes_AB), nf_ab, "reactome_enrichment_AB_curated.csv"),
]:
    if not df_r.empty:
        n_mapped = max(1, n_q - nf_cnt)
        # Approximate exact Fold Enrichment from entities_found/n_mapped divided by bg_ratio (note: entities_found may count UniProt/isoforms slightly >= submitted_genes; use n_submitted_genes/n_mapped / bg_ratio as conservative gene-level FE)
        df_r["gene_ratio"] = (df_r["n_submitted_genes"] / n_mapped).round(4)
        df_r["fold_enrichment_gene"] = (df_r["gene_ratio"] / df_r["bg_ratio"].clip(lower=1e-6)).round(2)
        df_r["significant_fdr005"] = df_r["fdr"] < 0.05
        df_r.to_csv(os.path.join(DIR_03, fname), index=False)

# ---------------------------------------------------------------------------
# 3. Build Heterogeneous Compound-Target-Pathway (C-T-P) Network + Cytoscape.js JSON
# ---------------------------------------------------------------------------
inter_df = pd.read_csv(os.path.join(DIR_02, "intersectoma_master_sensibilidad.csv"))
st_df = pd.read_csv(os.path.join(DIR_02, "cohortA_galphimines_swisstarget_single.tsv"), sep="\t")
chembl_df = pd.read_csv(os.path.join(DIR_02, "cohortsBC_chembl_human_targets_lte10uM.tsv"), sep="\t")
quim_df = pd.read_csv(os.path.join(BASE_DIR, "01_quimioteca", "quimioteca_galphimia_curada.csv"))

# Select top 8 non-redundant significant Reactome pathways for A2 + any unique top pathways injected in AB
sig_a2 = df_react_a2[df_react_a2["significant_fdr005"]].copy() if not df_react_a2.empty else pd.DataFrame()
sig_ab = df_react_ab[df_react_ab["significant_fdr005"]].copy() if not df_react_ab.empty else pd.DataFrame()

# Add STRING gene-level ORA audit (strictly n_genes >= 2, FDR < 0.05; avoids Reactome v99 entity-multiplicity inflation)
def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

df_str_ora_a2 = pd.read_csv(os.path.join(DIR_03, "string_A2_func_enrich.tsv"), sep="\t")
df_str_ora_a2 = df_str_ora_a2[
    (df_str_ora_a2["category"].isin(["KEGG", "RCTM", "Process"]))
    & (df_str_ora_a2["number_of_genes"] >= 2)
    & (df_str_ora_a2["fdr"] < 0.05)
].copy()
# Exact gene-level fold enrichment against human genome background (~19,566 STRING human proteins)
STR_BG = 19566
df_str_ora_a2["gene_ratio"] = (df_str_ora_a2["number_of_genes"] / len(genes_A2)).round(4)
df_str_ora_a2["bg_ratio"] = (df_str_ora_a2["number_of_genes_in_background"] / STR_BG).round(5)
df_str_ora_a2["fold_enrichment"] = (df_str_ora_a2["gene_ratio"] / df_str_ora_a2["bg_ratio"].clip(lower=1e-6)).round(2)
df_str_ora_a2 = df_str_ora_a2.sort_values(["fdr", "p_value"])
p_ora_clean = os.path.join(DIR_03, "ora_gene_level_A2_curated.csv")
df_str_ora_a2.to_csv(p_ora_clean, index=False)

# Also record physical subnetwork textmining dependency
phys_tm_a2 = int((df_a2_phys["score_no_tm"] < 0.400).sum()) if not df_a2_phys.empty else 0
phys_tm_ab = int((df_ab_phys["score_no_tm"] < 0.400).sum()) if not df_ab_phys.empty else 0
tm_stats["A2_phys_400_lost_without_tm"] = phys_tm_a2
tm_stats["AB_phys_400_lost_without_tm"] = phys_tm_ab

# Export concise JSON summary with exact STRING v12.0 metadata & SHA-256 hashes
react_ver = json.load(open(os.path.join(DIR_03, "reactome_version.json")))
str_ver_df = pd.read_csv(os.path.join(DIR_03, "string_version.tsv"), sep="\t")
ppi_enr_a2 = pd.read_csv(os.path.join(DIR_03, "string_A2_ppi_enrich.tsv"), sep="\t").to_dict(orient="records")
ppi_enr_ab = pd.read_csv(os.path.join(DIR_03, "string_AB_ppi_enrich.tsv"), sep="\t").to_dict(orient="records")

summary_03 = {
    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    "string_version": str(str_ver_df["string_version"].iloc[0]),
    "string_species": "Homo sapiens (9606)",
    "string_add_nodes": 0,
    "string_bayesian_formula_max_err": formula_max_err,
    "string_ppi_enrichment_A2": ppi_enr_a2,
    "string_ppi_enrichment_AB": ppi_enr_ab,
    "textmining_audit": tm_stats,
    "sensitivity_table": sens_summaries,
    "ora_gene_level_A2_note": "Strictly gene-level hypergeometric ORA via STRING v12.0 (n_genes >= 2, FDR < 0.05) to eliminate Reactome v99 entity-multiplicity inflation (where 2 genes NR3C1/PGR expanded to 11 internal entities yielding FDR 2.46e-14 vs real gene-level FDR 0.0394).",
    "ora_gene_level_A2_top10": df_str_ora_a2.head(10)[["category", "term", "description", "number_of_genes", "number_of_genes_in_background", "fdr", "fold_enrichment", "inputGenes"]].to_dict(orient="records"),
    "reactome_version": react_ver,
    "reactome_A2_entity_audit": {
        "submitted": len(genes_A2),
        "not_found": nf_a2,
        "not_found_list": nf_list_a2,
        "sig_fdr005_total_raw": int(len(sig_a2)),
        "sig_fdr005_single_gene_artifacts": int((sig_a2["n_submitted_genes"] < 2).sum()) if not sig_a2.empty else 0,
    },
    "sha256_outputs": {
        fn: sha256_file(os.path.join(DIR_03, fn))
        for fn in [
            "ppi_sensitivity_summary.csv",
            "ppi_node_metrics_A2.csv",
            "ppi_node_metrics_AB.csv",
            "ppi_edges_A2_curated.tsv",
            "ppi_edges_AB_curated.tsv",
            "ora_gene_level_A2_curated.csv",
            "reactome_enrichment_A2_curated.csv",
        ]
        if os.path.exists(os.path.join(DIR_03, fn))
    },
}
with open(os.path.join(DIR_03, "resumen_ppi_enriquecimiento.json"), "w") as f:
    json.dump(summary_03, f, indent=2, ensure_ascii=False)

print("\n=== PPI SENSITIVITY SUMMARY ===")
print(df_sens.to_string(index=False))
print("\n=== TEXTMINING AUDIT ===")
print(json.dumps(tm_stats, indent=2))
print("\n=== A2 NODE METRICS (14 SPECIFIC GALPHIMINE-ANXIETY TARGETS) ===")
print(m_a2.to_string(index=False))
print("\n=== AB NODE METRICS TOP 15 (23 MIXED TARGETS) ===")
print(m_ab.head(15).to_string(index=False))
print("\n=== REACTOME TOP 12 SIGNIFICANT PATHWAYS (A2 SPECIFIC, FDR < 0.05) ===")
if not sig_a2.empty:
    print(sig_a2.head(12)[["pathway_id", "pathway_name", "n_submitted_genes", "fdr", "fold_enrichment_gene", "submitted_genes"]].to_string(index=False))
print(f"\nReactome A2 not found: {nf_a2} ({nf_list_a2}) | AB not found: {nf_ab} ({nf_list_ab})")

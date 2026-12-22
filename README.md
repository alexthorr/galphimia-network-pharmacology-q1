# *Galphimia glauca* Cav. — Q1-Rigor Network Pharmacology, Anti-Bias Audit & Validated Structural Falsification (`NR3C1`, `PDB 7PRX`)

**Author:** PhD Alejandro Hernández Herrera (Cheminformatics & Structural Bioinformatics)  
**Interactive Live Case Study:** [https://alexthorr.github.io/galphimia-network.html](https://alexthorr.github.io/galphimia-network.html)  
**Audit Standard:** Li (*WJTCM* 2021) 3×3 Framework · Szklarczyk (*NAR* 2023) · Capuzzi (*JCIM* 2017) · Panossian (*Pharmaceuticals* 2025) · AutoDock Vina 1.2.7 + Meeko 0.8.0 + ProLIF 2.2.3

---

## Why This Benchmark Exists

Generic network pharmacology papers frequently suffer desk-rejection in Q1/Q2 journals due to uncritical flavonoid dominance (*Flavonoid Centrality*), dogmatic Lipinski/OB/DL cutoffs that discard bioactive natural products, `textmining`-inflated STRING graphs, entity-multiplicity ORA artifacts, and overclaimed rigid-docking scores.

Using **Mexican medicinal shrub *Galphimia glauca* Cav.** (anxiolytic & anti-inflammatory clinical/preclinical benchmark with 4 prior RCTs and open-access SwissTargetPrediction tables from Cambero Acosta & de Anda-Jáuregui, *PLoS ONE* 2025, `PMC12212526`), this reproducible computational repository demonstrates **how an auditable Q1 workflow exposes and mitigates every single bias — including honest biophysical falsification**.

```mermaid
flowchart LR
    S1["Stage 1: Curated Library<br/>34 records · 24 PubChem+RDKit<br/>Cohorts A / B / C"] --> S2["Stages 2-4: Targets & Diseasome<br/>ChEMBL 37 Asymmetry + Open Targets<br/>Anxiety/GAD (N=622)"]
    S2 --> S3["Stages 5-7: STRING v12.0 & ORA<br/>0.4/0.7/0.9 · No-TM · Physical<br/>Gene-Level ORA (n>=2)"]
    S3 --> S4["Stage 8: NR3C1 (PDB 7PRX)<br/>Vina 1.2.7 (Redock 0.209 A)<br/>ProLIF 2.2.3 Dual Ranking"]
    S4 --> S5["Stage 9: Adversarial Q1 Audit<br/>7-Dim Scorecard · 24/24 Citations<br/>SHA-256 Provenance"]
```

---

## Key Verified Findings (100 % Local Reproducible Data)

| Analytical Layer | Verified Quantitative Result | Scientific / Q1 Methodological Insight |
| :--- | :--- | :--- |
| **1. Chemical Library (`01_quimioteca`)** | `34` curated records (`24` verified PubChem+RDKit + `10` unindexed analogues flagged without hallucination); `9/9` Galphimines A–I have **`0` PAINS alerts** (`MW 516.7–574.7 Da`, 1 Ro5 violation) vs. **`4/6` PAINS** in ubiquitous Cohort B phenolics. | Strict `MW ≤ 500 + CNS MPO ≥ 4.0` filters retain `4` phenolics (`3` PAINS) and eliminate `9/9` active galphimines. C-6 deoxygenation from **Galphimine A (`C-6 OH`) → Galphimine B (`C-6 H`)** drops `TPSA` by `-20.23 Å²` and raises `cLogP` by `+1.03`, explaining CNS penetration vs. topical TPA SAR. |
| **2. Annotation Asymmetry (`ChEMBL_37`)** | `5/5` indexed Galphimines = **`0` uncensored human single-protein bioassays ≤ 10 µM** vs. **Quercetin (`85`)**, **Kaempferol (`33`)**, **Gallic acid (`15`)**. | Explains why ligand-similarity predictions for rare Mexican triterpenes hit a low ceiling (`max Prob = 0.1422`) and why mixing ubiquitous flavonoids distorts network topology. |
| **3. Intersection & *Flavonoid Centrality*** | **Scenario A2** (Specific Galphimines `Prob ≥ 0.10` ∩ Open Targets Anxiety/GAD `N = 622`): **`14` targets (`FE = 2.73×`, `p = 6.63 × 10⁻⁴`)** led by `PRKCA`, `NR3C1`, `OPRK1`, `OPRD1`, `PGR`, `PTGS2`. Adding Cohort B (**AB**) injects **`8` flavonoid-only targets (`34.8 %`, Jaccard `0.609`)**. | **`PIK3R1`** (injected solely by Quercetin) hijacks **#1 hub rank** at STRING `0.700`, `0.900`, and `No-TM` once ubiquitous flavonoids are mixed in. |
| **4. STRING v12.0 & Gene-Level ORA** | Removing `textmining` deletes **`78.3 %`** of functional edges in A2 (`23 → 5`) and **`83.6 %`** in AB (`55 → 9`); even `3/7` edges in STRING's physical subnetwork are `textmining`-exclusive (`7 → 4`). Clean gene-level ORA (`n ≥ 2`): **`hsa04080` Neuroactive ligand-receptor (`FDR = 1.2 × 10⁻⁵`, includes `NR3C1`)**, **`GO:0007610` Behavior (`7` genes, `FDR = 5.7 × 10⁻⁵`)**. | Exposes Reactome v99 entity-multiplicity inflation (`2` genes `NR3C1/PGR` expanded to `11` entities inflating `FDR` from `0.0394` to `2.46 × 10⁻¹⁴`, plus `26/47` single-gene pathways). |
| **5. Validated Structural Audit (`NR3C1`, `PDB 7PRX`)** | Wild-type GR LBD (`2.20 Å`, `0` mutations vs. `7` in `4P6W`): Native `82H` redocked at **`pose 1 RMSD = 0.209 Å` (`-14.554 kcal/mol`)**; ProLIF negative control (`+1000 Å`) = **`0` contacts**. Yet **`9/9` Galphimines scored positive/repulsive (`+0.761` to `+6.109 kcal/mol`)** with a `+5.0 kcal/mol` C-6 steric cliff (`G-B +0.76` vs `G-E +5.72 / G-A +5.88`). | **Honest biophysical falsification:** refutes rigid orthosteric binding of bulky 3D galphimines in the closed `7PRX` agonist pocket and demonstrates Vina vs. ProLIF rank reversal (**Quercetin** Vina #1 `-9.44` → ProLIF #3 with `3` buried unsatisfied polar atoms; **Gallic acid** Vina #3 `-6.58` → **ProLIF #1** with `0` unsatisfied polar atoms). |

---

## Repository Structure

```text
├── scripts/
│   ├── 01_curate_quimioteca.py             # Stage 1: PubChem + RDKit descriptors, CNS MPO, BOILED-Egg, PAINS
│   ├── 02_integrate_targets_diseasome.py   # Stages 2-4: ChEMBL 37 QC, Open Targets Anxiety/GAD, FHC sensitivity
│   ├── 03_analyze_ppi_enrichment_ctp.py    # Stages 5-6: STRING v12.0 Bayesian No-TM, physical audit, gene-level ORA
│   ├── 03b_export_cytoscape_json.py        # Stage 7: Heterogeneous C-T-P export for Cytoscape.js
│   ├── 06a_generate_fig1_fig2.py           # Bilingual 300-DPI Figures 1 & 2 (PNG + SVG)
│   └── 06b_generate_fig3_docking_prolif.py # Bilingual 300-DPI Figure 3 + verified 3Dmol.js PDB complexes
├── data_curated/                           # Machine-readable CSV/TSV/JSON tables (Stages 1-7)
├── docking_prolif/                         # NR3C1 (7PRX) docking profile, ProLIF 2.2.3 rankings, controls & PDBs
├── figures/                                # 300-DPI PNG/SVG figures (ES & EN) + ACS-1996 2D structure grid
├── audit/                                  # Independent 7-dim Q1 audit report & post-remediation closure log
├── requirements.txt
└── SHA256SUMS.txt
```

## Epistemic & Ethical Statement

All computational outputs in this repository represent **falsifiable mechanistic hypotheses or structural falsification controls**, never proof of biochemical binding, clinical efficacy, or pharmacological synergy. Every citation (`24/24`) was verified via CrossRef/OpenAlex (`citation-checker`), and all artifacts carry cryptographic SHA-256 provenance.

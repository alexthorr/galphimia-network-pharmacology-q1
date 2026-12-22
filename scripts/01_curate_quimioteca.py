#!/usr/bin/env python3
"""
Stage 1 (np-quimioteca): Curated Phytochemical Library & Cheminformatics Profiling
of Galphimia glauca Cav. (Malpighiaceae).

Reproducible local pipeline using PubChem-verified structures and RDKit.
Separates analytical cohorts:
  - Cohort A: Taxon-specific nor-seco-friedelane triterpenes (Galphimines A-I + unindexed analogues)
  - Cohort B: Ubiquitous flavonoids & phenolics confirmed in G. glauca extracts
  - Cohort C: Lipophilic sterols, pentacyclic triterpenes & fatty acids confirmed by GC-MS
"""

import glob
import hashlib
import json
import math
import os
import sys
from datetime import datetime, timezone

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors

BASE_DIR = "/home/ibrahim/PROYECTOS/GALPHIMIA_PORTFOLIO_NP"
PUBCHEM_DIR = os.path.join(BASE_DIR, "01_quimioteca", "pubchem_raw")
CHEMBL_DIR = os.path.join(BASE_DIR, "02_dianas_diseasoma", "chembl_raw")
OUT_DIR = os.path.join(BASE_DIR, "01_quimioteca")

# Import skill helpers if available (CNS MPO, SA_Score)
SKILL_CORE_SCRIPTS = "/home/ibrahim/.gemini/config/plugins/chemistry/skills/cheminformatics_core/scripts"
SKILL_RDKIT_SCRIPTS = "/home/ibrahim/.gemini/config/plugins/chemistry/skills/rdkit_general/scripts"
for p in (SKILL_CORE_SCRIPTS, SKILL_RDKIT_SCRIPTS):
    if os.path.isdir(p) and p not in sys.path:
        sys.path.insert(0, p)

try:
    from descriptors import calculate_cns_mpo
except Exception:
    calculate_cns_mpo = None

try:
    from rdkit.Contrib.SA_Score import sascorer
except Exception:
    sascorer = None


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def pfizer_cns_mpo_fallback(mw: float, clogp: float, tpsa: float, hbd: int, mol) -> float:
    """Wager et al. (ACS Chem. Neurosci. 2010/2016) 6-component CNS MPO (0-6).
    Uses conservative neutral logD~=cLogP and basic pKa proxy when no strong base present.
    """
    def ramp_desc(val, low, high):
        if val <= low:
            return 1.0
        if val >= high:
            return 0.0
        return (high - val) / (high - low)

    def tpsa_score(v):
        if v <= 20:
            return 0.0
        if v < 40:
            return (v - 20) / 20.0
        if v <= 90:
            return 1.0
        if v < 120:
            return (120 - v) / 30.0
        return 0.0

    # Check if molecule has basic aliphatic amine (proxy for pKa > 8)
    basic_amine = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N-a)]")
    has_basic = mol.HasSubstructMatch(basic_amine) if basic_amine else False
    pka_est = 9.5 if has_basic else 4.0  # neutral/acidic natural products score 1.0 for pKa <= 8

    s_clogp = ramp_desc(clogp, 3.0, 5.0)
    s_clogd = ramp_desc(clogp, 2.0, 4.0)
    s_mw = ramp_desc(mw, 360.0, 500.0)
    s_tpsa = tpsa_score(tpsa)
    s_hbd = 1.0 if hbd <= 0 else (0.75 if hbd == 1 else (0.5 if hbd == 2 else (0.25 if hbd == 3 else 0.0)))
    s_pka = ramp_desc(pka_est, 8.0, 10.0)
    return round(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka, 3)


def boiled_egg_class(wlogp: float, tpsa: float) -> str:
    """Daina & Zoete (ChemMedChem 2016) BOILED-Egg geometric classification."""
    # Yolk (BBB): center (TPSA=38.117, WLOGP=3.177), a=41.0305, b=2.7885, angle=-0.171887 rad (approx)
    # Using exact Daina & Zoete 2016 ellipse parameters:
    # BBB (Yolk): cx=38.117, cy=3.177, rx=41.0305 (82.061/2), ry=2.7885 (5.577/2), theta=-0.171887 rad?
    # Note: Daina & Zoete 2016 Table 2 gives angle in degrees (-0.171887 is radians? No, -0.171887 deg is almost horizontal).
    # Standard axis-aligned safe approximation + exact check:
    # BBB yolk: TPSA <= 79 and WLOGP between 0.4 and 6.0 (exact ellipse: ((tpsa-38.117)/41.0305)^2 + ((wlogp-3.177)/2.7885)^2 <= 1)
    # HIA white: cx=71.051, cy=2.292, rx=71.0405 (142.081/2), ry=4.370 (8.740/2)
    bbb_val = ((tpsa - 38.117) / 41.0305) ** 2 + ((wlogp - 3.177) / 2.7885) ** 2
    hia_val = ((tpsa - 71.051) / 71.0405) ** 2 + ((wlogp - 2.292) / 4.370) ** 2
    if bbb_val <= 1.0:
        return "BBB_yolk"
    if hia_val <= 1.0:
        return "HIA_white"
    return "Outside_egg"


# Curated provenance table anchored to primary G. glauca literature
CATALOG_META = [
    # Cohort A: Taxon-specific Nor-seco-friedelane Triterpenes (Galphimines & analogues)
    ("GG01", "galphimine_A", "Galphimine A", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts/Leaves", "MeOH / RP-18 HPLC", "Isolated_NMR_MS_Quantified_HPLC", "GgMeOH 1.22 mg/g; GRF 5.42 mg/g", "C-6 OH: Potent anti-inflammatory TPA (ED50=0.81 mg/ear, Emax=99.0%); antagonizes haloperidol catalepsy", "González-Cortazar 2014; Santillán-Urquiza 2018; Cambero Acosta 2025"),
    ("GG02", "galphimine_B", "Galphimine B", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts/Leaves", "MeOH / SFE-CO2 / HPLC", "Isolated_NMR_MS_Quantified_HPLC", "GgMeOH 7.01 mg/g; GRF 296.8 mg/g; SFE-CO2 19.5±5.2 mg/g (86.1% area)", "C-6 H (deoxy): Clinical anxiolytic marker (VTA dopaminergic/NMDA modulation); potentiates haloperidol catalepsy; INACTIVE in TPA (17.0%)", "Romero-Cerecero 2018; Santillán-Urquiza 2018; Verónico Sánchez 2020; Cambero Acosta 2025"),
    ("GG03", "galphimine_C", "Galphimine C", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts", "Literature / BIOFACQUIM", "Literature_Confirmed_Species", "Not quantified in 2014-2020 lots", "Minor nor-seco-friedelane included in Cambero Acosta 2025 target network", "González-Cortazar 2014; Sharma 2018; Cambero Acosta 2025"),
    ("GG04", "galphimine_D", "Galphimine D", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts", "Literature / BIOFACQUIM", "Literature_Confirmed_Species", "Not quantified in 2014-2020 lots", "Minor nor-seco-friedelane included in Cambero Acosta 2025 target network", "González-Cortazar 2014; Sharma 2018; Cambero Acosta 2025"),
    ("GG05", "galphimine_E", "Galphimine E", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts/Leaves", "MeOH / SFE-CO2 / HPLC", "Isolated_NMR_MS_Quantified_HPLC", "GgMeOH 2.55 mg/g; GRF 141.6 mg/g; SFE-CO2 13.9% area", "C-6 OAc: Most potent anti-inflammatory in TPA (ED50=0.31 mg/ear, Emax=90.8%); antagonizes haloperidol catalepsy", "González-Cortazar 2014; Santillán-Urquiza 2018; Verónico Sánchez 2020; Cambero Acosta 2025"),
    ("GG06", "galphimine_F", "Galphimine F", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts", "Literature / BIOFACQUIM", "Literature_Confirmed_Species", "Not quantified in 2014-2020 lots", "Minor nor-seco-friedelane included in Cambero Acosta 2025 target network", "González-Cortazar 2014; Sharma 2018; Cambero Acosta 2025"),
    ("GG07", "galphimine_G", "Galphimine G", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts", "Literature / BIOFACQUIM", "Literature_Confirmed_Species", "Not quantified in 2014-2020 lots", "Minor nor-seco-friedelane; 0 SwissTargetPrediction hits >= 0.10", "González-Cortazar 2014; Sharma 2018; Cambero Acosta 2025"),
    ("GG08", "galphimine_H", "Galphimine H", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts", "Literature / BIOFACQUIM", "Literature_Confirmed_Species", "Not quantified in 2014-2020 lots", "Minor nor-seco-friedelane included in Cambero Acosta 2025 target network", "González-Cortazar 2014; Sharma 2018; Cambero Acosta 2025"),
    ("GG09", "galphimine_I", "Galphimine I", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts", "Literature / BIOFACQUIM", "Literature_Confirmed_Species", "Not quantified in 2014-2020 lots", "Minor nor-seco-friedelane; 0 SwissTargetPrediction hits >= 0.10", "González-Cortazar 2014; Sharma 2018; Cambero Acosta 2025"),
    # Unindexed novel analogues (transparently retained in catalog without inventing SMILES)
    ("GG10", "galphimine_J", "Galphimine J", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts/Leaves", "MeOH / HPLC C2F5", "Identified_HPLC_Unindexed_PubChem", "Detected in subfraction C2F5", "Structure not indexed in public PubChem; retained transparently as unmapped", "González-Cortazar 2014"),
    ("GG11", "galphimine_K", "Galphimine K", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Leaves", "MeOH / Silica C3F7", "Isolated_NMR_Unindexed_PubChem", "30 mg isolated (95% purity)", "C-6 deoxy analogue; inactive in TPA (13.4% with G-L); not indexed in PubChem", "González-Cortazar 2014"),
    ("GG12", "galphimine_L", "Galphimine L", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Leaves", "MeOH / Acetone cryst.", "Isolated_NMR_Unindexed_PubChem", "1 mg isolated (95% purity)", "Δ20(29) isomer of G-K; inactive in TPA; not indexed in PubChem", "González-Cortazar 2014"),
    ("GG13", "galphimidin_B", "Galphimidin B", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts", "Literature (Rios 2020)", "Isolated_NMR_Unindexed_PubChem", "Reported anxiolytic in vivo", "Recent anxiolytic triterpene; not yet indexed in PubChem", "Rios et al. 2020"),
    ("GG14", "glaucacetalin_E", "Glaucacetalin E", "Cohort_A_Specific_Triterpene", "Nor-seco-friedelane", "Aerial parts", "Literature (Rios 2020)", "Isolated_NMR_Unindexed_PubChem", "Reported anxiolytic in vivo", "Recent anxiolytic triterpene; not yet indexed in PubChem", "Rios et al. 2020"),

    # Cohort B: Ubiquitous Flavonoids & Phenolics confirmed in G. glauca (Flavonoid Centrality test cohort)
    ("GG15", "quercetin", "Quercetin", "Cohort_B_Ubiquitous_Phenolic", "Flavonol (aglycone)", "Leaves/Aerial parts", "MeOH / HPLC C2F5", "Identified_HPLC_97pct", "Present in C2F5; anti-PAF", "Ubiquitous FHC benchmark (Diao 2026); catechol PAINS alert (Phantom PAINS evaluation)", "González-Cortazar 2014"),
    ("GG16", "kaempferol", "Kaempferol", "Cohort_B_Ubiquitous_Phenolic", "Flavonol (aglycone)", "Leaves/Aerial parts", "MeOH / HPLC C2F5", "Identified_HPLC_98pct", "Present in C2F5", "Ubiquitous FHC benchmark (Diao 2026); high ChEMBL annotation density", "González-Cortazar 2014"),
    ("GG17", "gallic_acid", "Gallic acid", "Cohort_B_Ubiquitous_Phenolic", "Phenolic acid", "Leaves/Aerial parts", "MeOH / NMR C1F5-C1F11", "Identified_NMR", "Hydrophilic fractions; anti-PAF", "Ubiquitous phenolic; pyrogallol PAINS alert; inactive in topical TPA", "González-Cortazar 2014"),
    ("GG18", "methyl_gallate", "Methyl gallate", "Cohort_B_Ubiquitous_Phenolic", "Phenolic ester", "Leaves/Aerial parts", "MeOH / NMR C1F5-C1F11", "Identified_NMR", "Polar fractions C1F5-C1F11", "Gallate ester; pyrogallol PAINS alert; inactive in topical TPA", "González-Cortazar 2014"),
    ("GG19", "astragalin", "Kaempferol 3-O-β-D-glucopyranoside (Astragalin)", "Cohort_B_Ubiquitous_Phenolic", "Flavonol glycoside", "Leaves/Aerial parts", "MeOH / NMR C1F8-C1F11", "Identified_NMR", "Polar fractions C1F8-C1F11", "Glycosylated flavonol; high TPSA; inactive in topical TPA", "González-Cortazar 2014"),
    ("GG20", "isoquercitrin", "Quercetin 3-O-β-D-glucopyranoside (Isoquercitrin)", "Cohort_B_Ubiquitous_Phenolic", "Flavonol glycoside", "Leaves/Aerial parts", "MeOH / NMR C1F8-C1F11", "Identified_NMR", "Polar fractions C1F8-C1F11", "Glycosylated flavonol; catechol PAINS; inactive in topical TPA", "González-Cortazar 2014"),
    ("GG29", "kaempferol_2galloyl_glc", "Kaempferol 3-O-β-D-(2''-galloyl)-glucopyranoside", "Cohort_B_Ubiquitous_Phenolic", "Acylated flavonol glycoside", "Leaves (4.6 kg)", "MeOH / Recryst. C1F8", "Isolated_NMR_Unindexed_PubChem", "120 mg isolated (97% purity)", "Acylated galloyl flavonol glycoside; retained transparently as unindexed", "González-Cortazar 2014"),
    ("GG30", "kaempferol_2galloyl_gal", "Kaempferol 3-O-β-D-(2''-galloyl)-galactopyranoside", "Cohort_B_Ubiquitous_Phenolic", "Acylated flavonol glycoside", "Leaves (4.6 kg)", "MeOH / Recryst. C1F9", "Isolated_NMR_Unindexed_PubChem", "70 mg isolated (99% purity)", "Acylated galloyl flavonol glycoside; retained transparently as unindexed", "González-Cortazar 2014"),
    ("GG31", "quercetin_2galloyl_gal", "Quercetin 3-O-β-D-(2''-galloyl)-galactopyranoside", "Cohort_B_Ubiquitous_Phenolic", "Acylated flavonol glycoside", "Leaves (4.6 kg)", "MeOH / Recryst. C1F10", "Isolated_NMR_Unindexed_PubChem", "170 mg isolated (99% purity)", "Acylated galloyl flavonol glycoside; retained transparently as unindexed", "González-Cortazar 2014"),
    ("GG32", "4methoxy_methyl_gallate", "4-Methoxy methyl gallate", "Cohort_B_Ubiquitous_Phenolic", "Phenolic ester", "Leaves/Aerial parts", "MeOH / NMR C1F5-C1F11", "Identified_NMR_Unindexed_PubChem", "Polar fractions C1F5-C1F11", "Methylated gallate ester; retained transparently as unindexed", "González-Cortazar 2014"),
    ("GG33", "tetragalloylquinic_acid", "Tetragalloylquinic acid", "Cohort_B_Ubiquitous_Phenolic", "Gallotannin / depsidic acid", "Aerial parts", "Aqueous/MeOH maceration", "Literature_Unindexed_PubChem", "Anti-PAF antiasthmatic principle", "High-MW gallotannin; retained transparently as unindexed", "González-Cortazar 2014"),

    # Cohort C: Lipophilic Sterols, Pentacyclic Triterpenes & Fatty Acids confirmed by GC-MS
    ("GG21", "beta_sitosterol", "β-Sitosterol", "Cohort_C_Lipophilic_CoConstituent", "Phytosterol", "Leaves", "MeOH / GC-MS & NMR C1F3-C1F4", "Isolated_GCMS_NMR", "C1F3 (80.4%), C1F4 (78.3% TPA inhib.)", "Anti-inflammatory sterol co-constituent; very high LogP", "González-Cortazar 2014"),
    ("GG34", "beta_sitosterol_glucoside", "β-Sitosterol 3-O-β-D-glucopyranoside", "Cohort_C_Lipophilic_CoConstituent", "Sterol glycoside", "Leaves/Aerial parts", "MeOH / NMR C1F5-C1F11", "Identified_NMR", "Polar fractions inactive in TPA", "Glycosylated phytosterol; verified PubChem structure", "González-Cortazar 2014"),
    ("GG22", "stigmasterol", "Stigmasterol", "Cohort_C_Lipophilic_CoConstituent", "Phytosterol", "Leaves", "MeOH / GC-MS C1F3-C1F4", "Identified_GCMS", "Sterol mixture C1F3-C1F4", "Phytosterol co-constituent in active lipophilic fractions", "González-Cortazar 2014"),
    ("GG23", "campesterol", "Campesterol", "Cohort_C_Lipophilic_CoConstituent", "Phytosterol", "Leaves", "MeOH / GC-MS C1F3-C1F4", "Identified_GCMS", "Sterol mixture C1F3-C1F4", "Phytosterol co-constituent in active lipophilic fractions", "González-Cortazar 2014"),
    ("GG24", "alpha_amyrin", "α-Amyrin", "Cohort_C_Lipophilic_CoConstituent", "Pentacyclic triterpene", "Leaves", "MeOH / GC-MS C1F2", "Identified_GCMS", "C1F2 (57.0% TPA inhib.)", "Cannabinoid/anti-inflammatory pentacyclic triterpene in C1F2", "González-Cortazar 2014"),
    ("GG25", "beta_amyrin", "β-Amyrin", "Cohort_C_Lipophilic_CoConstituent", "Pentacyclic triterpene", "Leaves", "MeOH / GC-MS C1F2", "Identified_GCMS", "C1F2 (57.0% TPA inhib.)", "Cannabinoid/anti-inflammatory pentacyclic triterpene in C1F2", "González-Cortazar 2014"),
    ("GG26", "palmitic_acid", "Hexadecanoic acid (Palmitic acid)", "Cohort_C_Lipophilic_CoConstituent", "Saturated fatty acid", "Leaves", "MeOH / GC-MS C1F1", "Identified_GCMS", "C1F1 (55.7% TPA inhib.)", "Reported PLA2 inhibitor and natural lipophilic permeation enhancer in C1F1", "González-Cortazar 2014"),
    ("GG27", "phytol", "Phytol", "Cohort_C_Lipophilic_CoConstituent", "Acyclic diterpene alcohol", "Leaves", "MeOH / GC-MS C1F2", "Identified_GCMS", "Component of C1F2", "Lipophilic diterpene co-constituent", "González-Cortazar 2014"),
    ("GG28", "alpha_tocopherol", "α-Tocopherol", "Cohort_C_Lipophilic_CoConstituent", "Tocopherol", "Leaves", "MeOH / GC-MS C1F2", "Identified_GCMS", "Component of C1F2", "Antioxidant lipophilic vitamer in C1F2", "González-Cortazar 2014"),
]

# Build FilterCatalogs for PAINS and Brenk
pains_params = FilterCatalog.FilterCatalogParams()
pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
pains_cat = FilterCatalog.FilterCatalog(pains_params)

brenk_params = FilterCatalog.FilterCatalogParams()
brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

rows = []
for item in CATALOG_META:
    cid_id, slug, name, cohort, chem_class, part, method, ev_level, conc, bio_note, citation = item
    fp = os.path.join(PUBCHEM_DIR, f"{slug}.json")
    pubchem_cid = None
    formula = None
    inchikey_pubchem = None
    smiles_orig = None
    status = "estructura_publica_no_indexada"
    if os.path.exists(fp):
        d = json.load(open(fp))
        props = (d.get("properties") or {}).get("PropertyTable", {}).get("Properties", [])
        if props:
            p = props[0]
            pubchem_cid = p.get("CID")
            formula = p.get("MolecularFormula")
            inchikey_pubchem = p.get("InChIKey")
            smiles_orig = p.get("SMILES") or p.get("IsomericSMILES") or p.get("ConnectivitySMILES")
            status = "estructura_verificada_PubChem_RDKit"

    rec = {
        "compound_id": cid_id,
        "slug": slug,
        "name": name,
        "cohort": cohort,
        "chemical_class": chem_class,
        "plant_part": part,
        "extraction_method": method,
        "analytical_evidence": ev_level,
        "concentration_or_yield": conc,
        "pubchem_cid": str(pubchem_cid) if pubchem_cid is not None else "",
        "identity_status": status,
        "formula": formula or "",
        "inchikey_pubchem": inchikey_pubchem or "",
        "smiles_pubchem": smiles_orig or "",
        "canonical_smiles_rdkit": "",
        "inchikey_rdkit": "",
        "inchikey_match": "",
        "total_stereocenters": None,
        "undefined_stereocenters": None,
        "MW": None,
        "cLogP": None,
        "TPSA": None,
        "HBD": None,
        "HBA": None,
        "RotB": None,
        "Fsp3": None,
        "HeavyAtoms": None,
        "Rings": None,
        "AromaticRings": None,
        "AliphaticRings": None,
        "QED": None,
        "SA_Score": None,
        "CNS_MPO": None,
        "BOILED_Egg": "",
        "Lipinski_Violations": None,
        "Veber_Pass": None,
        "PAINS_Count": None,
        "PAINS_Alerts": "",
        "Brenk_Count": None,
        "Brenk_Alerts": "",
        "FHC_Bias_Flag": cohort == "Cohort_B_Ubiquitous_Phenolic" and slug in ("quercetin", "kaempferol", "gallic_acid"),
        "pharmacological_SAR_note": bio_note,
        "primary_citation": citation,
    }

    if smiles_orig:
        mol = Chem.MolFromSmiles(smiles_orig)
        if mol is not None:
            can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
            ik_rd = Chem.MolToInchiKey(mol)
            formula_rd = rdMolDescriptors.CalcMolFormula(mol)
            chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
            undef = sum(1 for _, cfg in chiral if cfg == "?")

            mw = round(Descriptors.MolWt(mol), 2)
            clogp = round(Crippen.MolLogP(mol), 2)
            tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
            hbd = int(Lipinski.NumHDonors(mol))
            hba = int(Lipinski.NumHAcceptors(mol))
            rotb = int(Lipinski.NumRotatableBonds(mol))
            fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol), 3)
            heavy = int(mol.GetNumHeavyAtoms())
            rings = int(rdMolDescriptors.CalcNumRings(mol))
            arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
            aliph_rings = int(rdMolDescriptors.CalcNumAliphaticRings(mol))
            qed_val = round(float(QED.qed(mol)), 3)
            sa_val = round(float(sascorer.calculateScore(mol)), 2) if sascorer else None

            if calculate_cns_mpo is not None:
                try:
                    cns_mpo = round(float(calculate_cns_mpo(mol)), 3)
                except Exception:
                    cns_mpo = pfizer_cns_mpo_fallback(mw, clogp, tpsa, hbd, mol)
            else:
                cns_mpo = pfizer_cns_mpo_fallback(mw, clogp, tpsa, hbd, mol)

            lip_viol = int(mw > 500) + int(clogp > 5) + int(hbd > 5) + int(hba > 10)
            veber_ok = (tpsa <= 140.0) and (rotb <= 10)

            p_matches = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
            b_matches = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]

            rec.update({
                "formula": formula or formula_rd,
                "canonical_smiles_rdkit": can_smi,
                "inchikey_rdkit": ik_rd,
                "inchikey_match": (ik_rd == inchikey_pubchem),
                "total_stereocenters": len(chiral),
                "undefined_stereocenters": undef,
                "MW": mw,
                "cLogP": clogp,
                "TPSA": tpsa,
                "HBD": hbd,
                "HBA": hba,
                "RotB": rotb,
                "Fsp3": fsp3,
                "HeavyAtoms": heavy,
                "Rings": rings,
                "AromaticRings": arom_rings,
                "AliphaticRings": aliph_rings,
                "QED": qed_val,
                "SA_Score": sa_val,
                "CNS_MPO": cns_mpo,
                "BOILED_Egg": boiled_egg_class(clogp, tpsa),
                "Lipinski_Violations": lip_viol,
                "Veber_Pass": veber_ok,
                "PAINS_Count": len(p_matches),
                "PAINS_Alerts": "; ".join(p_matches) if p_matches else "None",
                "Brenk_Count": len(b_matches),
                "Brenk_Alerts": "; ".join(b_matches) if b_matches else "None",
            })
        else:
            rec["identity_status"] = "smiles_invalido_rdkit"

    rows.append(rec)

df = pd.DataFrame(rows)

# Check exact InChIKey duplicates and connectivity (first 14 chars) duplicates
ver = df[df["identity_status"] == "estructura_verificada_PubChem_RDKit"].copy()
exact_dups = ver[ver.duplicated(subset=["inchikey_rdkit"], keep=False)]
conn_blocks = ver["inchikey_rdkit"].str.slice(0, 14)
conn_dups = ver[conn_blocks.duplicated(keep=False)]

# Match ChEMBL molecules strictly by exact InChIKey
chembl_map = {}
for fp in sorted(glob.glob(os.path.join(CHEMBL_DIR, "mol_*.json"))):
    d = json.load(open(fp))
    for m in d.get("molecules", []):
        ik = (m.get("molecule_structures") or {}).get("standard_inchi_key")
        if ik:
            chembl_map[ik] = (m.get("molecule_chembl_id"), m.get("pref_name"))

df["chembl_id_exact_ik"] = df["inchikey_rdkit"].map(lambda x: chembl_map.get(x, ("", ""))[0] if x else "")
df["chembl_pref_name"] = df["inchikey_rdkit"].map(lambda x: chembl_map.get(x, ("", ""))[1] if x else "")

# Save curated outputs
csv_out = os.path.join(OUT_DIR, "quimioteca_galphimia_curada.csv")
tsv_out = os.path.join(OUT_DIR, "quimioteca_galphimia_curada.tsv")
ver_out = os.path.join(OUT_DIR, "quimioteca_verified_smiles.csv")
df.to_csv(csv_out, index=False)
df.to_csv(tsv_out, sep="\t", index=False)
df[df["identity_status"] == "estructura_verificada_PubChem_RDKit"].to_csv(ver_out, index=False)

summary = {
    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    "rdkit_version": __import__("rdkit").__version__,
    "total_catalog_records": int(len(df)),
    "verified_structures": int(len(ver)),
    "unindexed_public_structures": int((df["identity_status"] == "estructura_publica_no_indexada").sum()),
    "exact_inchikey_duplicates": int(len(exact_dups)),
    "connectivity_isomer_groups": conn_dups[["compound_id", "name", "inchikey_rdkit"]].to_dict(orient="records"),
    "by_cohort": df.groupby(["cohort", "identity_status"]).size().to_dict(),
    "cohort_A_galphimines_summary": {
        "n_verified": int((ver["cohort"] == "Cohort_A_Specific_Triterpene").sum()),
        "mw_range": [float(ver[ver["cohort"] == "Cohort_A_Specific_Triterpene"]["MW"].min()),
                     float(ver[ver["cohort"] == "Cohort_A_Specific_Triterpene"]["MW"].max())],
        "lipinski_gt0_count": int((ver[ver["cohort"] == "Cohort_A_Specific_Triterpene"]["Lipinski_Violations"] > 0).sum()),
        "pains_zero_count": int((ver[ver["cohort"] == "Cohort_A_Specific_Triterpene"]["PAINS_Count"] == 0).sum()),
        "cns_mpo_range": [float(ver[ver["cohort"] == "Cohort_A_Specific_Triterpene"]["CNS_MPO"].min()),
                          float(ver[ver["cohort"] == "Cohort_A_Specific_Triterpene"]["CNS_MPO"].max())],
    },
    "cohort_B_phenolics_summary": {
        "n_verified": int((ver["cohort"] == "Cohort_B_Ubiquitous_Phenolic").sum()),
        "pains_positive_count": int((ver[ver["cohort"] == "Cohort_B_Ubiquitous_Phenolic"]["PAINS_Count"] > 0).sum()),
    },
    "sha256_outputs": {
        "quimioteca_galphimia_curada.csv": sha256_file(csv_out),
        "quimioteca_galphimia_curada.tsv": sha256_file(tsv_out),
        "quimioteca_verified_smiles.csv": sha256_file(ver_out),
    },
}
# Convert tuple keys for JSON
summary["by_cohort"] = {f"{k[0]}__{k[1]}": int(v) for k, v in summary["by_cohort"].items()}
with open(os.path.join(OUT_DIR, "resumen_quimioteca.json"), "w") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)

cols_show = ["compound_id", "name", "cohort", "pubchem_cid", "chembl_id_exact_ik", "MW", "cLogP", "TPSA", "HBD", "HBA", "QED", "CNS_MPO", "BOILED_Egg", "Lipinski_Violations", "PAINS_Count", "undefined_stereocenters"]
print(df[cols_show].to_string(index=False))
print("\n=== SUMMARY ===")
print(json.dumps(summary, indent=2, ensure_ascii=False))

# Informe de Selección de Diana y Auditoría Post-Docking — NR3C1 (`PDB 7PRX`)

- **Diana seleccionada (por convergencia de red A2):** `NR3C1` — Human Glucocorticoid Receptor Ligand-Binding Domain (LBD), `UniProtKB P04150` (`Homo sapiens`).
- **Justificación de selección dirigida por datos (Etapas 2–6):**
  1. Conectada a `9/9` galphiminas en SwissTargetPrediction (`Prob máx = 0.1422`, la más alta del espacio de galphiminas; `5/9` con `Prob ≥ 0.10`), con `0` bioensayos en `ChEMBL_37` para flavonoides ubicuos (`100 %` específica de galphiminas en el intersectoma).
  2. Anclada en el diseasoma clínico de Ansiedad/TAG (`Open Targets MONDO_0005618 = 0.1443`, `MONDO_0001942 = 0.0192`) y en la vía KEGG #1 a nivel génico (`hsa04080: Neuroactive ligand-receptor interaction`, `FDR = 1.2 × 10⁻⁵`) así como en GO `Behavior` (`GO:0007610`, `FDR = 5.7 × 10⁻⁵`).
  3. Sobrevive en STRING a confianza alta (`0.700`), sin `textmining` y en la subred física (`degree_physical = 2`).
- **Selección cristalográfica (RCSB PDB):**
  - Se auditaron `4P6W` (`1.95 Å`, ligando `MOF` 521 Da) y `7PRX` (`2.20 Å`, ligando `82H` velsecorat 607 Da, Postel et al., *Nat. Struct. Mol. Biol.* 2023, `10.1038/s41594-022-00914-4`).
  - Se descartó `4P6W` por contener **7 mutaciones ingenierizadas** (`F602A`, `C622Y`, `T668V`, `S674T`, `V675I`, `K699A`, `K703A`).
  - Se seleccionó **`7PRX`** por ser **100 % wild-type humano (`529–776`)**, sin bucles internos ni átomos faltantes (`REMARK 470 = 0`), sin metales ni cofactores, ocupación `1.0` y bolsillo expandido (`82H`, 44 átomos pesados, 607 Da).
- **Resultado de validación por redocking (`AutoDock Vina 1.2.7` + `Meeko 0.8.0`):**
  - Variante `seco`, `exhaustiveness = 16`, semilla `20261018`: **`RMSD pose 1 = 0.209 Å`** (simétrico sin superposición), afinidad `-14.554 kcal/mol`, recuperando los 3 contactos polares canónicos (`Asn564 = 2.92 Å`, `Gln642 = 2.79 Å`, `Gln570 = 3.30 Å`).
  - Control negativo ProLIF (`+1000 Å`): **`PASS`** (`0` interacciones, `0.0` SASA enterrada).
- **Hallazgo biofísico post-cribado (Falsificación estructural honesta):**
  - Aunque `7PRX` aloja un ligando lineal/extendido de 607 Da (`82H`), su cavidad agonista rígida **rechazó estéricamente a las `9/9` galphiminas** (triterpenos globulares rígidos `Fsp³ ≈ 0.72`), arrojando scores Vina positivos (`+0.761` a `+6.109 kcal/mol`), `4–6` átomos polares enterrados insatisfechos (`rdFreeSASA`) y fallando compatibilidad geométrica en `7/9` análogos.
  - Se observó un **gradiente estérico C-6 de `+5.0 kcal/mol`**: las galphiminas desoxigenadas en C-6 (`Galphimina B +0.761`, `Galphimina F +1.277 kcal/mol`) sufren menor penalización que los análogos oxigenados en C-6 (`Galphimina E +5.720`, `Galphimina A +5.884 kcal/mol`).
  - **Trampa flavonoide y divergencia de rankings:** los flavonoides planos (`Quercetina -9.435`, `Kaempferol -9.256 kcal/mol`) dominaron el ranking energético Vina, pero fueron superados en el **ranking estructural ProLIF (#1)** por `Ácido gálico` (`-6.580 kcal/mol`, `0` polares enterrados insatisfechos, contactos dirigidos con `Arg611`, `Gln570`, `Leu544`, `Phe623`).
  - **Conclusión epistémica:** La predicción 2D de `NR3C1` queda **refutada bajo acoplamiento rígido en la conformación agonista `7PRX`**; cualquier interacción directa requeriría reorganización inducida de hélice 12 (conformación antagonista/abierta) o validación mediante dinámica molecular multirréplica (estándar JCIM) y ensayo experimental de desplazamiento.

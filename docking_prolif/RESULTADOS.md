# Resultados Consolidados de Docking y ProLIF — Galphimia_glauca_NR3C1_Q1

Generado el `2026-12-22T19:17:39.625647+00:00`. Verificación SHA-256 completada sobre todas las dianas activas.

## Resumen general por diana

| target | site_mode | pdb | chains | variant | validated_redocking | pose1_redock_pass | exhaustiveness | total_compounds | compatible_compounds | pocket_residues | negative_control_pass |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| NR3C1_7PRX | holo_validated | 7PRX | A | seco | True | True | 16 | 12 | 5 | 47 | True |

## Principios metodológicos y límites

- Las clasificaciones **energética (Vina)** y **estructural homogénea (ProLIF)** se informan de forma independiente; nunca se combinan en un puntaje compuesto ni se usan scores Vina para comparar afinidad o selectividad entre proteínas distintas.
- La recuperación de pose en redocking acredita recuperación geométrica observada bajo ese protocolo; cuando `pose1_redock_pass` es `False`, el ranking energético no queda validado por el control.
- Las dianas en modo `apo_exploratory` o `mutant_exploratory` carecen de redocking cristalográfico propio y deben interpretarse únicamente como hipótesis estructurales exploratorias.
- Las alertas de átomos polares enterrados no satisfechos (`rdFreeSASA`) y las geometrías metálicas son descriptores para inspección visual y no sustituyen dinámica molecular ni ensayos experimentales.

## NR3C1_7PRX (`7PRX`, cadenas `A`, modo `holo_validated`)

- Variante: `seco` | Exhaustiveness: `16` | Compatibles: `5/12` | Bolsillo: `47` residuos.

| compound | pose | score_kcal_mol | within_target_energy_rank | within_target_structural_rank | pocket_directed_coverage_pct | pocket_nonvdw_coverage_pct | reference_recovery_pct | buried_unsatisfied_polar_count | specific_residues_interpretable |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Gallic acid | 1 | -6.580 | 3.000 | 1.000 | 6.383 | 6.383 | 9.091 | 0 | ARG611.A;GLN570.A;LEU544.A;PHE623.A |
| Kaempferol | 1 | -9.256 | 2.000 | 2.000 | 2.128 | 8.511 | 45.455 | 2 | PHE623.A |
| Quercetin | 1 | -9.435 | 1.000 | 3.000 | 2.128 | 8.511 | 45.455 | 3 | PHE623.A |
| Galphimine B | 1 | 0.761 | 4.000 | 4.000 | 0.000 | 14.894 | 45.455 | 4 |  |
| Galphimine F | 1 | 1.277 | 5.000 | 5.000 | 0.000 | 10.638 | 45.455 | 4 |  |
| Galphimine A | 1 | 5.884 | — | — | 4.255 | 14.894 | 54.545 | 4 |  |
| Galphimine C | 1 | 2.836 | — | — | 0.000 | 12.766 | 36.364 | 5 |  |
| Galphimine D | 1 | 6.109 | — | — | 2.128 | 14.894 | 45.455 | 5 |  |
| Galphimine E | 1 | 5.720 | — | — | 2.128 | 14.894 | 45.455 | 5 |  |
| Galphimine G | 1 | 5.855 | — | — | 0.000 | 14.894 | 45.455 | 6 |  |

## Figuras generadas

- `figuras/residuos_NR3C1_7PRX.png`
- `figuras/residuos_NR3C1_7PRX.svg`
- `figuras/matriz_contactos_especificos.png`
- `figuras/matriz_contactos_especificos.svg`

- Panel interactivo local: `panel_prolif.html`

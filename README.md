# amyloid-fibril-accessibility

Code, derived tables and figures for two single-author manuscripts on solvent accessibility of
amyloid-β fibril models. Both papers use public cryo-EM depositions and the same in-house
Shrake–Rupley implementation; neither uses molecular dynamics, docking or any commercial software.

Author: **Benjamin Goodluck Otuya**, Department of Human Physiology, Ahmadu Bello University,
Zaria, Nigeria. ORCID [0009-0005-9583-6728](https://orcid.org/0009-0005-9583-6728).

---

## Paper 1 — Terminal chains inflate the apparent solvent accessibility of amyloid fibril models by thirty-five percentage points

Manuscript file: `Manuscript_boundary_artefact_v2` (manuscript number assigned on submission).
Target journal: *Journal of Structural Biology*.

**Question.** Solvent accessibility computed on a fibril model is computed on a finite stack of
chains. The chains at the two cut faces have no axial neighbour, so part of their surface is an
artefact of where the model stops. How large is that part?

**Answer.** Large. In six brain-derived Aβ models the chains fall into two classes with an empty gap
between them (27.6–38.3 percentage points wide in every entry), and the upper class contains exactly
two chains per protofilament — the signature of a missing axial neighbour. Matching every residue to
itself across the two classes gives 208 pairs; the median difference is **34.4 points**, every pair
differs by more than 20 points (Wilcoxon p = 7 × 10⁻³⁶). An average over all chains is a fixed
mixture of the two classes, so it carries a **surcharge of 12.3–23.6 points**, which exceeds the
entire 7.7-point spread of interior means across the six entries and reorders them by up to three
places. Doubling the sphere-point density moves the values by at most 0.21 points, so the term is
geometric, not numerical.

### Contents

| Path | What it is |
|------|------------|
| `data/boundary/fibril_residue_sasa.csv` | 8,860 per-chain, per-residue accessibility values, six structures |
| `data/boundary/chain_classes.csv` | class, threshold and empty interval for every chain |
| `data/boundary/final_structure_table.csv` | per-structure decomposition (Tables 1 and 2 of the paper) |
| `data/boundary/final_summary.json` | 208 pairs, all headline statistics, leave-one-out stability |
| `code/boundary/final_analysis.py` | two-class partition, paired statistics, Figure 2 |
| `code/boundary/figure1_final.py` | Figure 1 |
| `code/boundary/figure3_final.py` | Figure 3 |
| `figures/boundary/` | Figures 1–3 as published, 300 dpi |

Reproduce:

```bash
python code/boundary/final_analysis.py     # writes the tables and Figure 2
python code/boundary/figure1_final.py      # writes Figure 1
python code/boundary/figure3_final.py      # writes Figure 3
```

Paths to the CSV and to the figure directory are set at the top of each script.

---

## Paper 2 — Local rather than global: epitope availability in Aβ40 and Aβ42 fibrils defines a negative-selection rule for vessel-sparing anti-amyloid binders

**Question.** The three approved anti-amyloid antibodies differ almost threefold in the rate of
amyloid-related imaging abnormalities (ARIA), yet bind parenchymal and vascular Aβ with nearly the
same preference. Do the two deposits present surfaces a binder could distinguish at all?

**Answer.** Not globally. With the assembly-size artefact removed by measuring a uniform five-layer
slab in every entry, four parenchymal Aβ42 and five cerebrovascular Aβ40 structures differ by
**+0.016** in mean accessibility over the 40 shared positions. The approved epitopes sit in the least
asymmetric windows of the molecule, which reproduces the clinical pattern without having been fitted
to it. The reproducible asymmetry is negative: **M35 is buried in all four plaque structures and
exposed in all five vascular ones**, with a gap that survives every leave-one-out rearrangement. The
design consequence is a hard exclusion gate on the C-terminal decoy (35–37) rather than selection of
an N-terminal target.

### Contents

| Path | What it is |
|------|------------|
| `data/vessel_sparing/sasa_matrix.csv` | per-residue relative accessibility, nine structures |
| `data/vessel_sparing/selectivity_ranking.csv` | per-residue difference and ranking |
| `data/vessel_sparing/candidate_epitopes.csv` | candidate windows and their values |
| `data/vessel_sparing/Table_1..5.csv` | the five tables of the manuscript |
| `code/vessel_sparing/compute_sasa_slab.py` | uniform five-layer slab construction and SASA |
| `code/vessel_sparing/gnm_flexibility.py` | Gaussian network model on the same slabs |
| `code/vessel_sparing/analyse_slab.py` | group comparison, selectivity index, effect sizes |
| `code/vessel_sparing/robustness.py` | leave-one-out rearrangements |
| `figures/vessel_sparing/` | Figures 1–7 and Supplementary Figures S1–S3, 300 dpi |

---

## Sensitivity analyses

Both papers depend on three numbers that a Shrake–Rupley calculation leaves to the user: how many
chains are kept as occluders, the probe radius, and the density of the sampling sphere. Each was
varied independently, with everything else held fixed, and the whole comparison recomputed from the
deposited coordinates.

| Path | What it is |
|------|------------|
| `data/sensitivity/vessel_sparing_slab_probe_sphere.csv` | per-residue accessibility for nine structures under six settings: 3/5/7 layers, probe 1.2/1.4/1.6 Å, 128/240 points |
| `data/sensitivity/vessel_sparing_settings_summary.csv` | the six settings summarised (mean Δ, CI, 9–13 window, M35, with 8QN7 restored) |
| `data/sensitivity/boundary_probe_radius.csv` | per-chain, per-residue accessibility for six structures at probe 1.2/1.4/1.6 Å |
| `data/sensitivity/boundary_probe_summary.json` | median, mean, CI and per-structure decomposition at each probe radius |
| `code/sensitivity/sens_008.py` | parameter sweep for the vessel-sparing comparison |
| `code/sensitivity/sens_008_metrics.py` | headline statistics for each of the six settings |
| `code/sensitivity/probe_boundary.py` | probe-radius sweep for the boundary paper |
| `code/sensitivity/probe_boundary_metrics.py` | two-class split and paired statistics at each radius |

What survives. In the vessel-sparing paper the 40-position mean stays within ±0.02 of zero in every
setting and its sign is not stable, while the 9–13 window remains positive (+0.135 to +0.173) and the
M35 difference remains negative (−0.199 to −0.220); restoring the excluded entry 8QN7 inverts the mean
in all six settings. In the boundary paper the median paired difference is 34.4 points at probe 1.2 Å,
34.9 at 1.4 Å and 35.3 at 1.6 Å, and all 57 chains fall in the same class at all three radii. The
32-point-wide empty interval between the classes is therefore not a property of the settings.

## Data provenance

All coordinates are public depositions in the Protein Data Bank. Boundary paper: 2M4J, 6SHS, 7Q4B,
7Q4M, 8FF2, 8FF3. Vessel-sparing paper: 7Q4B, 7Q4M, 8FF2, 8FF3, 8BG0, 8EZD, 8EZE, 8QN5, 8QN6, 9WTW
(8QN7, 8SEK and 8SEL examined and excluded, with reasons in the manuscript). No new experimental data
were generated, and no deposited coordinate file is redistributed here.

## Licence

Code: MIT (`LICENSE`). Derived tables and figures: CC BY 4.0.

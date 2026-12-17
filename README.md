# 🔄 Wine CycloPep — De novo Cyclic Peptide Discovery from Bruker timsTOF PASEF

> *Step 3 of the Wine Peptidome series — de novo detection of cyclic peptides (≤ 1300 Da) directly from `.d` folders, covering both **homodetic** (head-to-tail backbone) and **heterodetic** (disulfide-bridged, plus mass-degenerate side-chain lactam / thioether / depsipeptide classification) cyclization, statistical FDR validation (empirical p-values, BH correction, Storey q-value, Hotelling T²/F), publication-quality 3D conformer generation (ETKDGv3 → MMFF94 → GFN2-xTB), and rule-based metal chelation prediction for wine lees bioactive compounds.*

[![Python](https://img.shields.io/badge/Python-3.8%2B-blue?logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![RDKit](https://img.shields.io/badge/RDKit-2022%2B-5C2D91)](https://www.rdkit.org/)
[![alphatims](https://img.shields.io/badge/alphatims-1.1%2B-003087)](https://github.com/MannLabs/alphatims)
[![tblite](https://img.shields.io/badge/tblite-GFN2--xTB-8B0000)](https://github.com/tblite/tblite)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0002--7720--3733-a6ce39?logo=orcid)](https://orcid.org/0000-0002-7720-3733)
[![Dataset DOI](https://img.shields.io/badge/Dataset%20DOI-10.5281%2Fzenodo.24541352-1682D4)](https://doi.org/10.5281/zenodo.24541352)

---

## 🩹 Changelog

**[Unreleased] — topology-aware chelation distances + unmodeled-metal flagging**

`predict_chelation()` (in `wine_cyclopep.py`, shared via `cyclopep_core.py`) previously used a ring-wraparound distance model for donor-atom proximity regardless of a candidate's actual topology — reasonable for homodetic head-to-tail candidates, but structurally wrong for `heterodetic_disulfide_bridge` candidates, which have a linear backbone (free N-/C-termini) cyclized only by a side S-S bridge. `topology` was already available on every `uniq_rows` entry at the call site in `cyclopep_core.py` but was never passed through.

- `predict_chelation()` now accepts a `topology` argument; donor distance is linear (no wraparound) specifically for `heterodetic_disulfide_bridge`, unchanged (wraparound) for everything else.
- Requesting a metal outside `MODELED_METALS` (Fe/Cu/Zn — anything `CHELATION_WEIGHTS` actually has entries for) no longer returns a real-looking `chelation_score = 0.0`. It's now `None`/blank, `chelation_tier` reads `NOT_MODELED` if every requested metal is unmodeled, and a single run-level warning names the unmodeled metal(s) rather than one per candidate.
- `chelation_report.tsv` gains a `topology` and an `unmodeled_metals` column.

**[Unreleased] — Cu(II) docking + real binding energy (`--dock_copper`)**

New, opt-in, computationally expensive step beyond the existing heuristic score: builds an actual Cu²⁺-peptide complex and geometry-optimizes it with GFN2-xTB (open-shell, charge +2, uhf 1), giving a real ΔE and post-optimization Cu-donor distances instead of a rule-based proximity score. Pre-filtered by the existing heuristic `chelation_score_Cu` (`--dock_copper_min_score`, default 0.30) so expensive docking only runs on candidates already worth it. See the new "Cu(II) docking" section below for full method, empirically-measured cost (~1–5+ min/candidate), and accuracy limitations versus true DFT — this is a fast triage signal, not a substitute for the ab initio calculations in Da-yang et al. 2023 / García-Raso et al. 2001.

- `wine_cyclopep.py`: new `build_cyclic_smiles_donor_tagged()`, `_xtb_optimize_raw()`, `dock_copper_binding()`.
- `cyclopep_core.py`: `write_all_outputs()` gains `dock_copper`, `dock_copper_min_score`, `dock_copper_max_candidates`; writes `cu_binding_report.tsv` when enabled.
- `wine_cyclopep_mzml.py`: new `--dock_copper`, `--dock_copper_min_score`, `--dock_copper_max_candidates` CLI flags.

---

## 🍷 Where this fits in the Wine Peptidome series

This is **Step 3** of the Wine Peptidome programmatic pipeline:

| Step | Repository | What it does |
|------|-----------|--------------|
| **1** | [WinePeptidome](https://github.com/314Olamda/WinePeptidome) | Retrieves all *S. cerevisiae* & *V. vinifera* proteins (500 Da – 100 kDa) from UniProt REST API + Proteins API. Outputs UniProt accessions, sequences, experimental peptide evidence, PTM sites. |
| **2** | [WineStructure](https://github.com/314Olamda/WineStructure) | Takes those accessions into the AlphaFold Database API. Downloads predicted 3D structures, per-residue pLDDT confidence, and PAE matrices. |
| **3** | **WineCycloPep ← you are here** | Reads raw Bruker `.d` folders directly. Detects cyclic peptide candidates (≤ 1300 Da) by MS1/MS2 signature, applies target-decoy FDR validation, generates statistically selected GFN2-xTB-refined 3D conformers, and predicts metal chelation capacity. |

Feed the output of Steps 1–2 and raw instrument data into Step 3:

```
WinePeptidome/output/sequences.fasta  ─┐
WineStructure/output/pdb_structures/  ─┤──▶  wine_cyclopep.py
sample.d  (Bruker timsTOF PASEF)      ─┘
```

---

## 🔬 Why cyclic peptides matter in wine lees

Wine lees — the yeast-rich sediment produced during and after fermentation — release a diverse array of low-molecular-weight peptides through autolysis during *sur lies* aging. Among these, **cyclic peptides** are of particular biotechnological interest. This includes both:

- **Homodetic** cyclic peptides — ring closed exclusively by backbone α-amide (head-to-tail) bonds
- **Heterodetic** cyclic peptides — ring contains at least one non-backbone-amide linkage: a disulfide bridge (Cys–S–S–Cys, actively searched by this pipeline), a side-chain lactam, a thioether/lanthionine bridge, or an ester (depsipeptide) bond (the latter three are mass-degenerate with the homodetic signature and are surfaced as classification hypotheses rather than independently searched — see [Homodetic vs. heterodetic classification](#-homodetic-vs-heterodetic-classification) below)

They matter because:

- **Enhanced stability** — resistant to exopeptidases; survive enological processing and acidic wine pH
- **Metal chelation** — donor atoms in cyclic scaffolds (His, Cys, Asp, Glu, Tyr) can coordinate Fe²⁺/Cu²⁺/Zn²⁺, relevant to the antioxidant and Fenton-inhibitory activity of wine lees fractions
- **SO₂ alternative potential** — metal chelation + radical scavenging from a single stable cyclic scaffold supports the PROPEPT research hypothesis
- **CRISPR engineering target** — defined cyclic scaffolds with predicted bioactivity are prime candidates for CRISPR-directed overproduction in engineered yeast

By default the pipeline searches **2–9 residues** within a **≤ 1300 Da mass window** (adjustable with `--min_aa`, `--max_aa` and `--mass_max`), including all known biologically active diketopiperazines, cyclic tripeptides, and tetrapeptides from yeast metabolism.

---

## 🧬 Pipeline Architecture

```mermaid
graph TD
    A[Bruker timsTOF\nsample.d] --> B[alphatims\nTimsTOF loader]
    B --> C[index_precursors\nDDA MS2 extraction]

    C --> D[MS1 mass filter\nneutral mass ≤ 1300 Da\nno +H₂O cyclic rule]
    D --> E[compositions_for_mass\nbranch-and-bound AA search]

    E --> F[all_permutations\nunique cyclic sequences]
    F --> G[score_spectrum_vs_cyclic]

    G --> G1[bn ions all rotations\nweight 0.35]
    G --> G2[residue loss ions\n–AA from ring opening\nweight 0.25]
    G --> G3[intensity score\nweight 0.20]
    G --> G4[y1 absence\nno C-terminus\nweight 0.10]
    G --> G5[immonium ions\nweight 0.10]

    G1 & G2 & G3 & G4 & G5 --> H[composite score\nconfidence tier]

    H --> HT[classify_topology\nhomodetic vs. mass-degenerate\nheterodetic hypotheses]

    C --> D2[MS1 mass filter\n-2H disulfide rule\n≥2 Cys required]
    D2 --> E2[compositions_for_mass\ntarget = neutral -H2O+2H]
    E2 --> F2[linear permutations\nnot rotation-deduped]
    F2 --> G6[score_spectrum_vs_disulfide_cyclic\nb/y ions + intensity + immonium]

    HT --> I{score ≥ threshold?}
    G6 --> I
    I -->|No| J[discard]
    I -->|Yes| K[candidate retained\nhomodetic or heterodetic]

    K --> S1[generate_decoys\nsame-composition shuffles\ntarget-decoy competition]
    S1 --> S2[global decoy pool\nempirical p-value]
    S2 --> S3[BH-FDR correction\nStorey q-value\nHotelling T² / F-stat]
    S3 --> S4{rejected_BH?\nq ≤ α?}
    S4 -->|No| S5[flag: not significant]
    S4 -->|Yes| L

    K --> L[ETKDGv3 embedding\nn_embed conformers]
    L --> M1[MMFF94 minimize all]
    M1 --> M2[energy window filter\n≤ kt_window × kT 298K]
    M2 --> M3[RMSD diversity filter\n> rmsd_thresh Å]
    M3 --> M4[GFN2-xTB refinement\nL-BFGS analytic gradients\ntblite optional]
    M4 --> N[PDB per conformer\nranked by xTB energy\nBoltzmann weights]

    K --> O[predict_chelation\nrule-based donor atoms]
    O --> O1[His Nε2 / Cys S\nhigh-affinity donors]
    O --> O2[Asp/Glu COO⁻\nmid-affinity donors]
    O --> O3[Tyr OH / backbone C=O\nweaker donors]
    O1 & O2 & O3 --> P[chelation scores Fe Cu Zn\nchelate ring sizes\nFenton risk flag]

    N & P & S3 --> Q[(output/)]
    Q --> R[cyclic_candidates.tsv]
    Q --> T[unique_cyclic_sequences.tsv]
    Q --> U[statistical_report.tsv]
    Q --> V[chelation_report.tsv]
    Q --> W[bn_ions_detail.tsv]
    Q --> X[pdb_structures/]
    Q --> Y[conformer_detail.tsv]
    Q --> Z[cyclic_candidates.fasta]
```

---

## ⚡ Quick start
**Interactive demo:** [`WineCycloPep_example.ipynb`](WineCycloPep_example.ipynb)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/314Olamda/WineCycloPep/blob/main/WineCycloPep_example.ipynb)

```bash
# 1. Clone
git clone https://github.com/314Olamda/WineCycloPep.git
cd WineCycloPep

# 2. Install dependencies
pip install alphatims scipy
# RDKit (required for 3D):
conda install -c conda-forge rdkit
# GFN2-xTB refinement (optional, strongly recommended):
pip install tblite

# 3. Run — full pipeline with xTB
python wine_cyclopep.py --d path/to/sample.d

# 4. Run — MMFF only (no xTB), fast screening
python wine_cyclopep.py --d path/to/sample.d --no_xtb

# 5. Quick test on first 500 spectra
python wine_cyclopep.py --d path/to/sample.d --max_spectra 500
```

No Bruker SDK licence required. The pipeline reads `.d` folders via **alphatims** (open source, Mann Labs).

---

## ⚙️ Configuration

All parameters are adjustable via CLI flags:

```bash
python wine_cyclopep.py \
    --d           sample.d       \  # Bruker .d folder (required)
    --min_aa      2              \  # minimum residues (default 2)
    --max_aa      9              \  # maximum residues (default 9)
    --mass_max    1300.0         \  # hard Da ceiling (default 1300)
    --tol         0.02           \  # fragment mass tolerance, Da
    --min_score   0.10           \  # minimum composite score to report
    --centroid    3              \  # MS2 centroiding window
    --top_peaks   50             \  # most abundant MS2 peaks per spectrum
    --max_perms   200            \  # max permutations per composition
    --allowed_aa  GAILVFWM       \  # restrict AA alphabet (optional)
    --hints       VAAG,GGF,IAA  \  # sequences to prioritize (optional)
    --n_embed     200            \  # conformers to embed (more = better sampling)
    --kt_window   2.0            \  # energy window in × kT(298K) for selection
    --rmsd_thresh 0.5            \  # min RMSD Å between selected conformers
    --no_xtb                     \  # skip GFN2-xTB refinement
    --metals      Fe,Cu,Zn       \  # metals for chelation prediction
    --n_decoys    100            \  # decoy shuffles per candidate (FDR)
    --fdr_alpha   0.05              # FDR significance threshold
```

> **Heterodetic (disulfide) search:** the mzML entry point (`wine_cyclopep_mzml.py`) and the Streamlit app also run a second search branch for disulfide-bridged cyclic peptides by default — pass `--no_disulfide` (CLI) or untick the sidebar checkbox (app) to search homodetic only, roughly halving runtime. See [Homodetic vs. heterodetic classification](#-homodetic-vs-heterodetic-classification).

---

## 🔍 Cyclic peptide detection — the MS signature

Linear and cyclic peptides of the same composition have **identical nominal mass at MS1 level** — the distinction is entirely in the fragmentation pattern. The pipeline uses five orthogonal criteria:

### 1. MS1 mass filter — the −H₂O rule

A cyclic (head-to-tail) peptide has no free N- or C-terminus. The intramolecular amide bond eliminates one water molecule, so:

```
M_cyclic = Σ residue masses          (no +18.011 Da)
M_linear = Σ residue masses + 18.011 Da
```

Every precursor neutral mass is checked against the sum of residue masses (no +H₂O) within `--tol` Da tolerance, capped at `--mass_max` Da.

### 2. Residue-loss ions (diagnostic, weight 0.25)

The first fragmentation step from a cyclic [M+H]⁺ opens the ring by ejecting one residue:

```
[M+H]⁺  →  [M+H − residue_mass_AA]⁺  +  AA (neutral)
```

For cyclo(Ile-Ala-Ala) [M+H]⁺ = 256.17:

| Ion | m/z |
|-----|-----|
| loss of A (71.04) | 185.13 |
| loss of I (113.08) | 143.08 |

### 3. bₙ ions from all ring-opening positions (weight 0.35)

A cyclic peptide with *n* residues has *n* possible ring-opening sites, each generating a distinct b-ion ladder. Linear peptides produce a **single** b-ion series; cyclic peptides produce **overlapping ladders from multiple start positions** — the most reliable diagnostic.

For cyclo(IAA): 3 rotations × 2 bₙ ions = 6 unique fragment masses, vs. 2 b ions for linear IAA.

### 4. Absence of y₁ ions (weight 0.10)

A linear peptide always produces a strong y₁ ion (C-terminal residue + H₂O + H). Cyclic peptides have no C-terminus, so y₁ ions are absent or very weak.

### 5. Immonium ions (weight 0.10)

Residue-specific immonium ions (residue_mass − CO + H) confirm composition and are present in both linear and cyclic peptides — used for residue validation rather than cyclicity per se.

### Composite score and confidence tiers

```
composite = 0.35 × bn_coverage + 0.25 × loss_coverage +
            0.20 × intensity_score + 0.10 × y1_absence +
            0.10 × immonium_score
```

| Score | Tier | Interpretation |
|-------|------|----------------|
| ≥ 0.60 | **HIGH** | Strong cyclic evidence; recommended for experimental confirmation |
| 0.35–0.59 | **MEDIUM** | Probable cyclic; validate with CycloBranch or authentic standard |
| 0.15–0.34 | **LOW** | Possible; may be linear isomer or chimeric spectrum |
| < 0.15 | VERY_LOW | Discard or review manually |

---

## 🔗 Homodetic vs. heterodetic classification

The −H₂O MS1 rule above is shared by **more than one bond chemistry** — the pipeline now makes that explicit instead of silently reporting every hit as "head-to-tail cyclic" (`cyclic_topology.py`, imported by `cyclopep_core.py`).

### Two families, by ring-closure mass

| Family | Bond chemistry | Mass rule | Search behaviour |
|--------|----------------|-----------|-------------------|
| **Homodetic** | Backbone α-amide only, head-to-tail | `Σ residues` (−H₂O) | Existing search (unchanged) |
| **Heterodetic — mass-degenerate** | Side-chain lactam (Lys↔Asp/Glu), thioether/lanthionine (Ser/Thr + Cys), depsipeptide/ester (Ser/Thr-OH esterified) | `Σ residues` (−H₂O, **identical** to homodetic) | Not separately searched — flagged as *plausible alternative hypotheses* on every homodetic-mass hit whose composition supports the required residues |
| **Heterodetic — mass-distinct** | Disulfide bridge (Cys–S–S–Cys) | `Σ residues + H₂O − 2H` | **New, independent search branch** at a different MS1 target — invisible to the homodetic search entirely |
| **Heterodetic — bicyclic** | Backbone head-to-tail **+** disulfide simultaneously (malformin A-type) | `Σ residues − 2H` | Tested against the disulfide branch's observed mass |

The mass-degenerate group is a genuine ambiguity, not a gap: a lactam bond and an ester bond both eliminate exactly one H₂O, so MS1 (and even the bn-ion/loss-ion fragmentation model, which only tests *where* the ring opens, not *what kind* of bond closed it) cannot distinguish them. Every candidate in `cyclic_candidates.tsv` / `unique_cyclic_sequences.tsv` therefore carries a **`topology`** column listing every structurally-plausible hypothesis for that composition, e.g.:

```
homodetic_head_to_tail; heterodetic_side_chain_lactam(*); heterodetic_depsipeptide_ester(*)
```

`(*)` marks a hypothesis with a caveat (see `bn_ions_detail.tsv`'s companion in-memory `_topology_hypotheses` list for the caveat text, or read `cyclic_topology.classify_topology()` directly). Structural feasibility, not just mass, gates which labels appear — e.g. `heterodetic_side_chain_lactam` only appears if the composition contains both a Lys and an Asp/Glu.

### The new disulfide search branch

Peptides cyclized **solely** by a Cys–Cys disulfide bridge (oxidative, `−2H`, not a condensation) sit at a mass the homodetic search never targets — before this feature, they would neither be found nor mislabeled; they simply fell outside the search space. `find_disulfide_cyclic_candidates()` runs a second, independent pass:

1. Composition search at the shifted target mass (`neutral − (H₂O − 2H)`), restricted to compositions with ≥2 Cys
2. Fragment scoring against a **linear b/y-ion ladder**, not the rotationally-symmetric bn-ion model — a disulfide-only-cyclized peptide has a fixed N-/C-terminus, unlike a true head-to-tail ring, so it fragments like an open-chain peptide
3. Composite score = `0.45 × by_coverage + 0.35 × intensity_score + 0.20 × immonium_score` — deliberately 3 dimensions rather than 5: no diagnostic disulfide-specific loss ion is included, because its exact mass shift depends on which cleavage mechanism dominates and isn't confidently pinned down in this codebase yet (same "flag uncertainty rather than fabricate a weight" practice applied to the homodetic composite score's own design-decision weights)

Results from both branches share the same FDR statistics, TSV writer, and FASTA export; `bn_ions_detail.tsv` reports `bn_cyclic`/`loss_*` rows for homodetic hits and `b1…bn`/`y1…yn` rows for disulfide hits, matching the fragmentation model each was actually scored against.

### What this does *not* yet do

- **Bridge-position localization** — for the mass-degenerate group, the pipeline confirms a lactam/thioether/ester bond is *composition-plausible*, not *which two residues* it connects. Localizing this is a combinatorial search over candidate residue pairs and is left as a documented follow-on.
- **3D structures for heterodetic topologies** — `build_disulfide_smiles()` builds a real disulfide-bridged SMILES (2-Cys case only; wired into `write_all_outputs` but not yet through the ETKDGv3/MMFF/xTB embedding pipeline — `conformer_log.tsv` reports `status = skipped_3d_disulfide_not_yet_wired` for these rows). Side-chain lactam / thioether / ester structures have no SMILES builder yet at all.
- **Depsipeptide is caveat-only** — always mass-identical to an amide bond; disambiguating it needs MS2 evidence (ester C–O bonds fragment more readily than amide C–N) that isn't scored here.

---

## 📊 Statistical validation — FDR, F-statistic, q-value

A composite score alone has no null distribution — a score of 0.40 on a tripeptide means something very different to 0.40 on a nonapeptide. The statistical validation module provides a rigorous framework adapted from target-decoy competition in shotgun proteomics (Elias & Gygi 2007).

### Target-decoy competition

For each candidate sequence, the **same MS2 spectrum** is rescored against shuffled sequences of identical amino acid composition (same mass → same MS1 filter behaviour). These decoys define the null: how high can scores reach purely by chance at this composition and spectrum complexity?

Decoy sequences are generated by permuting residue order, excluding all cyclic rotations of the original. For short sequences (< 4 residues) with few unique permutations, isobaric substitution is used (I↔L, which share monoisotopic mass 113.084 Da). All decoy scores are pooled into a **global null distribution**, mirroring the standard proteomics approach and solving the degeneracy problem for short peptides.

### Empirical p-value

```
p_i = (|{decoy scores ≥ target_score_i}| + 1) / (N_decoys + 1)
```

The +1 Laplace pseudocount prevents p = 0 for extreme scores not represented in the decoy pool, yielding a conservative estimate. If fewer than 20 decoys were available for a candidate, `stat_note = low_decoy_count` is set and the p-value should be interpreted with caution; the global pool p-value remains valid.

### Benjamini-Hochberg FDR correction

The standard step-up procedure (Benjamini & Hochberg 1995) controls the expected proportion of false discoveries among all rejected null hypotheses. Assumes independence or positive regression dependency (PRDS) between tests — satisfied here because all candidates are scored against the same global decoy pool.

```
Reject H₀_i  if  p_(i) ≤ (i/m) × α
```

BH-adjusted p-values and a `rejected_BH` boolean are reported per candidate.

### Storey q-value

The Storey & Tibshirani (2003) q-value extends BH by estimating π₀ — the proportion of truly null hypotheses — from the tail of the p-value distribution. When many candidates are real signals (π₀ < 1), the q-value is less conservative than BH and provides better power. The π₀ estimate is reported in `statistical_report.tsv`.

```
q_i = π₀ × m × p_(i) / i      (with step-up monotone enforcement)
```

**Use `q_storey` as your primary reporting metric in publications** — it is the direct analogue of the FDR reported in proteomics papers.

### Hotelling T² / F-statistic (multivariate)

Tests whether the **5-dimensional score vector** (all scoring dimensions jointly) separates targets from the global decoy pool:

```
H₀: μ_target = μ_decoy   (in 5D score space)

T² = (n₁n₂)/(n₁+n₂) × (μ₁−μ₂)ᵀ Sₚ⁻¹ (μ₁−μ₂)

F = T² × (n₁+n₂−p−1) / ((n₁+n₂−2) × p)  ~  F(p, n₁+n₂−p−1)
```

This answers the question: "do the five criteria *jointly* discriminate cyclic peptides from the null, beyond what any single criterion achieves?" A significant F-statistic validates the scoring function itself, not just individual candidates.

Per-dimension Mann-Whitney U tests (non-parametric, one-tailed) with BH correction are also reported in `statistical_report.tsv`, identifying which scoring dimensions contribute most to the separation.

### Statistical outputs per candidate

| Column | Content |
|--------|---------|
| `p_value_empirical` | One-tailed empirical p-value against global decoy pool |
| `p_adj_BH` | Benjamini-Hochberg adjusted p-value |
| `q_storey` | Storey q-value (use this for publication reporting) |
| `rejected_BH` | Boolean — significant at `--fdr_alpha` after BH correction |
| `n_decoys_in_pool` | Size of the global decoy pool used |
| `stat_note` | `ok` or `low_decoy_count` |

---

## 🧱 3D conformer generation — statistical selection + GFN2-xTB

Conformers are not selected by rank. The pipeline uses a three-stage physically motivated approach that retains every conformer that is **thermodynamically relevant** and **structurally distinct**.

### Stage 1 — Embedding

Head-to-tail cyclic SMILES are built from sequence (stereocentres at Cα as `[C@@H]`). ETKDGv3 generates `--n_embed` starting geometries using experimentally derived torsion preferences and macrocycle torsion parameters (enabled automatically for rings ≥ 8 residues).

### Stage 2 — MMFF94 minimization of all embeddings

Every conformer is minimized with MMFF94 (fallback: UFF). This provides the energy surface for the statistical selection step.

### Stage 3 — Statistical conformer selection

**Energy window filter:** retain conformers within `--kt_window × kT(298K)` of the global minimum.

```
keep  if  E_i  ≤  E_min + kt_window × 0.593 kcal/mol
```

At the default of 2.0 kT, this retains ~87% of the Boltzmann equilibrium population at room temperature. Conformers outside this window contribute < 13% to the partition function and are thermodynamically negligible. Changing `--kt_window` shifts the stringency: 1 kT (strict, ~63% population), 5 kT (permissive, ~99%).

**RMSD diversity filter:** within the energy-selected pool, discard any conformer with heavy-atom RMSD < `--rmsd_thresh` Å to an already-kept conformer. This removes structurally redundant frames while preserving genuine ring puckers, cis/trans amide isomers, and sidechain rotamers.

**Boltzmann weights** are computed for all retained conformers and reported in `conformer_detail.tsv`.

### Stage 4 — GFN2-xTB refinement (optional, strongly recommended)

Each selected MMFF conformer is re-optimized with **GFN2-xTB** (Bannwarth et al. 2019) using L-BFGS with analytic gradients via `tblite` + `scipy`. Typically converges in 15–30 gradient evaluations (0.2–2 s per conformer depending on ring size).

GFN2-xTB captures hydrogen bonding geometry, correct amide planarity, and intramolecular electrostatics — all significant limitations of MMFF94 for polar cyclic peptides — at approximately 1/1000 the cost of DFT.

The conformer ensemble is re-ranked by xTB energy after refinement. `xTB_delta_e` gives the energy gap from the xTB global minimum.

### Reliability by ring size

| Ring size | MMFF94 | + GFN2-xTB | Notes |
|-----------|--------|------------|-------|
| 2–4 aa (DKPs, 6–12 membered) | ✅ Good | ✅ Excellent | MMFF94 and xTB both well-validated for small rings |
| 5–7 aa (15–21 membered) | 🟡 Moderate | ✅ Good | xTB captures H-bond network that MMFF misses |
| 8–9 aa (24–27 membered) | ⚠️ Lower | 🟡 Moderate | Consider explicit-solvent MD for publication-grade structures |

Proline-containing sequences are flagged (`status = proline`) — the pyrrolidine ring requires a separate SMILES strategy and is not modelled in the current version.

### Visualisation

```bash
# All conformers of one candidate in PyMOL
pymol output/pdb_structures/cyclo_VAAG/*.pdb

# Colour by Boltzmann weight rank
# conf01 = global minimum, conf02 next, etc.

# ChimeraX
chimerax output/pdb_structures/
```

---

## ⚗️ Metal chelation prediction

Metal chelation by cyclic peptides is relevant to:
- **Antioxidant activity** — Fe²⁺/Cu²⁺ chelation prevents Fenton reaction (H₂O₂ + Fe²⁺ → •OH)
- **SO₂ alternative activity** — metal sequestration reduces oxidation catalysis in wine
- **Antifungal mechanism** — zinc chelation disrupts fungal metalloenzymes

The pipeline applies a **rule-based donor atom score** that does not require docking or quantum chemistry. It mirrors established coordination chemistry literature for short peptides:

### Donor atom scoring table

| Residue | Atom | Donor type | Fe²⁺ | Cu²⁺ | Zn²⁺ |
|---------|------|-----------|------|------|------|
| His | Nε2 (imidazole) | N-donor | ++ | +++ | +++ |
| Cys | S (thiol) | S-donor | + | +++ | ++ |
| Asp/Glu | COO⁻ (carboxylate) | O-donor | ++ | + | + |
| Tyr | OH (phenol) | O-donor | + | ++ | + |
| Asn/Gln | C=O (amide) | O-donor | + | + | — |
| backbone | C=O (peptide) | O-donor | + | + | — |

**Scoring:**
- Each donor atom contributes a weighted score per metal following the Irving-Williams series
- Geometric feasibility bonus: ≥ 2 donor atoms within ≤ 3 residues of each other → favourable chelate ring formation
- 5- and 6-membered chelate rings score higher than 4- or 7-membered
- `fenton_risk_reduction = True` when both Fe²⁺ and Cu²⁺ scores ≥ 0.35

**Topology-aware donor distance:** "≤ 3 residues of each other" is measured differently depending on the candidate's actual backbone connectivity, not assumed to always be a closed ring. For homodetic head-to-tail candidates (and the mass-degenerate side-chain lactam/thioether/depsipeptide hypotheses, which still close some ring around the full sequence), donor distance wraps around the ring as before. For `heterodetic_disulfide_bridge` candidates specifically — linear backbone, free N-/C-termini, cyclized only by a side S-S bridge — donor distance is measured linearly along the sequence instead, since positions 1 and *n* are not backbone-adjacent there. `chelation_report.tsv` carries a `topology` column so this is traceable per row.

**Unmodeled metals are flagged, not silently scored zero:** `CHELATION_WEIGHTS` only has donor-strength entries for Fe²⁺/Cu²⁺/Zn²⁺. Requesting `--metals` outside that set (e.g. Mn, Ca) no longer produces a real-looking `chelation_score = 0.0` — those columns are `None`/blank, `chelation_tier` reads `NOT_MODELED` if every requested metal is unmodeled, and a run-level warning names the unmodeled metal(s) once rather than per candidate. Extend `CHELATION_WEIGHTS` in `wine_cyclopep.py` to add real support for another metal.

**Important note:** these are *predicted* values based on residue composition and ring geometry. Experimental confirmation requires ITC, EPR, or UV-Vis metal titration assays.

---

## 🧪 Cu(II) docking + binding energy (opt-in, `--dock_copper`)

The chelation scores above are a fast heuristic — donor weights and sequence proximity, no actual geometry. `--dock_copper` adds a real step beyond that: an actual 3D Cu²⁺-peptide complex, geometry-optimized with GFN2-xTB, giving a genuine binding energy (ΔE) and post-optimization Cu-donor distances — not for every candidate, but for those the cheap heuristic already flags as plausible.

**Method:**
1. Build the candidate with an RDKit atom-map tag on its actual donor atom (not just "this residue" — the specific imidazole N, thiol S, carboxylate O, etc.), so its 3D position is recoverable after embedding.
2. Embed + MMFF-minimize a small conformer set, optimize the free peptide alone with GFN2-xTB (charge 0, uhf 0).
3. Place Cu²⁺ near the centroid of "strong" Cu donors (same ≥ 1.5 threshold the heuristic uses), then optimize the **whole complex** unconstrained with GFN2-xTB at charge +2, uhf 1 (d⁹, S = ½ — one unpaired electron).
4. Single-point isolated Cu²⁺ energy, same charge/uhf.
5. `delta_e_kcal = E(complex) − E(peptide) − E(Cu²⁺)` — same subtractive form as Eq. 2 in Da-yang et al. 2023, for a directly *comparable quantity*, though not a comparable *method* (see below).

**Pre-filtering (why this isn't run on every candidate):** gated by `--dock_copper_min_score` (default 0.30) against the heuristic `chelation_score_Cu` already computed for free. Docking a candidate the heuristic already flags as a poor Cu binder wastes real compute for no ranking value. `--dock_copper_max_candidates` caps a run for a quick timing check before committing to a full batch.

**Cost — empirically measured during development, not estimated:** a 4-residue test peptide took ~8 s for the free-peptide optimization and ~28–60 s for the Cu complex (reduced step budget; a full run at the default 250-step budget will take longer). Expect **roughly 1–5+ minutes per candidate**, scaling up for larger rings. Check how many candidates clear your `--dock_copper_min_score` threshold before running a large batch unattended.

**Real limitations — read before ranking on `delta_e_kcal` alone:**
- **GFN2-xTB is semi-empirical, not DFT.** Its accuracy for open-shell 3d transition-metal coordination is genuinely rougher than the B3LYP/M06-2X calculations in Da-yang et al. 2023 / García-Raso et al. 2001 (hours of DFT compute per structure vs. minutes here). Treat `delta_e_kcal` as a fast triage/ranking signal across your own candidate pool, not a publication-grade binding energy comparable in absolute terms to those papers.
- **No deprotonation modeling.** The free peptide is built at standard, non-deprotonated protonation. Real Cu²⁺ coordination to a carboxylate or amide often involves deprotonation — not modeled here. Deliberate scope limit, not an oversight.
- **Single starting geometry.** Only one Cu placement (near the strong-donor centroid) is tried per candidate. A genuinely different, non-obvious binding mode could be missed.
- **SCF convergence can fail** for open-shell Cu²⁺ systems (encountered directly during development, not a hypothetical) — reported as `status = scf_failed`, not silently retried or hidden.
- **Always check the `converged` column before trusting a row.** An unconverged optimization (hit the step budget without meeting the gradient tolerance) can leave Cu geometrically adrift rather than in a real coordination pocket — a `converged = False` row's `delta_e_kcal` and distances should be treated with real skepticism, not taken at face value.

`cu_binding_report.tsv`: `sequence`, `topology`, `chelation_score_Cu_heuristic`, `status`, `delta_e_kcal`, `converged`, `cu_donor_distances` (per-donor, Å), `wall_time_s`.

---

## 📦 Output files

| File | Content |
|------|---------|
| `cyclic_candidates.tsv` | All candidates per spectrum: RT, m/z, charge, neutral mass, 1/K₀, sequence, **topology** (homodetic/heterodetic hypotheses), all score dimensions, confidence, p-value, BH p-adj, q-value |
| `unique_cyclic_sequences.tsv` | Best hit per canonical cyclic sequence with full statistical annotation, incl. `topology` |
| `statistical_report.tsv` | Global statistics: T², F(df1,df2), p-value, π₀, n_rejected, decoy pool metrics, per-dimension Mann-Whitney U + BH |
| `chelation_report.tsv` | Per-sequence chelation scores (Fe/Cu/Zn), donor atoms, chelate ring sizes, Fenton flag, **topology** (drives the donor-distance model used), **unmodeled_metals** (any requested metal not in `MODELED_METALS`) |
| `cu_binding_report.tsv` *(opt-in, `--dock_copper`)* | Real GFN2-xTB Cu²⁺ binding energy + donor distances for candidates passing the heuristic pre-filter |
| `bn_ions_detail.tsv` | Per-ion table for top 50 candidates of each branch: `bn_cyclic`/`loss_*` rows (homodetic fragmentation model) or `b1…bn`/`y1…yn` rows (disulfide branch's linear b/y model) — theoretical vs observed m/z, Δ Da, matched flag |
| `pdb_structures/cyclo_<SEQ>/` | Subdirectory per sequence; one PDB per retained conformer (`conf01.pdb` = global minimum). Not yet populated for disulfide-topology hits — see `conformer_log.tsv`'s `status` column |
| `conformer_log.tsv` | Per-sequence summary: n_embedded, n_selected, global min energy, xTB status; `status = skipped_3d_disulfide_not_yet_wired` for disulfide-topology candidates |
| `conformer_detail.tsv` | Per-conformer: MMFF energy, xTB energy, ΔE, Boltzmann weight, convergence |
| `cyclic_candidates.fasta` | FASTA of unique sequences → feed into ColabFold / ESMFold |
| `pipeline_summary.txt` | Run statistics, confidence and FDR distribution, **topology breakdown**, top 10 table |

---

## 🗂️ Related dataset

Giménez-Gil, P. (2026). *Short non-tryptic peptides from wine lees: raw LC-MS/MS data and blind query set for de novo sequencing benchmarking.* Zenodo. [10.5281/zenodo.24541352](https://doi.org/10.5281/zenodo.24541352) (this DOI always points to the latest version).

The record is public, but its files are **restricted**. To ask for access, contact the author (see [Author](#-author)) and say briefly what you want to use them for. You do not need the dataset to try the pipeline: the example notebook uses synthetic data.

---

## 🔗 Series & related resources

- **Step 1:** [WinePeptidome](https://github.com/314Olamda/WinePeptidome) — UniProt retrieval pipeline
- **Step 2:** [WineStructure](https://github.com/314Olamda/WineStructure) — AlphaFold 3D structures + pLDDT
- [alphatims](https://github.com/MannLabs/alphatims) — Bruker `.d` file reader (Mann Labs)
- [tblite](https://github.com/tblite/tblite) — GFN2-xTB Python interface (Grimme group)
- [CycloBranch](https://ms.biomed.cas.cz/cyclobranch/) — MS-based cyclic peptide sequencing for experimental validation
- [GNPS molecular networking](https://gnps.ucsd.edu/) — downstream spectral annotation and dereplication
- [RDKit](https://www.rdkit.org/) — cheminformatics for SMILES building and conformer generation
- [ColabFold](https://github.com/sokrypton/ColabFold) — structure prediction for novel sequences from `cyclic_candidates.fasta`
- [reLees project](https://relees.uniwa.gr) — wine lees circular economy research

---

## 📄 Citation

```bibtex
@software{gimenez_gil_wine_cyclopep_2025,
  author  = {Giménez-Gil, Pol},
  title   = {Wine CycloPep: De novo Cyclic Peptide Discovery from Bruker timsTOF PASEF},
  year    = {2025},
  url     = {https://github.com/314Olamda/WineCycloPep},
  orcid   = {0000-0002-7720-3733},
  note    = {Step 3 of the Wine Peptidome series.
             Step 1: github.com/314Olamda/WinePeptidome
             Step 2: github.com/314Olamda/WineStructure}
}
```

---

## 👤 Author

**Pol Giménez-Gil**, PhD
Postdoctoral Researcher — ISVV, Université de Bordeaux
Scopus ID: 57219336109 · ORCID: [0000-0002-7720-3733](https://orcid.org/0000-0002-7720-3733)
ResearchGate: [Pol_Gimenez2](https://www.researchgate.net/profile/Pol_Gimenez2)

---

## 📜 License

MIT — see [LICENSE](LICENSE)

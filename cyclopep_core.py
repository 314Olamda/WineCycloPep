#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cyclopep_core.py — instrument-agnostic analysis engine for Wine CycloPep
══════════════════════════════════════════════════════════════════════════════
This module contains the part of the original wine_cyclopep.py pipeline that
does NOT depend on Bruker/alphatims: candidate search, target-decoy FDR
statistics, metal chelation prediction, 3D conformer generation, and output
file writing.

It is imported by:
  - wine_cyclopep.py         (Bruker .d, via alphatims)   [unchanged, original]
  - wine_cyclopep_mzml.py    (mzML — Thermo .raw / any vendor, after conversion)
  - streamlit_app.py         (web UI, either input type)

Contract for the spectrum iterator consumed by `find_cyclic_candidates`:
Each item must be a dict with keys:
    idx           int    — 1-based spectrum index (unique per spectrum)
    rt_s          float  — retention time, seconds
    precursor_mz  float  — precursor m/z (monoisotopic if available)
    charge        int    — precursor charge state (use 1 if unknown)
    mobility      float  — ion mobility (1/K0) if available, else 0.0
    mz_array      np.ndarray  — MS2 fragment m/z values
    int_array     np.ndarray  — MS2 fragment intensities (same length)

Nothing in this module imports alphatims or pyteomics — it only needs numpy,
and RDKit/tblite optionally for the 3D conformer stage.

Author : Pol Giménez-Gil — ISVV, Université de Bordeaux
"""

from __future__ import annotations

import csv
import logging
import time
from pathlib import Path
from collections import defaultdict
from typing import Iterable, Iterator

import numpy as np

# ── Pure functions reused from the original Bruker pipeline ──────────────────
# wine_cyclopep.py only executes side effects under `if __name__ == "__main__"`,
# so importing it here is safe and does not require alphatims to be installed
# (HAS_ALPHATIMS / HAS_RDKIT are just booleans that degrade gracefully).
from wine_cyclopep import (
    PROTON,
    RESIDUE_MASS,
    HAS_RDKIT,
    HAS_XTB,
    precursor_neutral,
    compositions_for_mass,
    all_permutations,
    score_spectrum_vs_cyclic,
    confidence_tier,
    canonical_cyclic,
    cyclic_neutral_mass,
    bn_ions_all_rotations,
    residue_loss_ions,
    run_statistics,
    predict_chelation,
    dock_copper_binding,
    generate_conformers,
    MODELED_METALS,
)
from cyclic_topology import (
    classify_topology,
    topology_summary_string,
    find_disulfide_cyclic_candidates,
    build_disulfide_smiles,
    _linear_by_ions,
)

log = logging.getLogger("cyclopep_core")


# ══════════════════════════════════════════════════════════════════════════════
#  CANDIDATE SEARCH  (format-agnostic — works on any spectrum iterator)
# ══════════════════════════════════════════════════════════════════════════════

def find_cyclic_candidates(
    spectra: Iterable[dict],
    *,
    min_aa: int = 2,
    max_aa: int = 9,
    mass_max: float = 1300.0,
    tol: float = 0.02,
    min_score: float = 0.10,
    max_perms: int = 200,
    allowed_aa: str | None = None,
    hint_sequences: list[str] | None = None,
    max_spectra: int | None = None,
    progress_cb=None,
) -> tuple[list[dict], dict[str, list], int, int]:
    """
    Runs the cyclic-peptide MS1/MS2 scoring search over a generic spectrum
    iterator. Identical scoring logic to wine_cyclopep.py's inner loop.

    progress_cb, if given, is called as progress_cb(n_done, n_total_est) —
    useful for a Streamlit progress bar. n_total_est may be None if unknown
    (e.g. streaming mzML) so callers should handle that.

    Returns: (all_candidates, seen_canonical, n_spectra_seen, n_searched)
    """
    hint_sequences = hint_sequences or []
    all_candidates: list[dict] = []
    seen_canonical: dict[str, list] = defaultdict(list)
    n_searched = 0
    n_spectra_seen = 0

    mass_min = RESIDUE_MASS["G"] * min_aa
    mass_ceiling = min(mass_max, RESIDUE_MASS["W"] * max_aa)

    for spec in spectra:
        n_spectra_seen += 1
        if max_spectra and n_spectra_seen > max_spectra:
            break
        if progress_cb:
            progress_cb(n_spectra_seen, max_spectra)

        mz_slice = np.asarray(spec["mz_array"], dtype=float)
        int_slice = np.asarray(spec["int_array"], dtype=float)
        if len(mz_slice) < 3:
            continue

        mono_mz = float(spec["precursor_mz"])
        charge = int(spec.get("charge") or 1)
        rt_s = float(spec.get("rt_s", 0.0))
        mob_val = float(spec.get("mobility", 0.0))
        idx = spec.get("idx", n_spectra_seen)

        neutral = precursor_neutral(mono_mz, charge)
        if not (mass_min <= neutral <= mass_ceiling):
            continue
        n_searched += 1

        compositions = compositions_for_mass(
            target_mass=neutral, n_min=min_aa, n_max=max_aa,
            tol=tol, allowed_aa=allowed_aa,
        )
        if not compositions:
            continue

        best_score = 0.0
        best_hit = None
        for comp in compositions:
            seqs = all_permutations(comp)
            priority = [s for s in seqs if s in hint_sequences]
            rest = [s for s in seqs if s not in hint_sequences]
            ordered = (priority + rest)[:max_perms]

            for seq in ordered:
                sc = score_spectrum_vs_cyclic(mz_slice, int_slice, seq, tol=tol)
                if sc["composite"] > best_score:
                    best_score = sc["composite"]
                    best_hit = {
                        "spectrum_idx": idx,
                        "rt_s": round(rt_s, 2),
                        "rt_min": round(rt_s / 60, 3),
                        "precursor_mz": round(mono_mz, 5),
                        "charge": charge,
                        "neutral_mass": round(neutral, 5),
                        "ion_mobility": round(mob_val, 4),
                        "sequence": seq,
                        "composition": "".join(sorted(seq)),
                        "n_residues": len(seq),
                        "theo_cyclic_mass": round(cyclic_neutral_mass(seq), 5),
                        "mass_error_da": round(neutral - cyclic_neutral_mass(seq), 5),
                        "mass_error_ppm": round(
                            (neutral - cyclic_neutral_mass(seq)) / cyclic_neutral_mass(seq) * 1e6, 2
                        ),
                        **sc,
                        "confidence": confidence_tier(sc["composite"]),
                        "n_fragments": len(mz_slice),
                    }

        if best_hit and best_score >= min_score:
            can_key = canonical_cyclic(best_hit["sequence"])
            best_hit["canonical_key"] = can_key
            # This search branch only ever tests the -H2O mass model, which
            # is shared by homodetic head-to-tail AND several heterodetic
            # topologies (side-chain lactam, thioether/lanthionine, ester) —
            # see cyclic_topology.py's module docstring. Attach every
            # structurally-plausible hypothesis rather than assuming
            # head-to-tail just because that's what this branch searches for.
            # Use the same mass tolerance as the composition search itself —
            # classify_topology's own default (0.01) is tighter than the
            # user-configurable search tol and would otherwise mislabel
            # borderline-but-legitimate hits as "unclassified".
            topo_hyps = classify_topology(best_hit["sequence"], best_hit["neutral_mass"], tol_da=tol)
            best_hit["_topology_hypotheses"] = topo_hyps  # non-scalar; kept out of TSV like _mz/_int
            best_hit["topology"] = topology_summary_string(topo_hyps)
            best_hit["_mz"] = mz_slice.copy()
            best_hit["_int"] = int_slice.copy()
            all_candidates.append(best_hit)
            seen_canonical[can_key].append(idx)

    return all_candidates, seen_canonical, n_spectra_seen, n_searched


# ══════════════════════════════════════════════════════════════════════════════
#  COMBINED SEARCH  — homodetic + heterodetic-disulfide, one pass over spectra
# ══════════════════════════════════════════════════════════════════════════════

def find_all_cyclic_candidates(
    spectra: Iterable[dict],
    *,
    min_aa: int = 2,
    max_aa: int = 9,
    mass_max: float = 1300.0,
    tol: float = 0.02,
    min_score: float = 0.10,
    max_perms: int = 200,
    allowed_aa: str | None = None,
    hint_sequences: list[str] | None = None,
    max_spectra: int | None = None,
    search_disulfide: bool = True,
    progress_cb=None,
) -> tuple[list[dict], dict[str, list], int, int]:
    """
    Runs BOTH search branches — the existing -H2O/homodetic-mass search
    (find_cyclic_candidates, which also now classifies every hit against
    the mass-degenerate heterodetic hypotheses — side-chain lactam,
    thioether, ester) AND the new -2H disulfide-only search
    (cyclic_topology.find_disulfide_cyclic_candidates), which targets a
    mass window the first branch cannot reach at all.

    `spectra` is materialized to a list once so both branches can iterate
    it independently — each yielded spectrum dict is already small (top-N
    peaks only), so this is a modest memory cost even for large runs, unlike
    holding the raw instrument file itself in memory (which nothing here
    does — see wine_cyclopep_mzml.py's streaming loader).

    Set search_disulfide=False to reproduce the exact previous behaviour
    (homodetic branch only) with zero added runtime cost.
    """
    spectra_list = list(spectra)

    homodetic_candidates, homodetic_seen, n_seen, n_searched = find_cyclic_candidates(
        spectra_list, min_aa=min_aa, max_aa=max_aa, mass_max=mass_max, tol=tol,
        min_score=min_score, max_perms=max_perms, allowed_aa=allowed_aa,
        hint_sequences=hint_sequences, max_spectra=max_spectra, progress_cb=progress_cb,
    )

    if not search_disulfide:
        return homodetic_candidates, homodetic_seen, n_seen, n_searched

    ss_candidates, ss_seen = find_disulfide_cyclic_candidates(
        spectra_list, min_aa=min_aa, max_aa=max_aa, mass_max=mass_max, tol=tol,
        min_score=min_score, max_perms=max_perms, allowed_aa=allowed_aa,
        max_spectra=max_spectra, progress_cb=None,  # progress already reported by branch 1
    )

    all_candidates = homodetic_candidates + ss_candidates
    seen_canonical: dict[str, list] = defaultdict(list)
    for d in (homodetic_seen, ss_seen):
        for k, v in d.items():
            seen_canonical[k].extend(v)

    return all_candidates, seen_canonical, n_seen, n_searched


# ══════════════════════════════════════════════════════════════════════════════
#  OUTPUT WRITING  (unified for all loaders)
# ══════════════════════════════════════════════════════════════════════════════

def write_all_outputs(
    all_candidates: list[dict],
    seen_canonical: dict[str, list],
    out_dir: Path,
    *,
    sample_name: str = "sample",
    n_spectra: int = 0,
    n_searched: int = 0,
    n_decoys: int = 100,
    fdr_alpha: float = 0.05,
    metals: str = "Fe,Cu,Zn",
    do_conformers: bool = True,
    n_embed: int = 200,
    kt_window: float = 2.0,
    rmsd_thresh: float = 0.5,
    no_xtb: bool = False,
    tol: float = 0.02,
    t0: float | None = None,
    dock_copper: bool = False,
    dock_copper_min_score: float = 0.30,
    dock_copper_max_candidates: int | None = None,
) -> dict:
    """
    Writes the same TSV/FASTA/PDB/summary outputs as the original CLI, but
    works from an already-computed candidate list (any instrument source).
    Returns a dict of {name: Path} for every file written, plus in-memory
    tables — handy for a Streamlit UI that wants to render results without
    re-reading from disk.
    """
    t0 = t0 if t0 is not None else time.time()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pdb_dir = out_dir / "pdb_structures"
    pdb_dir.mkdir(exist_ok=True)

    written: dict[str, Path] = {}
    tables: dict[str, list[dict]] = {}

    if not all_candidates:
        log.warning("No cyclic peptide candidates found — nothing to write.")
        return {"written": written, "tables": tables, "summary": "No candidates found."}

    all_candidates.sort(key=lambda x: x["composite"], reverse=True)

    # run_statistics() pops '_mz'/'_int' off each candidate (consumed for
    # decoy rescoring), so snapshot them first — needed later for bn ion detail.
    spectrum_arrays: dict[int, tuple[np.ndarray, np.ndarray]] = {
        id(c): (c["_mz"].copy(), c["_int"].copy()) for c in all_candidates
    }

    # ── FDR statistics ────────────────────────────────────────────────────
    all_candidates, global_stats = run_statistics(
        all_candidates, n_decoys_per=n_decoys, fdr_alpha=fdr_alpha,
    )

    tsv_path = out_dir / "cyclic_candidates.tsv"
    # Union of keys across BOTH search branches, not just all_candidates[0]'s
    # keys — the homodetic branch (bn_coverage, loss_coverage, y1_absence,
    # theo_cyclic_mass, topology, ...) and the disulfide branch (by_coverage,
    # theo_disulfide_mass, ...) report different scoring dimensions, since
    # they score genuinely different fragment-ion models. restval="" fills
    # whichever columns don't apply to a given row's topology.
    fields: list[str] = []
    seen_fields: set[str] = set()
    for c in all_candidates:
        for k in c.keys():
            if not k.startswith("_") and k not in seen_fields:
                seen_fields.add(k)
                fields.append(k)
    with open(tsv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(all_candidates)
    written["cyclic_candidates"] = tsv_path
    tables["cyclic_candidates"] = [{k: c.get(k, "") for k in fields} for c in all_candidates]

    stat_path = out_dir / "statistical_report.tsv"
    with open(stat_path, "w", newline="", encoding="utf-8") as f:
        w2 = csv.writer(f, delimiter="\t")
        w2.writerow(["metric", "value"])
        for k, v in global_stats.items():
            w2.writerow([k, v])
    written["statistical_report"] = stat_path
    tables["statistical_report"] = [{"metric": k, "value": v} for k, v in global_stats.items()]

    # ── Unique sequences ──────────────────────────────────────────────────
    best_per_seq: dict[str, dict] = {}
    for c in all_candidates:
        k = c["canonical_key"]
        if k not in best_per_seq or c["composite"] > best_per_seq[k]["composite"]:
            best_per_seq[k] = c

    uniq_rows = []
    for k, c in sorted(best_per_seq.items(), key=lambda x: x[1]["composite"], reverse=True):
        uniq_rows.append({
            "canonical_key": k, "best_sequence": c["sequence"],
            "topology": c.get("topology", "homodetic_head_to_tail"),
            "n_residues": c["n_residues"], "neutral_mass": c["neutral_mass"],
            "best_score": c["composite"], "confidence": c["confidence"],
            "p_value_empirical": c.get("p_value_empirical", ""),
            "p_adj_BH": c.get("p_adj_BH", ""), "q_storey": c.get("q_storey", ""),
            "rejected_BH": c.get("rejected_BH", ""), "stat_note": c.get("stat_note", ""),
            "n_spectra": len(seen_canonical[k]), "mass_error_ppm": c.get("mass_error_ppm", ""),
            # bn/loss coverage only apply to the homodetic branch's fragment
            # model; by_coverage is the disulfide branch's equivalent —
            # surface whichever this candidate actually has.
            "bn_coverage": c.get("bn_coverage", ""), "loss_coverage": c.get("loss_coverage", ""),
            "by_coverage": c.get("by_coverage", ""),
        })

    uniq_path = out_dir / "unique_cyclic_sequences.tsv"
    with open(uniq_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(uniq_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(uniq_rows)
    written["unique_cyclic_sequences"] = uniq_path
    tables["unique_cyclic_sequences"] = uniq_rows

    # ── Chelation ─────────────────────────────────────────────────────────
    metals_list = [m.strip() for m in metals.split(",")] if metals else ["Fe", "Cu", "Zn"]
    unmodeled_requested = [m for m in metals_list if m not in MODELED_METALS]
    if unmodeled_requested:
        log.warning(
            "Requested metal(s) %s have no donor-strength entries in "
            "CHELATION_WEIGHTS -- every candidate's chelation_report row "
            "will show these as unmodeled (chelation_score = None), not as "
            "a real computed score of 0. Extend CHELATION_WEIGHTS in "
            "wine_cyclopep.py to add support for them.",
            ", ".join(unmodeled_requested),
        )
    # topology is passed through so the ring-vs-linear donor distance model
    # matches this candidate's actual backbone connectivity -- see
    # predict_chelation's docstring for why this only changes behaviour for
    # "heterodetic_disulfide_bridge" candidates.
    chelation_rows = [
        predict_chelation(row["best_sequence"], metals=metals_list, topology=row.get("topology"))
        for row in uniq_rows
    ]
    chel_path = out_dir / "chelation_report.tsv"
    if chelation_rows:
        with open(chel_path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(chelation_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(chelation_rows)
        written["chelation_report"] = chel_path
        tables["chelation_report"] = chelation_rows

    # ── Cu(II) docking + binding energy (opt-in, expensive) ─────────────────
    #
    # Pre-filtered by the heuristic chelation_score_Cu already computed
    # above -- docking a candidate the cheap heuristic already flags as a
    # poor Cu binder wastes real minutes of GFN2-xTB compute for no ranking
    # value. See dock_copper_binding's docstring in wine_cyclopep.py for
    # method, cost, and accuracy caveats before relying on these numbers.
    if dock_copper and chelation_rows:
        candidates_for_docking = [
            (row, chel) for row, chel in zip(uniq_rows, chelation_rows)
            if (chel.get("chelation_score_Cu") or 0.0) >= dock_copper_min_score
        ]
        if dock_copper_max_candidates:
            candidates_for_docking = candidates_for_docking[:dock_copper_max_candidates]

        log.info(
            f"Cu docking: {len(candidates_for_docking)}/{len(uniq_rows)} candidates "
            f"pass chelation_score_Cu >= {dock_copper_min_score} -- docking these only."
        )

        cu_docking_rows = []
        for i, (row, chel) in enumerate(candidates_for_docking, start=1):
            seq = row["best_sequence"]
            t_dock = time.time()
            result = dock_copper_binding(seq)
            elapsed = time.time() - t_dock
            log.info(f"  [{i}/{len(candidates_for_docking)}] {seq}: "
                     f"status={result['status']} "
                     f"delta_e={result['delta_e_kcal']} kcal/mol "
                     f"({elapsed:.0f}s)")
            cu_docking_rows.append({
                "sequence": seq,
                "topology": row.get("topology", "unspecified"),
                "chelation_score_Cu_heuristic": chel.get("chelation_score_Cu"),
                "status": result["status"],
                "delta_e_kcal": result["delta_e_kcal"],
                "converged": result["converged"],
                "cu_donor_distances": (
                    "; ".join(f"{k}={v}A" for k, v in result["cu_donor_distances"].items())
                    if result["cu_donor_distances"] else ""
                ),
                "wall_time_s": round(elapsed, 1),
            })

        if cu_docking_rows:
            cu_path = out_dir / "cu_binding_report.tsv"
            with open(cu_path, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(cu_docking_rows[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(cu_docking_rows)
            written["cu_binding_report"] = cu_path
            tables["cu_binding_report"] = cu_docking_rows

    # ── bn ion detail (top 50), reusing stored _mz/_int — no re-read needed ─
    # bn_ions_all_rotations assumes the homodetic head-to-tail fragment
    # model (ring-opens at every position) — meaningless for the disulfide
    # branch, which fragments as a fixed-order linear b/y series instead, so
    # skip those candidates here (their ion-level detail below).
    ion_rows = []
    homodetic_top50 = [c for c in all_candidates if c.get("topology") != "heterodetic_disulfide_bridge"][:50]
    for c in homodetic_top50:
        seq = c["sequence"]
        mz_slice, int_slice = spectrum_arrays.get(id(c), (np.array([]), np.array([])))
        for bn_mz in bn_ions_all_rotations(seq, charge=1):
            hits = np.where(np.abs(mz_slice - bn_mz) <= tol)[0]
            matched = len(hits) > 0
            obs_mz = float(mz_slice[hits[0]]) if matched else None
            ion_rows.append({
                "spectrum_idx": c["spectrum_idx"], "sequence": seq, "ion_type": "bn_cyclic",
                "theo_mz": bn_mz, "obs_mz": round(obs_mz, 5) if obs_mz else "",
                "matched": matched, "delta_da": round(obs_mz - bn_mz, 4) if obs_mz else "",
            })
        for label, loss_mz in residue_loss_ions(seq, cyclic_neutral_mass(seq) + PROTON).items():
            hits = np.where(np.abs(mz_slice - loss_mz) <= tol)[0]
            matched = len(hits) > 0
            obs_mz = float(mz_slice[hits[0]]) if matched else None
            ion_rows.append({
                "spectrum_idx": c["spectrum_idx"], "sequence": seq, "ion_type": label,
                "theo_mz": loss_mz, "obs_mz": round(obs_mz, 5) if obs_mz else "",
                "matched": matched, "delta_da": round(obs_mz - loss_mz, 4) if obs_mz else "",
            })
    ss_top50 = [c for c in all_candidates if c.get("topology") == "heterodetic_disulfide_bridge"][:50]
    for c in ss_top50:
        seq = c["sequence"]
        mz_slice, int_slice = spectrum_arrays.get(id(c), (np.array([]), np.array([])))
        b_ions, y_ions = _linear_by_ions(seq, charge=1)
        for label, theo_mz in [(f"b{i+1}", mz) for i, mz in enumerate(b_ions)] + \
                               [(f"y{i+1}", mz) for i, mz in enumerate(y_ions)]:
            hits = np.where(np.abs(mz_slice - theo_mz) <= tol)[0]
            matched = len(hits) > 0
            obs_mz = float(mz_slice[hits[0]]) if matched else None
            ion_rows.append({
                "spectrum_idx": c["spectrum_idx"], "sequence": seq, "ion_type": label,
                "theo_mz": theo_mz, "obs_mz": round(obs_mz, 5) if obs_mz else "",
                "matched": matched, "delta_da": round(obs_mz - theo_mz, 4) if obs_mz else "",
            })

    if ion_rows:
        ion_path = out_dir / "bn_ions_detail.tsv"
        with open(ion_path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(ion_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(ion_rows)
        written["bn_ions_detail"] = ion_path
        tables["bn_ions_detail"] = ion_rows

    # ── FASTA ─────────────────────────────────────────────────────────────
    fasta_path = out_dir / "cyclic_candidates.fasta"
    with open(fasta_path, "w", encoding="utf-8") as f:
        for row in uniq_rows:
            f.write(f">cyclo_{row['best_sequence']} score={row['best_score']} "
                     f"mass={row['neutral_mass']} n_spectra={row['n_spectra']} "
                     f"confidence={row['confidence']}\n{row['best_sequence']}\n")
    written["cyclic_candidates_fasta"] = fasta_path

    # ── 3D conformers (optional — slow, skip by default in a web context) ──
    conformer_log, conformer_rows = [], []
    if do_conformers and HAS_RDKIT:
        do_xtb = HAS_XTB and not no_xtb
        for row in uniq_rows:
            seq = row["best_sequence"]
            if row.get("topology") == "heterodetic_disulfide_bridge":
                # generate_conformers() embeds via build_cyclic_smiles, which
                # is homodetic-only (head-to-tail ring). Wiring the
                # disulfide-specific build_disulfide_smiles() through the
                # same embedding/MMFF/xTB pipeline is a real follow-on task,
                # not a one-line swap — skip 3D generation here rather than
                # silently building the wrong topology's structure.
                conformer_log.append({
                    "sequence": seq, "n_residues": row["n_residues"], "neutral_mass": row["neutral_mass"],
                    "smiles": build_disulfide_smiles(seq) or "N/A",
                    "status": "skipped_3d_disulfide_not_yet_wired",
                    "n_embedded": 0, "n_selected": 0, "global_min_mmff": "",
                    "xtb_used": False, "n_pdb_written": 0,
                })
                continue
            conf_subdir = pdb_dir / f"cyclo_{seq}"
            conf_subdir.mkdir(exist_ok=True)
            result = generate_conformers(
                seq, n_embed=n_embed, kt_window=kt_window,
                rmsd_thresh=rmsd_thresh, use_xtb=do_xtb, random_seed=42,
            )
            entry = {
                "sequence": seq, "n_residues": row["n_residues"], "neutral_mass": row["neutral_mass"],
                "smiles": result["smiles"] or "N/A", "status": result["status"],
                "n_embedded": result["n_embedded"], "n_selected": result["n_selected"],
                "global_min_mmff": result["global_min_kcal"] or "",
                "xtb_used": do_xtb and result["status"] == "ok",
            }
            if result["status"] == "ok" and result["conformers"]:
                for ce in result["conformers"]:
                    pdb_out = conf_subdir / f"cyclo_{seq}_conf{ce['rank']:02d}.pdb"
                    pdb_out.write_text(ce["pdb_block"])
                    method_tag = "xTB" if ce["xtb_energy"] is not None else "MMFF"
                    conformer_rows.append({
                        "sequence": seq, "rank": ce["rank"], "pdb_file": str(pdb_out.relative_to(out_dir)),
                        "method": method_tag, "energy_kcal": ce["xtb_energy"] or ce["mmff_energy"],
                        "delta_e_kcal": ce["xtb_delta_e"] if ce["xtb_energy"] else ce["delta_e_mmff"],
                        "boltzmann_w": ce["boltzmann_w"], "xtb_converged": ce["xtb_converged"],
                        "mmff_energy": ce["mmff_energy"],
                    })
                entry["n_pdb_written"] = len(result["conformers"])
            else:
                entry["n_pdb_written"] = 0
            conformer_log.append(entry)

        if conformer_log:
            p = out_dir / "conformer_log.tsv"
            with open(p, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(conformer_log[0].keys()), delimiter="\t")
                w.writeheader(); w.writerows(conformer_log)
            written["conformer_log"] = p
            tables["conformer_log"] = conformer_log
        if conformer_rows:
            p = out_dir / "conformer_detail.tsv"
            with open(p, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(conformer_rows[0].keys()), delimiter="\t")
                w.writeheader(); w.writerows(conformer_rows)
            written["conformer_detail"] = p

    # ── Summary ───────────────────────────────────────────────────────────
    summary_lines = [
        "Wine CycloPep — Pipeline Summary", "=" * 55, "",
        f"Sample                 : {sample_name}",
        f"Spectra seen           : {n_spectra}",
        f"Spectra in mass range  : {n_searched}",
        f"Total candidates       : {len(all_candidates)}",
        f"Unique cyclic sequences: {len(uniq_rows)}", "",
        "Confidence distribution:",
    ]
    for tier in ["HIGH", "MEDIUM", "LOW", "VERY_LOW"]:
        n = sum(1 for r in uniq_rows if r["confidence"] == tier)
        summary_lines.append(f"  {tier:<10}: {n}")
    summary_lines.append("\nTopology (homodetic vs. heterodetic-plausible):")
    topo_counts: dict[str, int] = {}
    for r in uniq_rows:
        topo_counts[r.get("topology", "unclassified")] = topo_counts.get(r.get("topology", "unclassified"), 0) + 1
    for topo, n in sorted(topo_counts.items(), key=lambda x: -x[1]):
        summary_lines.append(f"  {topo:<45}: {n}")
    summary_lines.append("\nTop 10 candidates:")
    for row in uniq_rows[:10]:
        summary_lines.append(
            f"  {row['best_sequence']:<15} {row['best_score']:>7.4f} "
            f"{row['neutral_mass']:>10.4f} {row['n_spectra']:>5} {row['confidence']}"
        )
    summary_lines.append(f"\nElapsed: {time.time()-t0:.1f}s")
    summary_text = "\n".join(summary_lines)
    summary_path = out_dir / "pipeline_summary.txt"
    summary_path.write_text(summary_text, encoding="utf-8")
    written["pipeline_summary"] = summary_path

    return {"written": written, "tables": tables, "summary": summary_text,
            "n_candidates": len(all_candidates), "n_unique": len(uniq_rows)}

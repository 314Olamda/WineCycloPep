#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cyclic_topology.py — homodetic / heterodetic cyclization support for Wine CycloPep
══════════════════════════════════════════════════════════════════════════════
wine_cyclopep.py's core search (compositions_for_mass + bn_ions_all_rotations)
implicitly assumes ONE topology: homodetic head-to-tail cyclization, where the
ring is closed exclusively through backbone α-amide bonds and every residue
mass is summed with no extra atoms lost or gained beyond a single H2O.

Cyclic peptides are broader than that. By IUPAC/natural-products convention:

  HOMODETIC  — the ring is closed only by normal (α-amide) peptide bonds.
               This is exactly wine_cyclopep.py's existing head-to-tail model.

  HETERODETIC — the ring contains at least one non-α-amide linkage:
      • side-chain lactam   (head-to-side-chain / side-chain-to-tail /
                              side-chain-to-side-chain amide, e.g. Lys–Asp)
      • disulfide bridge    (Cys–S–S–Cys, oxidative, NOT condensation)
      • thioether bridge    (lanthionine/methyllanthionine-type: Ser/Thr
                              dehydration -> Michael addition of a Cys thiol)
      • ester / depsipeptide (Ser/Thr–OH or a hydroxy-acid esterified to a
                              free carboxyl instead of an amine)
      • bicyclic combinations of the above (e.g. malformin A-type:
                              head-to-tail backbone + a disulfide bridge)

WHY THIS MODULE EXISTS, NOT JUST A LABEL CHANGE
────────────────────────────────────────────────────────────────────────────
Three of the heterodetic types above (side-chain lactam, thioether/lanthionine,
depsipeptide/ester) are MASS-DEGENERATE with homodetic head-to-tail: all four
lose exactly one H2O relative to the fully linear open-chain form, because
they are all single-bond ring closures that eliminate one water equivalent
(amide condensation or, for the thioether route, dehydration then addition
with no further atom loss). wine_cyclopep.py's existing mass filter and
composition search ALREADY find these compositions correctly — the problem
is purely one of *interpretation*: today every hit matching that mass is
silently labeled "head-to-tail cyclic" even when the actual bond is a
side-chain lactam, a thioether, or an ester. classify_topology() below fixes
that by testing structural feasibility (which residues are present) for every
mass-degenerate hypothesis, not just reporting the first one found.

Disulfide-only cyclization (-2H, not -H2O) and the backbone+disulfide
bicyclic case (-H2O-2H) are NOT mass-degenerate with anything the existing
search targets — a peptide cyclized solely by a Cys-Cys disulfide bridge
would currently fall outside the mass window the composition search checks
and would never be found at all, not even mislabeled. This module adds a
genuinely new search branch (find_disulfide_cyclic_candidates) for those.

WHAT THIS MODULE DELIBERATELY DOES NOT DO (scope, stated honestly)
────────────────────────────────────────────────────────────────────────────
- It does NOT localize *which* two residues form a side-chain lactam,
  thioether, or ester bridge — only that the sequence's composition makes
  one structurally plausible at the observed (mass-degenerate) mass. Bridge
  position search is a real combinatorial expansion of the search space
  (every candidate residue pair, for every candidate sequence) and is left
  as a documented follow-on rather than folded in here.
- It does NOT build 3D SMILES/conformers for anything except the disulfide
  and backbone+disulfide topologies (build_disulfide_smiles below). Side-
  chain lactam / thioether / ester 3D structures need a topology-aware
  SMILES builder generalization of wine_cyclopep.build_cyclic_smiles, which
  is out of scope for this pass.
- Depsipeptide/ester is treated as a CAVEAT on the existing -H2O label, not
  a separately scored hypothesis: it is chemically plausible whenever a
  Ser/Thr is present, but disambiguating it from an amide bond needs MS2
  evidence (ester C-O bonds fragment more readily than amide C-N bonds,
  shifting relative bn-ion intensities) that this module does not attempt
  to score. Flag only — do not classify.

Author : Pol Giménez-Gil — ISVV, Université de Bordeaux
"""

from __future__ import annotations

from typing import Iterable, Iterator
from collections import defaultdict

import numpy as np

from wine_cyclopep import (
    PROTON, H2O, RESIDUE_MASS,
    canonical_cyclic, precursor_neutral, compositions_for_mass,
    confidence_tier,
)

# Atomic hydrogen mass (neutral atom loss on disulfide/thioether formation) —
# distinct from PROTON (1.007276, a bare H+ used for m/z <-> neutral mass
# conversion). Using the wrong one here would introduce a ~0.0005 Da error
# per H, i.e. ~0.001 Da on the disulfide rule — small next to instrument
# tolerance, but there is no reason not to use the physically correct value.
H_ATOM = 1.0078250319
H2_LOSS = 2 * H_ATOM  # 2.0156501 Da — mass lost on 2x Cys-SH -> Cys-S-S-Cys

LACTAM_AMINE_DONORS = {"K"}      # Lys side-chain -NH2 (Orn not in std. 20 AA)
LACTAM_ACID_ACCEPTORS = {"D", "E"}  # Asp/Glu side-chain -COOH
THIOETHER_DEHYDRATABLE = {"S", "T"}  # Ser/Thr -> Dha/Dhb precursor


# ══════════════════════════════════════════════════════════════════════════════
#  MASS RULES
# ══════════════════════════════════════════════════════════════════════════════

def homodetic_or_lactam_mass(sequence: str) -> float:
    """
    Mass for ANY single-bond, one-H2O-loss ring closure: homodetic head-to-
    tail, side-chain lactam, thioether/lanthionine, or ester/depsipeptide.
    All four are mass-degenerate — this is exactly wine_cyclopep's existing
    cyclic_neutral_mass(); kept here under an honest name so it's clear this
    number alone never distinguishes between them.
    """
    return sum(RESIDUE_MASS.get(aa, 0.0) for aa in sequence)


def disulfide_cyclic_mass(sequence: str) -> float | None:
    """
    Neutral mass of a peptide cyclized SOLELY by a Cys-Cys disulfide bridge
    (linear backbone, both termini free, ring closed by -S-S-). This is an
    OXIDATION (2x Cys-SH -> Cys-S-S-Cys + 2H), not a condensation, so it
    loses 2 H atoms rather than H2O. Returns None if <2 Cys in the sequence.

        M_disulfide_cyclic = M_linear(open chain, +H2O) - 2H
    """
    if sequence.count("C") < 2:
        return None
    linear_mass = sum(RESIDUE_MASS[a] for a in sequence) + H2O
    return round(linear_mass - H2_LOSS, 5)


def bicyclic_backbone_and_disulfide_mass(sequence: str) -> float | None:
    """
    Mass for a peptide that is BOTH head-to-tail cyclized AND disulfide-
    bridged simultaneously (e.g. malformin A-type bicyclics, plausible in
    fungal/yeast NRPS products). Loses H2O (backbone closure) AND 2H
    (disulfide) relative to the fully linear, reduced open-chain form.
    Returns None if <2 Cys in the sequence.
    """
    if sequence.count("C") < 2:
        return None
    return round(sum(RESIDUE_MASS[a] for a in sequence) - H2_LOSS, 5)


# ══════════════════════════════════════════════════════════════════════════════
#  STRUCTURAL FEASIBILITY  (does this sequence's composition even support
#  the bond chemistry each hypothesis requires?)
# ══════════════════════════════════════════════════════════════════════════════

def _has_side_chain_lactam_partners(sequence: str) -> bool:
    s = set(sequence)
    return bool(s & LACTAM_AMINE_DONORS) and bool(s & LACTAM_ACID_ACCEPTORS)


def _has_thioether_partners(sequence: str) -> bool:
    s = set(sequence)
    return ("C" in s) and bool(s & THIOETHER_DEHYDRATABLE)


def _has_depsipeptide_partner(sequence: str) -> bool:
    return bool(set(sequence) & THIOETHER_DEHYDRATABLE)


# ══════════════════════════════════════════════════════════════════════════════
#  CLASSIFICATION — the main entry point
# ══════════════════════════════════════════════════════════════════════════════

def classify_topology(sequence: str, observed_neutral_mass: float, tol_da: float = 0.01) -> list[dict]:
    """
    Test an observed neutral mass + sequence composition against every
    topology hypothesis this module knows about. Returns a list of dicts:
        {"topology": str, "theo_mass": float, "delta_da": float,
         "homodetic": bool, "caveat": str | None}
    ordered homodetic-first, then heterodetic by ascending theoretical mass.
    Use this instead of assuming "head-to-tail cyclic" just because a
    candidate matched the -H2O mass filter.
    """
    hyps: list[dict] = []
    n_cys = sequence.count("C")

    # ── -H2O-degenerate group (all mass-identical) ─────────────────────────
    m_h2o = homodetic_or_lactam_mass(sequence)
    if abs(observed_neutral_mass - m_h2o) <= tol_da:
        hyps.append({
            "topology": "homodetic_head_to_tail", "theo_mass": round(m_h2o, 5),
            "delta_da": round(observed_neutral_mass - m_h2o, 5),
            "homodetic": True, "caveat": None,
        })
        if _has_side_chain_lactam_partners(sequence):
            hyps.append({
                "topology": "heterodetic_side_chain_lactam", "theo_mass": round(m_h2o, 5),
                "delta_da": round(observed_neutral_mass - m_h2o, 5),
                "homodetic": False,
                "caveat": "Bridge position (which Lys<->Asp/Glu pair) not localized — "
                          "mass/composition-plausible only.",
            })
        if _has_thioether_partners(sequence):
            hyps.append({
                "topology": "heterodetic_thioether_lanthionine", "theo_mass": round(m_h2o, 5),
                "delta_da": round(observed_neutral_mass - m_h2o, 5),
                "homodetic": False,
                "caveat": "Lanthipeptide-type dehydration+thioether chemistry is a RiPP "
                          "pathway atypical for S. cerevisiae — plausible by mass/composition "
                          "only; treat as low-prior unless corroborated by other evidence.",
            })
        if _has_depsipeptide_partner(sequence):
            hyps.append({
                "topology": "heterodetic_depsipeptide_ester", "theo_mass": round(m_h2o, 5),
                "delta_da": round(observed_neutral_mass - m_h2o, 5),
                "homodetic": False,
                "caveat": "Ester vs. amide is mass-INDISTINGUISHABLE here — flagged whenever "
                          "Ser/Thr is present. Resolve via MS2 (ester C-O bonds fragment more "
                          "readily than amide C-N) — not scored by this module.",
            })

    # ── disulfide-only (-2H) ────────────────────────────────────────────────
    if n_cys >= 2:
        m_ss = disulfide_cyclic_mass(sequence)
        if m_ss is not None and abs(observed_neutral_mass - m_ss) <= tol_da:
            hyps.append({
                "topology": "heterodetic_disulfide_bridge", "theo_mass": m_ss,
                "delta_da": round(observed_neutral_mass - m_ss, 5),
                "homodetic": False, "caveat": None,
            })
        m_bi = bicyclic_backbone_and_disulfide_mass(sequence)
        if m_bi is not None and abs(observed_neutral_mass - m_bi) <= tol_da:
            hyps.append({
                "topology": "heterodetic_bicyclic_backbone_and_disulfide", "theo_mass": m_bi,
                "delta_da": round(observed_neutral_mass - m_bi, 5),
                "homodetic": False, "caveat": None,
            })

    return hyps


def topology_summary_string(hyps: list[dict]) -> str:
    """One-line summary for a TSV column, e.g. 'homodetic_head_to_tail;
    heterodetic_side_chain_lactam(*)' — (*) marks an entry with a caveat."""
    if not hyps:
        return "unclassified"
    return "; ".join(h["topology"] + ("(*)" if h["caveat"] else "") for h in hyps)


# ══════════════════════════════════════════════════════════════════════════════
#  DISULFIDE-CYCLIC SEARCH BRANCH — genuinely new candidate space, not just
#  a relabeling. These peptides sit at a different mass and are invisible
#  to the existing homodetic search entirely.
# ══════════════════════════════════════════════════════════════════════════════

def _linear_by_ions(sequence: str, charge: int = 1) -> tuple[list[float], list[float]]:
    """
    Standard linear b/y ion ladder for a disulfide-bridged (backbone-open)
    candidate. Unlike bn_ions_all_rotations, this is NOT rotationally
    symmetric — a disulfide-only cyclic peptide has a fixed N-terminus and
    C-terminus, so only one ion series applies per candidate sequence.
    """
    n = len(sequence)
    b_ions, y_ions = [], []
    b_mass = 0.0
    for aa in sequence[:-1]:
        b_mass += RESIDUE_MASS[aa]
        b_ions.append(round((b_mass + PROTON * charge) / charge, 5))
    y_mass = H2O
    for aa in reversed(sequence[1:]):
        y_mass += RESIDUE_MASS[aa]
        y_ions.append(round((y_mass + PROTON * charge) / charge, 5))
    return b_ions, y_ions


def score_spectrum_vs_disulfide_cyclic(
    mz_obs: np.ndarray, int_obs: np.ndarray, sequence: str, tol: float = 0.02,
) -> dict:
    """
    Score an MS2 spectrum against a disulfide-only-cyclized candidate.

    Deliberately only 3 scoring dimensions, each individually well grounded
    (standard b/y ion matching, matched-intensity fraction, immonium ions) —
    unlike score_spectrum_vs_cyclic's bn_coverage/loss_coverage/y1_absence,
    this topology has no validated diagnostic loss ion in this codebase yet
    (a disulfide-specific marker, e.g. partial -S2/-SH losses, exists in the
    literature but the exact mass shift depends on which cleavage mechanism
    dominates and is not confidently pinned down here — better to omit it
    than fabricate an uncalibrated number; add it once validated against
    standards, same caveat this repo already applies to its other weights).
    """
    if len(mz_obs) == 0 or sequence.count("C") < 2:
        return {"composite": 0.0}

    total_int = float(np.sum(int_obs))
    b_ions, y_ions = _linear_by_ions(sequence, charge=1)
    all_by = b_ions + y_ions
    by_matched = sum(1 for mz in all_by if np.any(np.abs(mz_obs - mz) <= tol))
    by_coverage = by_matched / len(all_by) if all_by else 0.0

    matched_int = 0.0
    for mz in all_by:
        hits = np.where(np.abs(mz_obs - mz) <= tol)[0]
        if len(hits) > 0:
            matched_int += float(np.max(int_obs[hits]))
    intensity_score = matched_int / total_int if total_int > 0 else 0.0

    immonium_theo = {aa: round(RESIDUE_MASS[aa] - 27.9949 + PROTON, 5) for aa in set(sequence)}
    imm_matched = sum(1 for mz in immonium_theo.values() if np.any(np.abs(mz_obs - mz) <= tol))
    immonium_score = imm_matched / len(immonium_theo) if immonium_theo else 0.0

    composite = 0.45 * by_coverage + 0.35 * intensity_score + 0.20 * immonium_score

    return {
        "composite": round(composite, 4),
        "by_coverage": round(by_coverage, 3),
        "intensity_score": round(intensity_score, 3),
        "immonium_score": round(immonium_score, 3),
        "by_matched": by_matched, "by_total": len(all_by),
    }


def _linear_permutations(composition: str, max_perms: int = 200) -> list[str]:
    """
    Distinct orderings for a LINEAR (not cyclic) candidate — rotations are
    NOT equivalent here (unlike wine_cyclopep.all_permutations, which
    dedupes by canonical_cyclic on purpose for the homodetic ring case), so
    this must not reuse that dedup. Capped at max_perms for tractability,
    same pattern as the existing search.
    """
    import itertools
    seen: set[str] = set()
    out: list[str] = []
    for perm in itertools.permutations(composition):
        s = "".join(perm)
        if s not in seen:
            seen.add(s)
            out.append(s)
        if len(out) >= max_perms:
            break
    return out


def find_disulfide_cyclic_candidates(
    spectra: Iterable[dict],
    *,
    min_aa: int = 2,
    max_aa: int = 9,
    mass_max: float = 1300.0,
    tol: float = 0.02,
    min_score: float = 0.10,
    max_perms: int = 200,
    allowed_aa: str | None = None,
    max_spectra: int | None = None,
    progress_cb=None,
) -> tuple[list[dict], dict[str, list]]:
    """
    Search branch parallel to cyclopep_core.find_cyclic_candidates, but
    targeting disulfide-only-cyclized peptides (-2H, not -H2O). Restricted
    to compositions containing >=2 Cys, since the bridge chemistry requires
    it. Returns (all_candidates, seen_canonical) in the same shape as the
    homodetic search so the two result sets can be concatenated directly.
    """
    all_candidates: list[dict] = []
    seen_canonical: dict[str, list] = defaultdict(list)
    n_seen = 0

    for spec in spectra:
        n_seen += 1
        if max_spectra and n_seen > max_spectra:
            break
        if progress_cb:
            progress_cb(n_seen, max_spectra)

        mz_slice = np.asarray(spec["mz_array"], dtype=float)
        int_slice = np.asarray(spec["int_array"], dtype=float)
        if len(mz_slice) < 3:
            continue

        mono_mz = float(spec["precursor_mz"])
        charge = int(spec.get("charge") or 1)
        idx = spec.get("idx", n_seen)
        neutral = precursor_neutral(mono_mz, charge)

        # disulfide_neutral = sum(residues) + H2O - 2H, so the equivalent
        # "sum of residues" target for compositions_for_mass is:
        target_sum = neutral - (H2O - H2_LOSS)
        if not (RESIDUE_MASS["G"] * min_aa <= target_sum <= RESIDUE_MASS["W"] * max_aa):
            continue
        if target_sum > mass_max:
            continue

        compositions = compositions_for_mass(
            target_mass=target_sum, n_min=min_aa, n_max=max_aa, tol=tol, allowed_aa=allowed_aa,
        )
        compositions = [c for c in compositions if c.count("C") >= 2]
        if not compositions:
            continue

        best_score, best_hit = 0.0, None
        for comp in compositions:
            for seq in _linear_permutations(comp, max_perms=max_perms):
                sc = score_spectrum_vs_disulfide_cyclic(mz_slice, int_slice, seq, tol=tol)
                if sc["composite"] > best_score:
                    theo_mass = disulfide_cyclic_mass(seq)
                    best_score = sc["composite"]
                    best_hit = {
                        "spectrum_idx": idx,
                        "rt_s": round(float(spec.get("rt_s", 0.0)), 2),
                        "rt_min": round(float(spec.get("rt_s", 0.0)) / 60, 3),
                        "precursor_mz": round(mono_mz, 5),
                        "charge": charge,
                        "neutral_mass": round(neutral, 5),
                        "ion_mobility": round(float(spec.get("mobility", 0.0)), 4),
                        "sequence": seq,
                        "composition": "".join(sorted(seq)),
                        "n_residues": len(seq),
                        "topology": "heterodetic_disulfide_bridge",
                        "theo_disulfide_mass": round(theo_mass, 5) if theo_mass else None,
                        "mass_error_da": round(neutral - theo_mass, 5) if theo_mass else None,
                        "mass_error_ppm": round((neutral - theo_mass) / theo_mass * 1e6, 2) if theo_mass else None,
                        **sc,
                        "confidence": confidence_tier(sc["composite"]),
                        "n_fragments": len(mz_slice),
                    }

        if best_hit and best_score >= min_score:
            # Canonical key for a linear (not rotationally symmetric) sequence
            # is the sequence itself, and separately its reverse — reuse
            # canonical_cyclic's reverse-handling but skip rotation collapse.
            can_key = "SS:" + min(best_hit["sequence"], best_hit["sequence"][::-1])
            best_hit["canonical_key"] = can_key
            best_hit["_mz"] = mz_slice.copy()
            best_hit["_int"] = int_slice.copy()
            all_candidates.append(best_hit)
            seen_canonical[can_key].append(idx)

    return all_candidates, seen_canonical


# ══════════════════════════════════════════════════════════════════════════════
#  Minimal 3D SMILES support for the disulfide topology (the only heterodetic
#  case this module builds a real structure for — see module docstring for why
#  the others are left as labels-only for now)
# ══════════════════════════════════════════════════════════════════════════════

def build_disulfide_smiles(sequence: str) -> str | None:
    """
    Linear backbone with free termini, Cys side chains joined by -S-S-.
    Only handles the case of exactly the FIRST and LAST Cys in the sequence
    forming the bridge (the common case for a short designed/natural
    sequence with exactly 2 Cys) — sequences with >2 Cys need bridge-pair
    disambiguation this function does not attempt; returns None for those
    and for proline-containing sequences (same limitation as the existing
    build_cyclic_smiles).
    """
    from wine_cyclopep import AA_SIDECHAIN

    if "P" in sequence or sequence.count("C") != 2:
        return None

    cys_positions = [i for i, aa in enumerate(sequence) if aa == "C"]
    i1, i2 = cys_positions

    parts = ["N"]
    for i, aa in enumerate(sequence):
        sc = AA_SIDECHAIN.get(aa)
        if sc is None:
            return None
        if aa == "C":
            tag = "1" if i == i1 else "2"
            sc_smiles = f"CS{tag}"
        else:
            sc_smiles = sc
        linker = "" if i == 0 else "C(=O)N"
        parts.append(f"{linker}[C@@H]({sc_smiles})" if sc_smiles else f"{linker}C")
    parts.append("C(=O)O")
    return "".join(parts)


# ══════════════════════════════════════════════════════════════════════════════
#  Self-test
# ══════════════════════════════════════════════════════════════════════════════

if __name__ == "__main__":
    print("── Mass rules ──")
    seq = "CVAAC"
    print("homodetic/-H2O mass:", homodetic_or_lactam_mass(seq))
    print("disulfide mass     :", disulfide_cyclic_mass(seq))
    print("bicyclic mass      :", bicyclic_backbone_and_disulfide_mass(seq))

    print("\n── Classification (mass-degenerate group) ──")
    lactam_seq = "GKADG"  # has K and D -> lactam-feasible; has no S/T/C
    m = homodetic_or_lactam_mass(lactam_seq)
    for h in classify_topology(lactam_seq, m):
        print(" ", h)

    print("\n── Classification (Ser/Thr present -> depsipeptide caveat) ──")
    ester_seq = "GSADG"
    m2 = homodetic_or_lactam_mass(ester_seq)
    for h in classify_topology(ester_seq, m2):
        print(" ", h)

    print("\n── Classification (disulfide, mass-distinct) ──")
    ss_mass = disulfide_cyclic_mass(seq)
    for h in classify_topology(seq, ss_mass):
        print(" ", h)

    print("\nSummary string:", topology_summary_string(classify_topology(seq, ss_mass)))

    print("\n── Disulfide b/y scoring sanity check ──")
    b_ions, y_ions = _linear_by_ions(seq)
    print("b ions:", b_ions)
    print("y ions:", y_ions)
    # Build a synthetic "perfect" spectrum from the theoretical ions and confirm
    # scoring recovers a high composite.
    synth_mz = np.array(b_ions + y_ions)
    synth_int = np.ones_like(synth_mz) * 1000.0
    sc = score_spectrum_vs_disulfide_cyclic(synth_mz, synth_int, seq, tol=0.02)
    print("Synthetic perfect-match score:", sc)
    assert sc["composite"] > 0.7, "Sanity check failed — perfect spectrum should score high"

    print("\n── SMILES ──")
    print(build_disulfide_smiles(seq))

    print("\nAll self-tests passed.")

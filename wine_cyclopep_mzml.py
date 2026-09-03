#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
wine_cyclopep_mzml.py — Wine CycloPep for mzML input (Thermo .raw, or any
other vendor's LC-HRMS data), as an alternative to the Bruker-only
wine_cyclopep.py.

WHY A SEPARATE SCRIPT, NOT A --format FLAG ON THE ORIGINAL
────────────────────────────────────────────────────────────────────────────
wine_cyclopep.py is left completely untouched. All of the instrument-
independent logic (composition search, MS2 scoring, target-decoy FDR,
metal chelation, 3D conformer generation, output writing) lives in
cyclopep_core.py and is imported by both scripts.

YOU CANNOT READ A .raw FILE DIRECTLY IN PURE PYTHON
────────────────────────────────────────────────────────────────────────────
There is no open-source, pure-Python Thermo .raw reader (the format is a
proprietary Thermo binary). The standard, reliable route is to convert to
mzML first, with one of:

  1. ThermoRawFileParser (open source, cross-platform, no vendor licence):
       https://github.com/compomics/ThermoRawFileParser
       ThermoRawFileParser.exe -i=sample.raw -o=out_dir/ -f=1   (indexed mzML)

  2. ProteoWizard msconvert (Windows/vendor DLL-based, most widely used
     in proteomics cores — very likely what Bordeaux Proteome uses already):
       msconvert sample.raw --mzML -o out_dir/

Either produces a standard .mzML file that this script reads via pyteomics.
This is exactly the same file the proteomics platform would hand back to
you as a "processed"/converted output, so ask them for mzML (or raw +
willingness for you to convert) rather than a vendor-locked format.

IMPORTANT — ACQUISITION MODE
────────────────────────────────────────────────────────────────────────────
This pipeline requires DDA (data-dependent) MS2 spectra: real precursor
ions individually isolated and fragmented, each with a known precursor m/z
and its own fragment spectrum. DIA (data-independent, e.g. MSE / SWATH-like
acquisition) does NOT give you a clean 1:1 precursor→fragment mapping and
is not compatible with this scoring approach without a prior deconvolution
step. If you are designing the acquisition method for a future run
(e.g. the July run), make sure DDA is explicitly selected.

Usage
─────
  pip install pyteomics lxml numpy
  # optional, same as wine_cyclopep.py:
  #   conda install -c conda-forge rdkit
  #   pip install tblite

  python wine_cyclopep_mzml.py --mzml sample.mzML
  python wine_cyclopep_mzml.py --mzml sample.mzML --min_aa 2 --max_aa 6
  python wine_cyclopep_mzml.py --mzml sample.mzML --max_spectra 500   # quick test

Author : Pol Giménez-Gil — ISVV, Université de Bordeaux
"""

from __future__ import annotations

import argparse
import logging
import sys
import time
from pathlib import Path
from typing import Iterator

import numpy as np

try:
    from pyteomics import mzml
    HAS_PYTEOMICS = True
except ImportError:
    HAS_PYTEOMICS = False

import cyclopep_core as core

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                     datefmt="%H:%M:%S")
log = logging.getLogger("wine_cyclopep_mzml")


# ══════════════════════════════════════════════════════════════════════════════
#  mzML LOADER  → yields the generic spectrum dict cyclopep_core expects
# ══════════════════════════════════════════════════════════════════════════════

def iter_mzml_ms2_spectra(mzml_path: str | Path, top_peaks: int = 50) -> Iterator[dict]:
    """
    Streams MS2 spectra out of an mzML file, one at a time (does not load
    the whole file into memory — important for full LC-HRMS runs which can
    be several GB even after mzML conversion).

    No ion mobility field is set (mobility=0.0) since Orbitrap/QTOF LC-MS
    instruments without an IMS cell don't produce this; if the source
    instrument does have IMS (e.g. Waters cyclic IMS, timsTOF via mzML
    rather than .d), the CV term parsing below can be extended — ask if
    this is relevant to your instrument before assuming it isn't needed.
    """
    if not HAS_PYTEOMICS:
        raise RuntimeError("pyteomics not installed. Run: pip install pyteomics lxml")

    idx = 0
    with mzml.MzML(str(mzml_path)) as reader:
        for spec in reader:
            if spec.get("ms level") != 2:
                continue

            precursors = spec.get("precursorList", {}).get("precursor", [])
            if not precursors:
                continue
            sel = precursors[0].get("selectedIonList", {}).get("selectedIon", [{}])[0]
            precursor_mz = sel.get("selected ion m/z")
            if precursor_mz is None:
                continue
            charge = int(sel.get("charge state", 1) or 1)

            rt_s = 0.0
            scan_list = spec.get("scanList", {}).get("scan", [])
            if scan_list:
                rt_val = scan_list[0].get("scan start time")
                if rt_val is not None:
                    # pyteomics returns a unitfloat; mzML default unit is minutes
                    unit = getattr(rt_val, "unit_info", "minute")
                    rt_s = float(rt_val) * 60.0 if unit == "minute" else float(rt_val)

            mz_array = np.asarray(spec.get("m/z array", []), dtype=float)
            int_array = np.asarray(spec.get("intensity array", []), dtype=float)
            if len(mz_array) == 0:
                continue

            # Keep only the top N most intense peaks, mirroring alphatims'
            # keep_n_most_abundant_peaks behaviour in the Bruker loader.
            if top_peaks and len(mz_array) > top_peaks:
                order = np.argsort(int_array)[::-1][:top_peaks]
                order.sort()
                mz_array, int_array = mz_array[order], int_array[order]

            idx += 1
            yield {
                "idx": idx,
                "rt_s": rt_s,
                "precursor_mz": float(precursor_mz),
                "charge": charge,
                "mobility": 0.0,
                "mz_array": mz_array,
                "int_array": int_array,
            }


# ══════════════════════════════════════════════════════════════════════════════
#  CLI
# ══════════════════════════════════════════════════════════════════════════════

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Wine CycloPep — de novo cyclic peptide detection from mzML "
                    "(Thermo .raw or any other vendor, after conversion to mzML)",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--mzml", required=True, help="Path to .mzML file (convert .raw first)")
    p.add_argument("--out", default=None, help="Output directory")
    p.add_argument("--min_aa", type=int, default=2)
    p.add_argument("--max_aa", type=int, default=9)
    p.add_argument("--mass_max", type=float, default=1300.0)
    p.add_argument("--tol", type=float, default=0.02, help="Fragment mass tolerance (Da)")
    p.add_argument("--min_score", type=float, default=0.10)
    p.add_argument("--top_peaks", type=int, default=50)
    p.add_argument("--max_spectra", type=int, default=None)
    p.add_argument("--max_perms", type=int, default=200)
    p.add_argument("--allowed_aa", type=str, default=None)
    p.add_argument("--hints", type=str, default=None)
    p.add_argument("--n_embed", type=int, default=200)
    p.add_argument("--kt_window", type=float, default=2.0)
    p.add_argument("--rmsd_thresh", type=float, default=0.5)
    p.add_argument("--no_xtb", action="store_true")
    p.add_argument("--no_conformers", action="store_true",
                   help="Skip 3D conformer generation entirely (fastest)")
    p.add_argument("--no_disulfide", action="store_true",
                   help="Skip the disulfide-bridged (heterodetic, -2H) search branch — "
                        "homodetic head-to-tail search only, same as before this feature "
                        "was added. Roughly halves search time.")
    p.add_argument("--metals", type=str, default="Fe,Cu,Zn")
    p.add_argument("--n_decoys", type=int, default=100)
    p.add_argument("--fdr_alpha", type=float, default=0.05)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    if not HAS_PYTEOMICS:
        log.error("pyteomics not installed. Run: pip install pyteomics lxml")
        sys.exit(1)

    mzml_path = Path(args.mzml)
    if not mzml_path.exists():
        log.error(f"mzML file not found: {mzml_path}")
        sys.exit(1)

    out_dir = Path(args.out) if args.out else (mzml_path.parent / (mzml_path.stem + "_cyclopep"))

    allowed_aa = args.allowed_aa.upper().replace(",", "").replace(" ", "") if args.allowed_aa else None
    hint_sequences = [h.strip().upper() for h in args.hints.split(",")] if args.hints else []

    log.info("═══ Wine CycloPep (mzML) — de novo cyclic peptide detection ═══")
    log.info(f"Input   : {mzml_path}")
    log.info(f"Output  : {out_dir}")
    log.info(f"AA range: {args.min_aa}–{args.max_aa} residues")
    log.warning("Reminder: this requires DDA MS2 spectra. If this file was acquired "
                "in DIA mode, results will be empty or unreliable.")

    t0 = time.time()
    spectra_iter = iter_mzml_ms2_spectra(mzml_path, top_peaks=args.top_peaks)

    all_candidates, seen_canonical, n_seen, n_searched = core.find_all_cyclic_candidates(
        spectra_iter,
        min_aa=args.min_aa, max_aa=args.max_aa, mass_max=args.mass_max,
        tol=args.tol, min_score=args.min_score, max_perms=args.max_perms,
        allowed_aa=allowed_aa, hint_sequences=hint_sequences, max_spectra=args.max_spectra,
        search_disulfide=not args.no_disulfide,
    )
    log.info(f"Spectra searched: {n_searched}/{n_seen} | Candidates found: {len(all_candidates)} "
              f"| Unique cyclic sequences: {len(seen_canonical)}")

    if not all_candidates:
        log.warning("No cyclic peptide candidates found. Try lowering --min_score or widening --tol.")
        return

    result = core.write_all_outputs(
        all_candidates, seen_canonical, out_dir,
        sample_name=mzml_path.stem, n_spectra=n_seen, n_searched=n_searched,
        n_decoys=args.n_decoys, fdr_alpha=args.fdr_alpha, metals=args.metals,
        do_conformers=not args.no_conformers, n_embed=args.n_embed,
        kt_window=args.kt_window, rmsd_thresh=args.rmsd_thresh, no_xtb=args.no_xtb,
        tol=args.tol, t0=t0,
    )
    log.info(f"Done in {time.time()-t0:.1f}s — {result['n_candidates']} candidates, "
              f"{result['n_unique']} unique sequences → outputs in: {out_dir}/")


if __name__ == "__main__":
    main()

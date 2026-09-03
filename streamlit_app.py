#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
streamlit_app.py — Wine CycloPep web UI

Run locally:
    pip install -r requirements_app.txt
    streamlit run streamlit_app.py

Deploy on share.streamlit.io (Streamlit Community Cloud):
    Push this repo to GitHub, then on share.streamlit.io point to
    streamlit_app.py as the entry point and requirements_app.txt as the
    requirements file.

──────────────────────────────────────────────────────────────────────────
IMPORTANT — read before relying on the public (share.streamlit.io) version
──────────────────────────────────────────────────────────────────────────
Streamlit Community Cloud enforces an upload size limit (configurable up
to ~1 GB via `server.maxUploadSize`, but the platform itself has a hard
ceiling around that). A Bruker timsTOF PASEF .d folder from a full LC-HRMS
DDA-PASEF run is very commonly several GB. That means:

  - mzML input (this app's second mode) is realistic for the public app,
    especially if you export a smaller/centroided/top-N-peaks mzML.
  - Full raw Bruker .d input is realistic mainly when run LOCALLY
    (`streamlit run streamlit_app.py` on your own machine — no practical
    size limit there), or on a small/truncated .d test acquisition.

This isn't a bug to fix — it's a real constraint of uploading raw
instrument data through a browser. The app still supports both paths; it
just warns you before a large upload rather than failing silently.
"""

from __future__ import annotations

import shutil
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

import cyclopep_core as core

st.set_page_config(page_title="Wine CycloPep", page_icon="🔄", layout="wide")

# ══════════════════════════════════════════════════════════════════════════════
#  Loaders (wrapped so missing optional deps fail with a clear message)
# ══════════════════════════════════════════════════════════════════════════════

def load_bruker_spectra(d_path: Path, top_peaks: int):
    try:
        from alphatims.bruker import TimsTOF
    except ImportError:
        st.error("alphatims is not installed in this environment. "
                 "Add `alphatims` to requirements_app.txt.")
        st.stop()

    data = TimsTOF(str(d_path))
    spectrum_indptr, spectrum_tof_idx, spectrum_intensities = data.index_precursors(
        centroiding_window=3, keep_n_most_abundant_peaks=top_peaks,
    )
    precursors = data.precursors
    frames_df = data.frames
    frame_rt = dict(zip(frames_df.index, frames_df["Time"].values))
    mono_mzs = precursors["MonoisotopicMz"].values.astype(float)
    avg_mzs = precursors["AverageMz"].values.astype(float)
    charges = precursors["Charge"].fillna(0).values.astype(int)
    parent_ids = precursors["Parent"].values.astype(int)
    scan_nums = precursors["ScanNumber"].values.astype(int)
    rt_seconds = np.array([frame_rt.get(pid, 0.0) for pid in parent_ids])
    n_spectra = data.precursor_max_index - 1

    def _gen():
        for idx in range(1, n_spectra + 1):
            start, end = int(spectrum_indptr[idx]), int(spectrum_indptr[idx + 1])
            if end == start:
                continue
            tof_slice = spectrum_tof_idx[start:end]
            mz_slice = data.mz_values[tof_slice]
            int_slice = spectrum_intensities[start:end]
            if len(mz_slice) < 3:
                continue
            i = idx - 1
            mono_mz = float(mono_mzs[i]) if mono_mzs[i] > 0 else float(avg_mzs[i])
            charge = int(charges[i]) if charges[i] > 0 else 1
            scan = int(scan_nums[i])
            mob_val = float(data.mobility_values[scan]) if scan < len(data.mobility_values) else 0.0
            yield {
                "idx": idx, "rt_s": float(rt_seconds[i]), "precursor_mz": mono_mz,
                "charge": charge, "mobility": mob_val, "mz_array": mz_slice, "int_array": int_slice,
            }

    return _gen(), n_spectra, data.sample_name


def load_mzml_spectra(mzml_path: Path, top_peaks: int):
    try:
        from wine_cyclopep_mzml import iter_mzml_ms2_spectra
    except ImportError:
        st.error("pyteomics is not installed in this environment. "
                 "Add `pyteomics` and `psims` to requirements_app.txt.")
        st.stop()
    gen = iter_mzml_ms2_spectra(mzml_path, top_peaks=top_peaks)
    return gen, None, mzml_path.stem


# ══════════════════════════════════════════════════════════════════════════════
#  UI
# ══════════════════════════════════════════════════════════════════════════════

st.title("🔄 Wine CycloPep")
st.caption("De novo cyclic peptide discovery — upload data, get FDR-validated candidates, "
           "chelation predictions, and 3D conformers.")

with st.sidebar:
    st.header("1 · Input")
    input_type = st.radio("Data type", ["Bruker .d (zipped)", "mzML (Thermo .raw, converted)"])

    uploaded = None
    if input_type == "Bruker .d (zipped)":
        st.caption("Streamlit can only upload files, not folders — zip your `.d` folder first "
                   "(select the .d folder itself and compress it, don't zip its parent directory).")
        uploaded = st.file_uploader("Upload zipped .d folder", type=["zip"])
    else:
        st.caption("Convert Thermo .raw → .mzML first (ThermoRawFileParser or msconvert), "
                   "then upload the .mzML here.")
        uploaded = st.file_uploader("Upload .mzML file", type=["mzml", "mzML"])

    st.header("2 · Search parameters")
    min_aa = st.number_input("Min residues", 2, 20, 2)
    max_aa = st.number_input("Max residues", 2, 20, 9)
    mass_max = st.number_input("Mass ceiling (Da)", 200.0, 5000.0, 1300.0)
    tol = st.number_input("Fragment tolerance (Da)", 0.001, 0.5, 0.02, format="%.3f")
    min_score = st.slider("Min composite score to report", 0.0, 1.0, 0.10)
    top_peaks = st.number_input("Top N MS2 peaks / spectrum", 10, 500, 50)
    max_spectra = st.number_input("Limit spectra (0 = all, use for a quick test)", 0, 1_000_000, 0)
    allowed_aa = st.text_input("Restrict AA alphabet (optional, e.g. GAILVFWM)", "")
    hints = st.text_input("Hint sequences, comma-separated (optional)", "")

    st.header("3 · Structure & chelation")
    do_conformers = st.checkbox("Generate 3D conformers (slow — off by default on the web app)",
                                 value=False)
    no_xtb = st.checkbox("Skip GFN2-xTB refinement (MMFF only, faster)", value=True)
    metals = st.text_input("Metals for chelation prediction", "Fe,Cu,Zn")

    st.header("3b · Cyclization topology")
    search_disulfide = st.checkbox(
        "Also search disulfide-bridged (heterodetic) cyclic peptides",
        value=True,
        help="Adds a second search pass at a different precursor mass window "
             "(-2H instead of -H2O) for peptides cyclized solely by a Cys-Cys "
             "disulfide bridge — invisible to the standard head-to-tail search. "
             "Roughly doubles search time. Every head-to-tail-mass hit is also "
             "now checked against side-chain-lactam / thioether / ester "
             "(depsipeptide) plausibility — see the 'topology' column in results.",
    )

    st.header("4 · FDR statistics")
    n_decoys = st.number_input("Decoys per candidate", 10, 1000, 100)
    fdr_alpha = st.number_input("FDR α", 0.001, 0.5, 0.05, format="%.3f")

    run_btn = st.button("▶ Run pipeline", type="primary", use_container_width=True)

if run_btn:
    if uploaded is None:
        st.warning("Upload a file first.")
        st.stop()

    work_dir = Path(tempfile.mkdtemp(prefix="cyclopep_"))
    try:
        if input_type == "Bruker .d (zipped)":
            zip_path = work_dir / "upload.zip"
            zip_path.write_bytes(uploaded.getvalue())
            with zipfile.ZipFile(zip_path) as zf:
                zf.extractall(work_dir)
            d_candidates = list(work_dir.rglob("*.d"))
            if not d_candidates:
                st.error("No .d folder found inside the uploaded zip.")
                st.stop()
            spectra_iter, n_total, sample_name = load_bruker_spectra(d_candidates[0], top_peaks)
        else:
            mzml_path = work_dir / uploaded.name
            mzml_path.write_bytes(uploaded.getvalue())
            spectra_iter, n_total, sample_name = load_mzml_spectra(mzml_path, top_peaks)

        allowed_aa_clean = allowed_aa.upper().replace(",", "").replace(" ", "") or None
        hint_list = [h.strip().upper() for h in hints.split(",")] if hints else []

        progress = st.progress(0.0, text="Searching spectra …")

        def _cb(n_done, n_est):
            if n_est:
                progress.progress(min(n_done / n_est, 1.0), text=f"Searching spectra … {n_done}/{n_est}")

        with st.spinner("Running candidate search …"):
            all_candidates, seen_canonical, n_seen, n_searched = core.find_all_cyclic_candidates(
                spectra_iter, min_aa=min_aa, max_aa=max_aa, mass_max=mass_max, tol=tol,
                min_score=min_score, allowed_aa=allowed_aa_clean, hint_sequences=hint_list,
                max_spectra=(max_spectra or None), search_disulfide=search_disulfide, progress_cb=_cb,
            )
        progress.empty()

        st.info(f"Spectra seen: {n_seen} | In mass range: {n_searched} | "
                f"Raw candidates: {len(all_candidates)} | Unique sequences: {len(seen_canonical)}")

        if not all_candidates:
            st.warning("No cyclic peptide candidates found. Try lowering the min score or "
                       "widening the fragment tolerance in the sidebar.")
            st.stop()

        out_dir = work_dir / "results"
        with st.spinner("Computing FDR statistics, chelation" +
                        (", and 3D conformers (this can take a while) …" if do_conformers else " …")):
            result = core.write_all_outputs(
                all_candidates, seen_canonical, out_dir, sample_name=sample_name,
                n_spectra=n_seen, n_searched=n_searched, n_decoys=n_decoys, fdr_alpha=fdr_alpha,
                metals=metals, do_conformers=do_conformers, no_xtb=no_xtb, tol=tol,
            )

        st.success(f"Done — {result['n_candidates']} candidates, {result['n_unique']} unique sequences.")

        tab1, tab2, tab3, tab4 = st.tabs(
            ["Unique sequences", "All candidates", "Chelation", "Summary"]
        )
        with tab1:
            df = pd.DataFrame(result["tables"]["unique_cyclic_sequences"])
            st.dataframe(df, use_container_width=True)
        with tab2:
            df = pd.DataFrame(result["tables"]["cyclic_candidates"])
            st.dataframe(df, use_container_width=True)
        with tab3:
            if "chelation_report" in result["tables"]:
                df = pd.DataFrame(result["tables"]["chelation_report"])
                st.dataframe(df, use_container_width=True)
        with tab4:
            st.text(result["summary"])

        # ── Download everything as one zip ──────────────────────────────────
        zip_out = work_dir / "wine_cyclopep_results.zip"
        with zipfile.ZipFile(zip_out, "w", zipfile.ZIP_DEFLATED) as zf:
            for f in out_dir.rglob("*"):
                if f.is_file():
                    zf.write(f, f.relative_to(out_dir))
        st.download_button("⬇ Download all results (.zip)", data=zip_out.read_bytes(),
                           file_name="wine_cyclopep_results.zip", mime="application/zip",
                           use_container_width=True)

    finally:
        # Clean up the temp working directory (uploaded raw data + outputs)
        # after results are packaged for download, so nothing lingers on
        # shared Streamlit Cloud storage between sessions.
        shutil.rmtree(work_dir, ignore_errors=True)
else:
    st.markdown(
        "Upload a Bruker `.d` folder (zipped) or an `.mzML` file in the sidebar, "
        "set your search parameters, and click **Run pipeline**."
    )

# Side analyses (not part of the slide reproduction)

These files stay in the repository for traceability, but they use different data, a different phase method, or
address the presentation's *future work* (slide 26). [SLIDE_VALIDATION_REPORT.md](SLIDE_VALIDATION_REPORT.md) does not
cite them as evidence for or against the slides.

| Files | What it is | Why it is outside the reproduction |
|---|---|---|
| `analyze_single_cell.py`, `export_pal.R`, `pal_phase_contrast.py`, `pal_clock_genes.txt`, `deck_validation/` (Pal-based parts) | Phase from a normal-reference **PCA** on the Pal et al. breast atlas (GSE161529) | Not the slides' modified CYCLOPS, and not their Census cohort. `deck_validation/audit_phase_tables.py` (rank checks of the printed tables) is still used. |
| `pal_heldout_peaks.py`, `pal_pooled_peaks.py`, `pal_peak_uncertainty.py`, `pal_peak_recovery.py`, `pal_donor_peak_contrast.py`, `deck_validation/slide25_shared_cap_donor_contrast/` | Kinase (CSNK1D/E) peak-separation tests on PCA phases | A deep dive into one detail of slide 25, using a different phase method. CSNK1D/E mRNA is not expected to oscillate strongly, so their peaks have little biological meaning. |
| `validate_timed_hepatocytes.py`, `timed_four_mouse_holdout.py`, `timed_liver_panel_comparison.py`, `timed_matched_panel_controls.py`, `select_atger_panel.py`, `atger_liver_panel.tsv`, `timed_hepatocytes.md` | Held-out collection-time benchmark in mouse hepatocytes (Droin et al., GSE145197) with PCA and ridge regression | Slide 26 future work, done with a different method. It does not validate the reconstructed autoencoder. |
| `hpc/buffa_gpu_hpc/`, `Circadian_CYCLOPS_GPU_Continuation.ipynb`, `Circadian_Validation_Colab.ipynb`, `census_cyclops/review_bundle.py`, `census_cyclops/robustness_checkpoint.py` | Execution infrastructure | Needed to run fits; makes no scientific claim. |

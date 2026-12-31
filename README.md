# Resting-state EEG microstates, squared PLI and network-based inference

These MATLAB functions implement selected EEG methods from [Hwang et al., European Archives of Psychiatry and Clinical Neuroscience 277(1), article 17 (2027, published online 15 December 2026)](https://doi.org/10.1007/s00406-026-02441-5). They compare healthy controls (HC) and groups with major depressive disorder (MDD), bipolar disorder (BD) and schizophrenia (SZ). They have not been validated for clinical decisions.

The [related 2025 study](https://doi.org/10.1139/jpn-25-0078) used four classes (A, B, C and E), 50 randomly sampled two-second epochs per class and conventional PLI. This repository addresses the five-class study using pooled squared PLI.

## Synthetic checks

Run these commands from the repository root in MATLAB R2024b. Neither example needs EEG files or EEGLAB.

```matlab
run('examples/demo_synthetic_unbiased_pli2.m')
run('examples/demo_synthetic_npcnbs.m')
```

The first example requires Signal Processing Toolbox. It tests the production estimator on a phase-lagged pair and a control, checks symmetry, zero truncation, invalid pairs and block size, and tests temporal features across an unlabeled interval. The second requires Statistics and Machine Learning Toolbox. It reports the locations of two new temporary directories for synthetic inputs and results. The non-study settings warning is expected. Its 24 observations, four channels and 99 permutations exercise all 15 contexts, both post hoc branches, independent least-squares checks and invalid-input rejection. The results are unsuitable for scientific inference.

## Environment for private recordings

Use a separate MATLAB session. Install each dependency separately and record all versions. Keep recordings, manifests, results and logs outside the repository. Load only trusted MAT and SET files. Outputs may contain participant-level signals, groups, pseudonyms, paths and QC traces.

| Stage | Required tools |
|---|---|
| Preprocessing | MATLAB R2024b, Signal Processing, Wavelet and Statistics and Machine Learning Toolboxes, [EEGLAB](https://sccn.ucsd.edu/eeglab/) with Neuroscan CNT import, firfilt, clean_rawdata and ICLabel |
| Artifact removal and reference | AAR with `sobi_ifc`, `sobi`, `eog_fd`, `fd` and AAR-specific `pca.m`, plus REST with `ref_infinity`. Verify `which pca -all` before use. |
| Segments and archives | EEGLAB, an authorized 62-channel CED montage and [MICROSTATELAB](https://github.com/ThomasKoenigBern/microstates) for the separate fitting step |
| Connectivity and statistics | EEGLAB with firfilt for continuous filtering, Statistics and Machine Learning Toolbox for the general linear models |

Serial processing is the default. Parallel Computing Toolbox is optional. The montage, original environment, fitted maps, supplementary protocols and participant data are not distributed here.

## Analysis workflow

Initialize the required toolboxes, add the code from the repository root and change to a private study directory.

```matlab
addpath(genpath(fullfile(pwd, 'matlab')))
studyDir = uigetdir(pwd, 'Select the private study directory');
assert(~isequal(studyDir, 0))
cd(studyDir)
preprocessing = preprocess_eyes_closed_eeg_rest();
segments = extract_qc_ranked_90s_segments();
```

1. Place continuous, pseudonymized eyes-closed CNT files in `data/raw_cnt` and the ordered montage in `resources/channel_locations_62ch.ced`. The default assumes an eyes-closed recording from the first sample. For mixed recordings, supply verified bounds in seconds using `preprocess_eyes_closed_eeg_rest(startSec, endSec)` with an exclusive endpoint. The previous fixed 220-second offset would leave only 20 seconds of a four-minute recording. Use separate batches for recordings with different boundaries.
2. Preprocessing applies a 1–40 Hz FIR filter, resamples to 128 Hz, checks channels before and after wavelet artifact attenuation, removes ocular components with SOBI and muscle components with extended Infomax and ICLabel, interpolates excluded channels and applies REST. [Supplement S1](https://link.springer.com/article/10.1007/s00406-026-02441-5) specifies subtraction of the eight-level bior4.4 artifact reconstruction and channel-correlation cutoffs of 0.10 and 0.485. The 5% limit on rejected channels is an additional implementation safeguard. The 90-second selection uses one-second steps and includes the final valid window. Review the QC summary before fitting. The highest-scoring segment can be flagged. Begin each batch with empty output folders.
3. Perform the study's microstate analysis separately in MICROSTATELAB (article pp. 4–6). Use GFP peaks, polarity-invariant modified AAHC for 4–7 classes, group and grand means, and quantitative sorting against the Custo templates. Supplement S2 describes class-wise Mahalanobis screening in MDS space with a Bonferroni-adjusted F criterion, visual outlier review, template regeneration and model selection. Backfit the common five-class template at GFP peaks and interpolate to sample labels A–E. Verify class order across participants. The archive function checks existing datasets and cannot establish that the maps were fitted correctly.
4. Store the completed datasets in `ALLEEG`. Use the command below in that session. Restrict each connectivity input folder to one group's individual sets. Include a private `subject_manifest.csv` there with one `FileName` and globally unique pseudonymous `ID` per input set. IDs begin with a letter and contain only letters, digits, underscores and hyphens. Never use clinical record numbers or names. Each set must contain 62 channels, 11,520 samples at 128 Hz and one label per sample in `EEG.msinfo.MSStats(5).MSClass`.

```matlab
archive = archive_microstate_completed_sets(ALLEEG, studyDir);
groupDir = uigetdir(studyDir, 'Select the individual sets for one group');
assert(~isequal(groupDir, 0))
workbook = compute_microstate_unbiased_pli2(groupDir);
```

5. Repeat the connectivity calculation for each group. Copy each workbook into `data/study_root` as `microstate_PLI_pooledUnbiasedPLI2_GROUP.xlsx`, replacing `GROUP` with HC, MDD, BD or SZ. Preserve sheet names and identical edge order. Join the `Temporal` rows by `ID` to education in years (`Education`) and numeric `Group` (0 HC, 1 MDD, 2 BD, 3 SZ). Write one row per participant to the `demographic` sheet of `data/study_root/demographic_data.xlsx`. Keep all 15 features at full precision. Run `cfg = run_microstate_pli_npcnbs();` and inspect `cfg.outputDir` for workbook, summary and MAT results. Only use completed runs.

## Estimation and interpretation

- **Temporal features**. Following Supplement S2.4, each labeled run contributes to mean duration in milliseconds and appearances per labeled second. Coverage is a percentage. A zero label interrupts a run and is excluded from labeled time. Boundary runs count at their observed lengths. This choice can shorten mean durations compared with routines that discard incomplete endpoint runs. Avoid mixing extraction conventions.
- **Connectivity**. Filter the continuous 90-second segment separately at 4–8, 8–12 and 12–30 Hz. Compute boundary-extended Hilbert phases before pooling by class (pp. 6–8 and Supplement S3). For signed lags $x_t = \mathrm{sign}(\sin(\Delta\phi_t))$, the raw estimate is $[(\sum x_t)^2-\sum x_t^2]/[N(N-1)]$ for $N\ge2$. The inferential matrix truncates this estimate at zero. Truncation can introduce positive bias, and temporal dependence limits the interpretation of finite-sample unbiasedness. Review low occupancy flags.
- **Inference**. Education-adjusted Freedman–Lane tests use 10,000 permutations. Benjamini–Hochberg adjustments cover the 15 temporal tests and, separately, all performed pairwise tests after omnibus screening. Network inference uses all 1,891 edges in each of 15 conditions with common permutation indices. Supplement S4.3 defines components by parametric edge p < 0.01 and measures their extent by edge count. Fisher nonparametric combination pools five state statistics per band. Maximum-statistic correction covers the three primary band tests. Only bands with corrected p < 0.05 proceed to localization. The same strict cutoff applies to the subsequent family-wise tests. Component and edge post hoc tests each correct across the selected masks and six contrasts. These explanatory comparisons condition on masks selected on the same data. Check residual exchangeability, design rank and group-by-education diagnostics.
- **Scope**. Cohort construction, demographic comparisons, model selection and clinical partial correlations with exploratory bootstrap analyses (pp. 8–9 and Supplement S4.4) are outside these functions. Synthetic checks cannot establish replication of the article's effect sizes or significance. The article's data availability statement directs requests to the corresponding authors, subject to institutional and ethical restrictions.

## Citation

```bibtex
@article{hwang2027microstate,
  author  = {Hwang, Hyeon-Ho and Choi, Kang-Min and Yang, Chaeyeon and Kim, Seunghu and Kim, Sungkean and Lee, Seung-Hwan},
  title   = {Shared and distinct {EEG} microstate patterns and functional connectivity in major depressive disorder, bipolar disorder, and schizophrenia},
  journal = {European Archives of Psychiatry and Clinical Neuroscience},
  year    = {2027},
  volume  = {277},
  number  = {1},
  pages   = {17},
  doi     = {10.1007/s00406-026-02441-5}
}
```

## License

The [MIT License](LICENSE) covers the repository's original code. The adapted `PadSignal` and `PaddedHilbert` functions retain separate BSD licenses in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). External software, the publication, and the study data retain their respective terms. See [CITATION.cff](CITATION.cff).

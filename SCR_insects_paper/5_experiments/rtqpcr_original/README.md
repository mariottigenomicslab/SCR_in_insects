# Authors' RT-qPCR script (boosting figure, main Figure 6)

`SCR_boost_luc_vs_mRNA_paired.R`: the authors' original script, unchanged. `../15_boost_rtqpcr.R` runs it with
only the package loading and the input/output paths replaced, and one methodological change decided by the authors
(2026-12-11): reporter mRNA = 2^(Cq_GFP - Cq_Rluc), i.e. normalised to the co-transfected GFP transfection control only.
Input: `1_input_data/source/data/inputs/rtqpcr/HEK_vs_S2_per_replicate.csv` (per-replicate Cq and Rluc values).
The step from the instrument exports to this per-replicate table is not part of the release.

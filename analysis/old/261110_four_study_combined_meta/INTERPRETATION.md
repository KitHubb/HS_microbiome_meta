# Interpretation of the four-study combined analysis

## What was combined

The Schneider 2020, Naik 2020, Lam 2021, and McCarthy 2022 QIIME2 outputs were merged at GG2 genus level. The archival union contains 363 samples and 1,470 genus columns. The primary HS-case versus healthy-control analysis contains 226 samples from 94 study-specific subjects: Schneider 42, Naik 68, Lam 13, and McCarthy 103.

ASVs were not pooled because Naik sequenced V1-V3 while the other studies sequenced V3-V4. For the primary cross-region model, a genus had to have prevalence >=10% and total count >=10 in every one of the four studies; 17 genera met this strict `core4` definition.

## One-stage merged model

The sample-level mixed model adjusted for study, harmonized body site, and repeated observations within subject. Thirteen of 17 core genera had BH FDR <0.05.

The strongest HS-enriched signals were Peptoniphilus_A (CLR effect +2.28; FDR 3.26e-11), Porphyromonas_A (+2.12; FDR 2.12e-6), Finegoldia (+1.51; FDR 3.34e-6), Prevotella (+1.49; FDR 5.26e-5), Ezakiella (+1.58; FDR 5.78e-4), and Anaerococcus (+0.97; FDR 0.0068).

The strongest healthy-control-enriched signals were Cutibacterium (HS-case effect -3.45; FDR 2.64e-13), Acinetobacter (-2.31; FDR 2.21e-6), Neisseria_563205 (-1.53; FDR 4.69e-6), Paracoccus (-1.63; FDR 1.40e-5), and Streptococcus (-1.49; FDR 6.46e-4).

## Robustness

The one-stage sample-level effects closely matched the earlier two-stage random-effects meta-analysis: Spearman rho=0.978 and the direction agreed for 16/17 core genera. The sole direction disagreement was Corynebacterium, which was non-significant in both approaches. This supports Peptoniphilus_A, Cutibacterium, Porphyromonas_A, Finegoldia, Acinetobacter, Prevotella, Ezakiella, and Streptococcus as the most defensible cross-study signals.

## Limits

The values are CLR differences, not absolute microbial loads or fold changes. The genus-level merge reduces but cannot eliminate primer-region and protocol effects. `study_id` is therefore retained in the inferential model, and the study-adjusted CLR/PCA outputs are visualization-only. Negative and mock controls are retained in the archival metadata/table but excluded from the biological primary model. Because comparable negative controls are not available for every study, the merged analysis does not claim a uniform four-study decontamination step.

# HS skin microbiome meta-analysis — 분석 지침

화농성 한선염(Hidradenitis suppurativa, HS) 피부 16S rRNA amplicon 공개 데이터를 같은 기준으로 다시 처리하여 연구 간 재현되는 신호를 확인하는 메타분석이다. 모든 작업 전에 이 문서를 먼저 읽는다.

## 0. 지침 우선순위

1. 이 문서의 **프로젝트 규칙**(아래 1–9절과 기록)
2. 공통 지침 [clinical-microbiome-agents-md](https://github.com/KitHubb/clinical-microbiome-agents-md)
   - [AGENTS.md](https://github.com/KitHubb/clinical-microbiome-agents-md/blob/main/AGENTS.md): 사용자 확인 기준, 연구설계, batch·confounding, 코딩, 검증
   - [amplicon/AGENTS.md](https://github.com/KitHubb/clinical-microbiome-agents-md/blob/main/amplicon/AGENTS.md): phyloseq 규칙, QC, diversity
   - [amplicon/DECONTAM.md](https://github.com/KitHubb/clinical-microbiome-agents-md/blob/main/amplicon/DECONTAM.md): 오염 제거 방법 선택과 승인 절차
   - [HTML_REPORT_AGENTS.md](https://github.com/KitHubb/clinical-microbiome-agents-md/blob/main/HTML_REPORT_AGENTS.md): HTML 보고서 문체·형식
3. 공통 지침은 단일 코호트 임상 연구 기준이다. **연구(study)는 이 프로젝트에서 제거할 nuisance batch가 아니라 설계의 기본 단위**이므로, 공통 지침의 batch 규칙은 4절에 맞춰 적용한다.

## 1. 연구 질문과 범위

- 1차: HS 병변(HSL) vs 건강 대조군(HC)의 genus 조성 차이가 연구 간에 재현되는가?
- 2차(탐색): HSL vs HS 비병변(HSN) paired 비교.
- 확인 질문: 기존 HS 연구에서 보고된 구강·장 유래 혐기균(Peptoniphilus, Porphyromonas, Prevotella, Finegoldia, Anaerococcus) 증가와 Cutibacterium 감소가 low-biomass 오염에서 비롯된 것은 아닌가?
- 대상: 사람 HS 피부 세균 16S amplicon, 공개 FASTQ와 sample mapping이 있는 동료심사 연구(2015년 이후).
- 범위 밖: biopsy 단독 연구의 swab 연구와의 통합, ASV 수준 교차 연구 병합, 진단 모델의 임상 적용 주장.

## 2. 폴더 구조와 파일 규칙

프로젝트 루트는 `04_Analysis/`(`04_Analysis.Rproj` 위치)이다.

```
04_Analysis/
├── AGENTS.md
├── analysis/
│   ├── NN_목적.Rmd            # 새 분석 Rmd (예: 01_dataset_inventory.Rmd)
│   ├── Rscript/               # Rmd에서 source()하는 R 스크립트·함수
│   └── old/YYMMDD_목적/       # 이전 분석 스크립트 보관 (읽기 전용)
├── result/
│   ├── NN_목적/               # 해당 Rmd의 최종 결과만
│   └── old/                   # 이전 결과 보관 (읽기 전용)
├── docs/                      # 문헌 선별표, 메타데이터 사전, 회의 메모
└── data/metadata/             # 공개 보충자료에서 확인한 임상 메타데이터 후보·출처 점검표
```

- 루트에 새 폴더를 만들지 않는다. 필요해 보이면 먼저 질문한다.
- `analysis/old/`, `result/old/`는 참고용이다. 수정·삭제하지 않으며, 그 안의 스크립트는 옛 상대경로를 쓰므로 그대로 실행하지 않는다.
- 새 Rmd 번호와 결과 폴더 이름을 맞춘다(`analysis/03_alpha_beta.Rmd` → `result/03_alpha_beta/`).
- 경로는 `here::here()` 또는 Rmd setup의 `project_root` 기준으로 쓰고 `setwd()`를 쓰지 않는다.
- 기존 `.R`/`.Rmd`를 고칠 때는 공통 지침의 backup → 부분 patch → 검증 후 backup 삭제 절차를 따른다.

## 3. 데이터셋과 선정 상태

| Study | 시료 | 16S 영역 | 주 분석 n | 상태 | 사유 |
|:--|:--|:--|--:|:--|:--|
| Schneider 2020 | swab + glue | V3–V4 | 42 | 포함 | |
| Naik 2020 | swab | V1–V3 | 68 | 포함 | 비병변 없음, 중증도 정보 있음 |
| Lam 2021 | swab | V3–V4 | 13 | 포함 | PCoA에서 다른 연구와 분리됨 |
| McCarthy 2022 | swab | V3–V4 | 103 | 포함 | |
| Ring 2017 | biopsy | (18S 포함) | – | 제외 | biopsy 단독; blank 9개 있음, 18S read 분리 필요 |
| Guenin-Macé 2020 | biopsy | – | – | 제외 | biopsy 단독, control·메타데이터 부족 |
| Hsu 2022 | swab | V3–V4 | 43 (HS 33, HC 10) | 포함 | 2026-11-29 추가. 병변 상태·부위 NR → HS는 HSU |
| Pardo 2024 | – | – | – | 제외 | HC 없음 |
| Lev-Tov 2026 | – | – | – | 제외 | HC 없음, 공개 데이터 구성 불일치(raw 97개) |

- 04와 05 one-stage는 Schneider 2020, Naik 2020, Lam 2021, McCarthy 2022, Hsu 2022의 5개 연구다. 05 two-stage·forest는 Lam을 제외한 4개 연구다. 실행 완료된 06 버전 2는 Schneider·Naik·McCarthy 3개 연구이며, 현재 06 Rmd는 사용자 후속 결정에 따라 Hsu를 추가한 4개 연구 코드 초안이다(미실행). 01–03은 처리된 8개 연구를 모두 다룬다.
- 이전 통합(참고): 4개 연구, 226 시료 / 94명(HS 124, HC 102).
- 문헌 tier: A = FASTQ와 메타데이터 보유, B = FASTQ는 있으나 메타데이터 불충분, C = FASTQ 비공개.
- 선정 기준은 결과를 보고 바꾸지 않는다. 연구를 추가·제외할 때는 사유와 함께 아래 기록에 남기고 사용자 확인을 받는다.
- 입력 위치: `../03_Results/preprocess/<연구>/qza_qzv/`(feature-table.qza, taxonomy-GG2.qza)와 `metadata/*_qiime_metadata.tsv`. 서버 원본은 `/data/home2/ksy/261001_HS_meta_analysis/03_Results/`. 파일 목록과 해시는 `FILE_MANIFEST.tsv`, `SHA256SUMS.txt`.

### 메타데이터 열

- 필수: `study_id`, `SampleID`, `subject_id`(study 접두어를 붙인 고유 ID), `group`(HSL/HSN/HC), `body_site`(원래 값과 통일 값 분리), `sample_type`(swab/glue/pluck/biopsy), `control_type`(true/NC/PCR NTC/mock), `region`, `platform`
- 권장: `age`, `sex`, `BMI`, `smoking`, `Hurley_stage`
- 기록만: 치료(항생제·biologics). 보정 변수로 쓰기 전에 연구 간 결측 패턴을 먼저 보고한다.
- 연구별 메타데이터 완성도 표(Supplementary Fig. 1 후보)를 먼저 만든다.

## 4. 메타분석 설계 원칙

- **ASV를 연구 간에 합치지 않는다.** DADA2는 연구별로 따로 돌리고, 같은 taxonomy DB로 genus까지 collapse한 뒤 union하고 빈칸은 0으로 둔다. V1–V3(Naik)와 V3–V4는 genus 수준에서만 비교한다.
- **study는 항상 모형에 남긴다.** study를 batch correction으로 지우고 pooled 검정을 주 결과로 쓰지 않는다. batch 보정(MMUPHin, ConQuR)은 민감도 분석으로만 하고 보정 전후 ordination을 함께 보인다.
- 연구별 결과와 통합 결과를 같이 보고한다. 연구가 적을 때는 연구별 효과와 forest plot을 우선한다.
- 주 분석(one-stage mixed model) 1개와 민감도 분석(two-stage random-effects meta-analysis, `metafor`) 1개로 시작한다. 두 결과의 방향 일치율과 상관을 보고한다.
- 반복측정: 한 대상자의 여러 부위·병변/비병변 시료는 독립이 아니다. 시료 수와 대상자 수를 항상 따로 보고하고, subject random effect를 쓴다. PERMANOVA는 대상자 안 비교(HSL vs HSN)에만 `strata = subject_uid`를 쓰고, 대상자 간 비교(HS vs HC)는 대상자 평균 조성으로 검정한다(strata를 쓰면 대상자 간 permutation이 일어나지 않는다). 반복을 반영하지 못한 검정은 "참고용"으로 표시한다.
- `HS_case`는 연구마다 HSL 또는 미분류 HS가 섞여 있다. HSL과 같은 뜻으로 쓰지 않으며, 정의를 결과마다 명시한다.
- body site는 각 연구 안에서 두 군에 모두 있는 부위만 주 분석에 쓴다. 통일 규칙은 docs에 표로 남긴다.
- 연구 간 heterogeneity(I², τ²)와 연구 하나를 뺀 leave-one-study-out 결과로 견고성을 판단한다. 가장 작은 p값을 기준으로 방법을 고르지 않는다.
- 해석은 CLR 차이(상대 조성)로 한다. 절대량이나 fold change로 쓰지 않는다.

## 5. 처리 기준 (기존 설정, 변경 시 사용자 확인)

이전 분석(`result/old/four_study_combined`)의 설정이다. 재분석의 출발점으로 쓰되, 바꿀 때는 이유를 적고 사용자 확인을 받는다.

| 단계 | 기존 설정 | 확인 필요 사항 |
|:--|:--|:--|
| Trimming | cutadapt, Q > 30 | |
| Denoising | DADA2, 연구별. **영역별 고정 길이·maxEE 4/4**(V3–V4 260/220, Ring 230/220, V1–V3 260/250; `Output_fixed_*`) — 2026-11-29 결정 | |
| Taxonomy | Greengenes2 2024 | GTDB 대안 여부 |
| Depth | genus-assigned reads ≥ 1,000 | 연구별 탈락 시료가 특정 군에 몰렸는지 |
| Genus filter | 모든 연구에서 prevalence ≥ 10% 그리고 total ≥ 10 (`core4`, 17 genera) | 연구 수가 바뀌면 다시 계산 |
| Transform | CLR (pseudocount 확인) | |
| 주 모형 | `genus CLR ~ group + study + body_site + (1 \| study:subject)`, BH | |
| Alpha | rarefy 후 Observed, Shannon | rarefy depth |
| Beta | Aitchison (rarefy 없음) | Bray–Curtis 병행 여부 |

- Rarefaction depth, filter threshold, covariate, body-site 통일 규칙, decontam 방법은 사용자 확인 전에 확정하지 않는다. depth는 코드 한 줄의 상수로 노출한다.
- Taxon 이름의 DB 접미사(`Peptoniphilus_A`, `Neisseria_563205`)는 결과 표에 그대로 두고, 그림 라벨에서만 정리할지 사용자에게 묻는다.

## 6. 오염 제거

- low-biomass 피부 시료이므로 오염 평가는 핵심 확인 질문이다. 공통 [DECONTAM.md](https://github.com/KitHubb/clinical-microbiome-agents-md/blob/main/amplicon/DECONTAM.md)를 따른다.
- 연구별로 negative control(extraction blank, PCR NTC), mock, DNA 정량값 유무를 먼저 표로 정리한다. 현재 NC 보유 후보는 Schneider, Naik, McCarthy(확인 필요)와 Ring(blank 9개)이다.
- decontam은 **연구별로** 수행한다. 연구 간 pooled decontam은 하지 않는다.
- 모든 연구에 같은 오염 제거를 적용할 수 없으면 "통일된 decontam 적용"이라고 쓰지 않는다. 오염 제거 전 결과와 NC 보유 연구만의 제거 후 결과를 나란히 보고한다.
- 핵심 혐기균이 NC에서 검출되는지, 제거 후에도 HS 방향이 유지되는지를 별도로 확인한다.

## 7. 분석과 그림 계획

| 그림 | 내용 | 참고 |
|:--|:--|:--|
| Fig. 1 | A 연구 선정 흐름(PRISMA식), B–C 연구별 계통 조성, D–F 연구별 효과 크기·다양성·AUC | MetaIBS (npj Biofilms Microbiomes 2024), Duvallet 2017 |
| Supp. Fig. 1 | 연구별 메타데이터 완성도 | |
| Fig. 2 | DA forest plot(연구별 + pooled)과 genus heatmap | Genome Biol 2021 Fig. 5, Manghi 2026 Fig. 2 |
| Fig. 3 | ML 비교: 연구 내 CV(80/20), 연구 간 CSV(pairwise), LOSO | Thomas 2019, Romano 2025, `SIAMCAT` |

- DA는 MaAsLin3, ANCOM-BC2, ALDEx2의 공통 결과를 비교하되, 주 결과는 위 mixed model 하나로 둔다.
- ML은 Random forest LOSO의 AUROC를 주 지표로 하고, 임상 변수만 / microbiome만 / 둘 다 쓴 모델을 비교한다. 대상자 단위로 train/test를 나눈다.
- PCoA는 비교별로 따로 그리고 PERMANOVA 통계는 `annotate(x = -Inf, y = -Inf)`로 왼쪽 아래에 둔다. 타원은 분포 표시일 뿐 유의성 근거가 아니다.
- 조성 그림은 개별 시료(sample view) 다음에 그룹 평균(mean view)을 보인다. 그룹 평균은 대상자 안에서 먼저 평균한 뒤 연구·군 안에서 대상자 가중치를 같게 한다.
- facet은 한 줄(`nrow = 1`), strip에는 짧은 그룹명만 둔다. 같은 군·연구는 모든 그림에서 같은 색과 순서를 쓴다.
- 그림 스타일(2026-11-29 사용자 결정, 04의 `style` chunk가 기준):
  - 그룹 색(Paul Tol 계열): HC `#4477AA`, HS·HSL `#CC3311`, HSN `#EE7733`, HSU `#AA3377`.
  - Genus 색은 문(phylum) 계열: Actinobacteria 초록, Firmicutes(Bacillota*) 파랑, Proteobacteria(Pseudomonadota) 보라, Bacteroidetes(Bacteroidota) 갈색, 그 밖의 문 진회색, Other `#BDBDBD`. 같은 문 안에서는 많은 genus일수록 진하다(Kong 2012 Genome Res Fig. 2 참고, 2026-11-29 사용자 결정).
  - 연구 색(통합 그림): Schneider `#332288`, Naik `#88CCEE`, Lam `#44AA99`, McCarthy `#CC6677`, Hsu `#DDCC77`.
  - 논문형 미니멀: 그림 안에 제목·부제·캡션을 넣지 않고 설명은 Rmd 본문에 쓴다. `theme_classic` 기반, Arial 11pt, strip 굵게·배경 없음, 범례 하단. 통계는 패널 모서리에 약 8.5pt로 쓴다.
  - 크기: alpha 13×9, 연구별 beta 11×10(pilot과 같음). 조성은 pilot의 세로 절반(군 평균 13×3.5, 시료별 16×3.5 in, 범례 오른쪽). 통합 PCoA 12×8, Aitchison 타원판 8×8 in.
  - 통합 PCoA는 MetaIBS(npj Biofilms Microbiomes 2024) Fig. 1 배치: 위 줄 연구 색, 아래 줄 HS/HC 색, 오른쪽 아래에 PERMANOVA R²·p 표.

## 8. 통계·출력 규칙

- seed 42, PERMANOVA 9,999회, `betadisper()`/`permutest` 999회, Wilcoxon `exact = FALSE`.
- p와 BH q를 항상 함께 보고한다. 열 이름은 `p`, `q`이며 검정군(BH 보정 묶음)을 결과마다 적는다.
- 판정: `q < 0.05` 유의 / `p < 0.05`이면서 `q ≥ 0.05` 명목상 유의 / 그 외 차이 없음.
- 표시 형식: 소수 4자리에서 끝의 0을 지우고 0.0001 이하는 `<0.0001`. 지수 표기를 쓰지 않는다. CSV에는 반올림하지 않은 값을 저장한다.
- 그림은 ggplot 객체를 `print()`해 보고서에 직접 출력하고, 필요할 때만 그 뒤에 PNG(300 dpi, `ragg`)와 PDF(`cairo_pdf`)로 저장한다(2026-11-29 사용자 결정). 그림 생성 코드는 출력 위치 바로 위에 둔다.
- 중간 객체는 `.rds`로 따로 저장하지 않는다. 최종 통계 workbook, 최종 그림, 최종 HTML만 `result/NN_목적/`에 날짜를 붙여 저장한다.
- 사용자 확인 전에는 결과 저장 코드(`write_*`, `saveRDS`, `ggsave`, 결과 폴더 생성)를 실행하지 않는다.
- 렌더링은 `C:/Program Files/R/R-4.5.2/bin/Rscript.exe` 전체 경로와 `RSTUDIO_PANDOC` 설정으로 하고, 렌더 성공만이 아니라 HTML에 실제로 표시된 그림·표를 확인한다. `sessionInfo()`를 남긴다.

## 9. 코드 작성

- 공통 지침의 R coding style을 따른다: tidyverse 우선, `dplyr::` 등 namespace 명시, 기존 패키지 함수 우선(`phyloseq`, `vegan`, `MMUPHin`, `metafor`, `SIAMCAT`, `Maaslin3`).
- 한 번만 쓰는 함수·wrapper·config 목록을 만들지 않는다. 여러 Rmd에서 반복되는 처리만 `analysis/Rscript/`에 둔다.
- phyloseq: `subset_samples()` 대신 `prune_samples()`, `taxa_are_rows()` 확인, S4 객체에 `as.data.frame()` 대신 `data.frame()`, 숫자로 시작하는 이름의 `X` 접두어 복원.
- 연구 × 지수 × 비교 반복은 `tidyr::crossing()` + `purrr::pmap_dfr()`로 작성한다.
- 데이터 의미나 처리 기준이 불명확하면 정하지 말고 질문한다.

## 10. 분석 순서와 단계별 계획

`analysis/`의 Rmd 6개를 순서대로 진행한다. 앞 단계의 검증이 끝난 객체만 다음 단계에 넘긴다. 단계 사이에 넘기는 phyloseq `.rds`는 공통 지침의 "중간 객체 저장 금지"의 예외로, 사용자 확인 후 `result/NN_목적/phyloseq/`에 저장한다. 각 단계에서 시료 수·대상자 수·feature 수·read 수의 전후를 표로 남긴다.

| 단계 | Rmd | 입력 | 넘기는 객체 |
|:--|:--|:--|:--|
| 1 | `01_import.Rmd` | 연구별 QIIME2 `table.qza`, `taxonomy.qza`, 메타데이터 | 연구별 original phyloseq |
| 2 | `02_preprocessing.Rmd` | 01 original | 연구별 taxonomy-filtered phyloseq |
| 3 | `03_decontamination.Rmd` | 02 filtered | 연구별 decontam phyloseq (NC 있는 연구) |
| 4 | `04_basic_analysis.Rmd` | 02·03 | 결과 표·그림만 |
| 5 | `05_meta_analysis.Rmd` | 02·03 | genus 통합 table, 결과 표·그림 |
| 6 | `06_machine_learning.Rmd` | 05 genus 통합 table | 결과 표·그림 |

### 01_import — 모든 데이터를 phyloseq으로

- 목적: 수집한 9개 데이터셋을 제외 연구까지 포함해 같은 형식의 phyloseq으로 만든다. 제외 여부는 이후 단계에서 적용한다.
- 방법: `qiime2R::qza_to_phyloseq()`로 연구별 table·taxonomy를 읽는다. 객체 이름은 `phy_<Study><Year>`(예: `phy_Schneider2020`)로 고정한다.
- 메타데이터: 연구별 원본 열은 보존하고, 3절의 필수 열을 통일된 이름으로 추가한다. `subject_id`에 study 접두어를 붙인다. control 시료(NC, NTC, mock)를 `control_type`으로 표시한다.
- 검증: table과 메타데이터의 SampleID 일치(누락·중복), 연구별 시료·대상자·군·부위·control 수, read depth 요약.
- 산출: 데이터셋 inventory 표(연구 × 시료 수, 대상자 수, 군 구성, control, 영역, platform)와 메타데이터 완성도 표(Supp. Fig. 1 후보).
- 확인할 결정: Ring 2017의 18S read 처리, Lev-Tov 2026 공개 데이터 불일치(raw 97개), Hsu 2022 메타데이터 보완 가능성, `HS_case` 정의(HSL vs 미분류 HS).

### 02_preprocessing — taxonomy 정리와 비표적 제거

`261123_Gutmyco_total/analysis/old/02_preprocessing.Rmd`의 흐름을 따른다.

- Taxonomy 이름 정리: GG2 접두어(`d__`, `g__` 등)를 지우고, 빈 rank는 상위 rank 이름에 `_k`, `_p`, `_c`, `_o`, `_f` 접미사를 붙여 채운다. Species는 `Genus_species` 형식으로 맞춘다.
- 비표적 제거: chloroplast, mitochondria, Eukaryota를 제거한다. Ring 2017은 18S feature를 여기서 분리한다. Archaea와 미분류(Unassigned)를 제거할지는 사용자 확인 후 정한다.
- 이 단계에서는 abundance·prevalence filtering과 rarefaction을 하지 않는다. mock·NC·NTC를 포함한 모든 시료를 유지한다.
- 검증: 연구별 제거 전후 taxa·read 수, 0-read 시료 수, 제거된 feature의 taxonomy 목록.

### 03_decontamination — 연구별 오염 평가

- 연구별 control 현황표: NC 유형(extraction blank, PCR NTC), mock, DNA 정량값, sequencing run.
- 연구 안의 run·batch × 군 교차표를 만들고 교락을 경고한다(공통 지침의 batch confounding table).
- 방법 선택은 [DECONTAM.md](https://github.com/KitHubb/clinical-microbiome-agents-md/blob/main/amplicon/DECONTAM.md) 표를 따른다. 방법·threshold·batch별 실행 여부는 사용자 승인 후 실행한다. threshold sweep(`decontamSensitivity`)은 범위를 확인한 뒤에만 돌린다.
- 핵심 확인: 1절의 혐기균과 Cutibacterium이 NC에서 검출되는지, 제거 전후에 HS vs HC 방향이 유지되는지.
- 산출: 연구별 제거 전후 taxa·read 수, 제거 taxa 목록, 제거 전후 alpha·조성 비교. NC가 없는 연구는 "오염 평가 불가"로 표시한다.

### 04_basic_analysis — 연구별 기초 분석

- 연구마다 따로 분석한다. 연구 간 통합 검정은 05에서 한다.
- Depth 분포와 rarefaction curve를 보이고, rarefy depth는 사용자가 정한다.
- Alpha: Observed, Shannon(rarefy 후). HSL vs HC를 대상자 반복을 반영해 검정하거나, 반영할 수 없으면 "참고용"으로 표시한다.
- Beta: Aitchison(rarefy 없음)과 Bray–Curtis(rarefy). HS vs HC는 대상자 평균 조성으로 PERMANOVA, HSL vs HSN은 `strata = subject_uid`. 둘 다 `betadisper()`.
- 조성: sample view 다음 mean view(대상자 가중).
- HSL vs HSN: paired 시료가 있는 연구에서만 탐색 분석.
- 원 논문의 주요 결론이 재분석에서 재현되는지 표로 대조한다.
- raw(02)와 decontam(03) 결과를 나란히 보인다.

### 05_meta_analysis — 연구 간 통합

- 연구별로 genus collapse → union → 빈칸 0. ASV는 합치지 않는다.
- Core genus filter(모든 연구에서 prevalence ≥ 10%, total ≥ 10) 후 CLR.
- 주 분석: `genus CLR ~ group + study + body_site + (1 | study:subject)`, BH.
- 민감도 분석: 연구별 효과 → `metafor` random-effects, I²·τ² 보고. one-stage와 two-stage의 방향 일치율과 상관.
- 견고성: leave-one-study-out. DA 도구(MaAsLin3, ANCOM-BC2, ALDEx2)의 공통 결과 비교.
- 통합 Aitchison PCoA와 PERMANOVA(`study + group`), 보정 전후 비교(MMUPHin, 민감도 분석).
- Alpha 다양성은 연구별 효과 크기를 통합한다.
- raw와 decontam 버전 결과를 나란히 보고한다.
- 산출: Fig. 1D–F, Fig. 2(forest plot, heatmap).

### 06_machine_learning — 진단 신호의 연구 간 일반화

- `SIAMCAT` Random forest, 입력은 05의 decontam genus 통합 count table. 실행 완료된 버전 2는 Schneider·Naik·McCarthy 3개 연구다. 현재 코드 초안은 Hsu를 더한 4개 연구이며 아직 실행하지 않았다. CLR을 주 결과, 상대조성을 민감도 분석으로 둔다.
- 검증 3가지: 연구 내 대상자 단위 5-fold × 5회, 연구 간 CSV(pairwise train → test), LOSO(하나 빼고 학습 → 빠진 연구 검증). LOSO가 주 결과다.
- 모델은 시료별로 학습한다. 같은 대상자의 시료는 학습·평가 양쪽에 들어가지 않으며, AUROC는 대상자별 예측 점수 평균으로 계산한다.
- 실행 완료된 버전 2의 주 비교는 HS_case(HSL+HSU) vs HC(3개 연구), 별도 비교는 확정 HSL vs HC(Schneider·McCarthy)이며 후보 병변 라벨은 쓰지 않았다. 현재 4연구 코드 초안은 Naik·Hsu의 미검증 후보 라벨을 별도로 적용한다. 해당 결과를 검증된 HSL 분석으로 부르지 않는다.
- 임상 변수 모델은 Naik·McCarthy의 대상자별 age·sex 연결이 없어 보류한다. 이번 결과는 미생물 단독 모델만 포함한다.
- 산출: AUROC와 신뢰구간, 대상자별 예측·CV 분할표, Fig. 3. 결과는 "연구 간 일반화 가능성"으로 해석하고 진단 모델로 주장하지 않는다.

## 기록

### 2026-11-29 — 재구조화 시작

- 기존 `four_study_combined/`(11/10 통합 mixed model, 11/25 Aitchison PCoA)와 `microbiome_pilot/`(11/24 시각화 pilot)을 `result/old/`로 옮기고, 스크립트는 `analysis/old/YYMMDD_목적/`에 날짜별로 보관했다.
- 기존 주요 결과(재분석 전 참고): 17 core genera 중 13개 FDR < 0.05. HS↑ Peptoniphilus_A, Porphyromonas_A, Finegoldia, Prevotella, Ezakiella, Anaerococcus / HC↑ Cutibacterium, Acinetobacter, Neisseria_563205, Paracoccus, Streptococcus. one-stage와 two-stage 결과 Spearman ρ = 0.978, 방향 일치 16/17(불일치 Corynebacterium, 둘 다 비유의).
- HSL vs HSN: 2개 연구 23쌍, 유의한 genus 없음 → 탐색 분석으로 유지.
- Aitchison PCoA에서 study 효과가 크고(Lam 분리) 그룹 차이는 반복된다. alpha 다양성 방향은 연구마다 다르다.
- 남은 일(우선순위 순): ① NC 보유 연구의 연구별 decontam ② 연구별 메타데이터 완성도 표 ③ LOSO ML ④ 임상 메타데이터 연관성 ⑤ shotgun 공개 데이터 확인(현재 없음).
- GitHub: https://github.com/KitHubb/HS_microbiome_meta (2026-11-29 HS_metaanalysis에서 이름 변경)
- 분석 순서를 01_import → 02_preprocessing → 03_decontamination → 04_basic_analysis → 05_meta_analysis → 06_machine_learning으로 정하고, `analysis/`에 YAML header만 있는 Rmd 6개를 만들었다. 단계별 계획은 10절.
- Gutmyco 01·02·03·04 구성을 참고해 Rmd 6개에 초안을 채웠다(실행 전, 문법만 작성). 03은 threshold를 경험적으로 고르므로 단계별 절 구성만 두었다. PERMANOVA strata 규칙을 정정했다: HS vs HC는 대상자 간 비교라 strata를 쓰지 않고 대상자 평균 조성으로 검정한다.
- 01 입력 확정: DADA2는 고정 길이 maxEE 4/4 결과를 쓴다(이전 통합 분석은 연구별 최적·maxEE 2/4). maxEE 4/4가 연구마다 non-chimeric read 유지율이 2–9%p 높다(`03_Results/preprocess/dada2_maxEE24_vs_maxEE44_comparison.tsv`). Lev-Tov 2026은 import하지 않는다. 연구별 메타데이터 표기(lesional, healthy_control, NR 등)를 01에서 HSL/HSN/HC/HSU로 통일한다.
- 최종 분석 연구를 Schneider, Naik, Lam, McCarthy, Hsu의 5개로 정했다. Hsu 2022는 병변 상태·부위가 NR이라 HS 시료가 모두 HSU(병변 미상)이고 부위 보정은 'NR' 한 수준으로 들어간다. 03_Results/preprocess의 qza가 고정 길이 maxEE 4/4 결과임을 denoising-stats 평균으로 확인했다.
- 01·02 실행 완료(작업 환경 R 4.3.3, phyloseq). 8개 연구 phyloseq을 `result/01_import/phyloseq/*_original.rds`, `result/02_preprocessing/phyloseq/*_filtered.rds`로 저장했다. qza는 `qiime2R` 대신 zip을 풀어 rhdf5로 BIOM을 읽는다(biomformat의 HDF5 읽기 오류 회피). 모든 연구에서 table–메타데이터 SampleID가 100% 일치했다. 02에서 chloroplast·mitochondria만 제거되어 read 유지율 99.8% 이상. Archaea(McCarthy 3, Ring 12, Schneider 14)와 Unassigned(Hsu 9, Naik 5, Pardo 5, Ring 40, Schneider 34) feature는 남겨 두었다(제거 여부 미정).

### 2026-11-29 — 작업 인계 (다음 작업 전에 먼저 읽을 것)

#### 현재 상태

| 단계 | 상태 | 산출물 |
|:--|:--|:--|
| 01_import | 완료 | `result/01_import/01_import.html`, `phyloseq/phy_<study>_original.rds` 8개 |
| 02_preprocessing | 완료 | `result/02_preprocessing/02_preprocessing.html`, `phyloseq/phy_<study>_filtered.rds` 8개 |
| 03_decontamination | 절 구성만 있음 | – |
| 04_basic_analysis | 초안(미실행) | – |
| 05_meta_analysis | 초안(미실행) | – |
| 06_machine_learning | 초안(미실행) | – |

- GitHub: https://github.com/KitHubb/HS_microbiome_meta (main, 커밋 `46201d5`). 다른 PC에서는 `git clone` 후 `04_Analysis.Rproj`를 연다.
- 원본 입력 `../03_Results/preprocess/`는 저장소 밖이다. 03부터는 `result/02_preprocessing/phyloseq/`만 있으면 되고, 01을 다시 돌릴 때만 이 폴더가 필요하다.
- 필요한 R 패키지: `phyloseq`, `tidyverse`, `rhdf5`, `Matrix`, `rprojroot`, `vegan`, `decontam`, `decontamSensitivity`(03), `lmerTest`, `metafor`(05), `SIAMCAT`(06).

#### 01·02 결과 요약 (true 시료 기준)

| 연구 | 시료 | 대상자 | HSL / HSN / HC / HSU | 대조 | 최종 분석 |
|:--|--:|--:|:--|:--|:--|
| Schneider 2020 | 133 | 21 | 44 / 44 / 40 / 0 | NC 4, mock 1 | 포함 (Swab·Glue 섞임) |
| Naik 2020 | 83 | 17 | 0 / 0 / 20 / 48 | NC 15 | 포함 |
| Lam 2021 | 16 | 13 | 6 / 3 / 7 / 0 | – | 포함 |
| McCarthy 2022 | 131 | 47 | 73 / 2 / 55 / 0 | NC 1 | 포함 |
| Hsu 2022 | 43 | 29 | 0 / 0 / 10 / 33 | – | 포함 (반복 시료; 시료별 치료 시점 미확인) |
| Ring 2017 | 92 | 54 | 30 / 29 / 24 / 0 | NC 9 | 01–03만 |
| Guenin-Macé 2020 | 24 | 18 | 6 / 8 / 10 / 0 | – | 01–03만 (read 유지율 4%) |
| Pardo 2024 | 97 | 33 | 92 / 0 / 0 / 0 | NC 3 | 01–03만 (HC 없음) |

- 모든 연구에서 table–메타데이터 SampleID 100% 일치. 02에서 chloroplast·mitochondria만 제거되어 read 유지율 99.8% 이상.
- Naik·Hsu는 공개 메타데이터에 병변 정보가 없다(Naik `metadata-note`에 추론 금지 명시). 그래서 HS 시료가 모두 HSU이며, 1차 비교는 HS case(HSL + HSU) vs HC로 둔다.

#### 남은 결정 (03 시작 전)

1. Archaea(McCarthy 3, Ring 12, Schneider 14)와 Unassigned(Hsu 9, Naik 5, Pardo 5, Ring 40, Schneider 34) feature 제거 여부. 현재는 남겨 둠(02의 `remove_archaea`, `remove_unassigned` = FALSE).
2. 연구별 decontam 방법·threshold. NC 보유: Schneider 4, Naik 15(collection control), McCarthy 1, Ring 9, Pardo 3. Lam·Hsu·Guenin-Macé는 NC 없음 → 오염 평가 불가로 남길지 확인.
3. Schneider Glue 시료를 1차 분석에 넣을지(현재 04·05 기본값은 Swab만).
4. McCarthy `Not-recovered` 27개, Hsu `NR` 부위를 부위 보정에서 어떻게 다룰지.
5. 05의 CLR 기준: 전체 genus로 CLR 후 core만 검정(현재 초안) vs core genus만으로 CLR(이전 분석).
6. 06에서 Lam 2021(n = 13)을 학습에서 뺄지.

#### 다음 할 일 (순서대로)

1. 위 결정 1을 정하고 필요하면 02를 다시 렌더링한다.
2. 03_decontamination: 연구별 control 현황표 → batch 교락표 → 제거 전 조성 → threshold 0.1–0.9 sweep → 핵심 혐기균의 NC 검출 확인 → 연구별 threshold를 사용자가 고른다.
3. 04_basic_analysis: rarefaction curve를 보고 연구별 `rarefy_depth`를 정한 뒤 실행한다.
4. 05, 06 순서로 실행한다.

#### 지킬 것

- 01은 `qiime2R`를 쓰지 않고 qza를 풀어 rhdf5로 BIOM을 읽는다(`biomformat::read_biom()`은 HDF5를 못 읽는 오류가 있었다).
- 결과 저장 chunk는 사용자 확인 후 켠다. 01·02는 사용자 요청으로 저장까지 실행했다.
- HS vs HC PERMANOVA는 대상자 평균 조성으로 하고, strata는 HSL vs HSN에만 쓴다.
- 이번 01·02 렌더링은 Claude 작업 환경(Linux, R 4.3.3)에서 했다. 연구실 PC(R 4.5.2)에서 다시 돌려 같은 표가 나오는지 한 번 확인한다.

### 2026-11-29 — 03_decontamination 1차 결과 (threshold 미선택)

- `result/03_decontamination/03_decontamination.html`. DNA 농도가 없어 prevalence만 계산. 계산 대상은 NC가 있는 Schneider(NC 4), Naik(Collection-control 15, read 있는 것 12), McCarthy(NC 1), Ring(blank 9). Lam·Hsu·Guenin-Macé는 NC 없음, Pardo는 NC read 0 → 오염 평가 불가.
- true 시료 read 유지율(0.1 / 0.3 / 0.5): Schneider 97.1 / 86.8 / 69.5%, Naik 100 / 99.8 / 91.1%, McCarthy 100 / 99.3 / 76.1%, Ring 98.0 / 91.2 / 86.2%. 0.6 이상에서 오염 후보가 급증한다(NC 미검출 ASV까지 판정).
- Schneider NC 4개 중 3개에서 Peptoniphilus·Porphyromonas·Prevotella·Finegoldia·Anaerococcus가 검출되고, NC read 중앙값(약 13.7만)이 true 시료보다 높다. Ring의 오염 후보 상위는 Moraxella·Acinetobacter·Pseudomonas.
- 사용자에게 물어둔 것: ① Schneider NC의 정체 ② McCarthy NC 1개를 쓸지 ③ Naik Collection-control을 NC로 쓸지 ④ threshold를 연구별로 할지 공통으로 할지 ⑤ NC 없는 연구는 02 결과를 그대로 쓰고 "평가 불가"로 표시할지.
- 03 실행에는 decontamSensitivity 0.1.6(GitHub), decontam, speedyseq가 필요하다.
- 결정(2026-11-29): Schneider·Naik·McCarthy·Ring 모두 prevalence threshold 0.5. 판정된 ASV만 filtered 객체에서 빼고 시료는 그대로 둔다. `result/03_decontamination/phyloseq/phy_<study>_decontam.rds`로 저장(03 Rmd 9절). Lam·Hsu·Guenin-Macé·Pardo는 평가 불가로 02 객체를 그대로 쓴다. 렌더 결과는 `03_decontamination_fixed05_20261129.html`.

### 2026-11-29 — 04_basic_analysis 그림 초안

- `result/old/microbiome_pilot`의 그림 구성·크기와 HS 메타분석 슬라이드(Figure 1–3 계획)를 참고해 04 Rmd를 다시 썼다. 그림 스타일은 7절.
- 그림: rarefaction curve(14×4), alpha HS vs HC(13×9, 점은 대상자 평균, 점 색은 원래 군), alpha HSL vs HSN paired(8×6), Aitchison PCoA(11×10, 대상자 평균 좌표 = 검정 단위와 같음), Bray–Curtis PCoA(보조, 11×10), 군 평균 조성(13×7, HC/HSN/HSL/HSU 모두), 시료별 조성(16×7, 군은 막대 아래 색 띠).
- 수정: Hsu 2022의 `sampling_method`가 "skin swab"이라 `== "Swab"`이면 모두 빠졌다. 대소문자 무시 `"swab"` 패턴으로 바꿨다. Lam 2021은 HSL·HSN 부위가 한 수준이라 paired PERMANOVA에서 부위 항을 뺀다.
- GitHub `078e3ee`(03 반영) 위에서 rarefy depth를 모든 연구 1,000(임시값)으로, `save_outputs = TRUE`로 두고 렌더링해 `result/04_basic_analysis/`(HTML, xlsx, figures PNG·PDF)에 저장했다. depth를 정하면 같은 Rmd를 다시 렌더링해 덮어쓴다.
- 아직 정할 것: 연구별 rarefy depth, `HS = HSL + HSU` 유지 여부, genus 라벨의 DB 접미사(`_A`, `_486704`)와 `Bacteria_k` 같은 채운 이름을 그림에서 정리할지.
- 2026-11-29 추가: 연구 통합 PCoA(genus collapse → union, 대상자 평균) 3종(Bray–Curtis, Aitchison, study 보정 CLR)을 04에 넣었다(`F_beta_pooled_study_adjustment`, 12×8). PERMANOVA `~ study + group`(margin): Study 항은 자유 permutation, HS 항은 `blocks = study`. 보정 CLR은 `~ group + study` 적합 후 study 항만 뺀 값(limma::removeBatchEffect와 같은 계산, limma 의존 없음)이며 표시용으로만 쓴다. Aitchison만 95% 타원을 더한 판(`F_beta_pooled_aitchison_ellipse`, 8×8: 위 보정 전, 아래 보정 후, 표는 a 왼쪽 아래)도 따로 둔다. 미리보기 값: Aitchison Study R² 0.249, HS R² 0.037(모두 p < 0.0001).
- 조성 그림 색을 문 계열로 바꾸고 세로를 절반으로 줄였다.

### 2026-11-30 — Lam 2021 처리

- 04(alpha·beta·조성, 통합 PCoA)에는 Lam을 남긴다. 05의 연구별 효과·two-stage random-effects·forest plot과 06 ML에서는 Lam을 뺀다(`studies_forest`, `studies_exclude`). 05 one-stage 주 분석에는 남긴다. forest plot의 pooled 행은 Lam을 뺀 4개 연구의 random-effects 통합값이다.
- 04 통합 PCoA: study 보정 후에도 PERMANOVA를 계산해 표에 넣는다. 보정 후 Study R²는 0에 가까운 것이 당연하고(보정 확인용), HS 항은 보정 때 group을 남겨 커질 수 있으므로 주 결과는 보정 전 값이다. Aitchison 타원판은 5.3×5.3 in(8×8의 2/3), 위 줄 패널 이름 없음, 아래 줄 "Study-adjusted".
- 04 통합 PCoA의 연구 간 union 단위를 genus에서 **species**로 바꿨다(2026-11-30 사용자 결정, `pooled_rank`). species 미분류 ASV는 02에서 채운 이름(`Genus_g` 등)으로 묶인다.
- 포스터용 그림을 따로 만든다(`result/04_basic_analysis/for_poster/`, 04 Rmd 7절). 조성은 군 평균 가로 막대 3.9×2.8 in, alpha는 대상자 평균 가로 violin 3.9×2.5 in. HS vs HC BH q < 0.05이면 `*`/`**`/`***`(q < 0.05/0.01/0.001), 아니면 표시 없음. 원본 그림은 그대로 둔다.

### 2026-11-30 — 05_meta_analysis 1차 실행

- 결정: 입력은 decontam 버전만(Schneider·Naik·McCarthy = 03 prevalence 0.5, Lam·Hsu = 02). 연구별 species로 묶어 species 이름으로 union, CLR은 각 수준 전체 taxon으로 계산, 검정은 species와 genus(species를 genus로 더함) 두 수준. Core는 Lam을 뺀 4개 연구 모두에서 prevalence ≥ 10%, total ≥ 10. one-stage는 5개 연구, two-stage·forest는 Lam 제외 4개 연구.
- 공통 그림 스타일·`fmt_p`·`q_stars`·`save_figure`를 `analysis/Rscript/plot_style.R`로 뺐다(05부터 source; 04는 아직 자체 style chunk).
- 결과: genus core 46개 중 33개 q < 0.05(HS↑ 24, HC↑ 9), species core 60개 중 40개. one-stage vs two-stage Spearman ρ 0.992(genus), 방향 일치 46/46. 상위 HS↑ Peptoniphilus_A, Peptoniphilus_B, Porphyromonas_A, Finegoldia, Prevotella, Ezakiella / HC↑ Cutibacterium, Acinetobacter, Paracoccus, Neisseria, Streptococcus. 이전 4개 연구 결과와 방향이 같다.
- 06 입력 `result/05_meta_analysis/genus_merged_decontam.rds`(counts = 전체 genus × 시료, species_counts, metadata, core, input_source)를 저장했다.
- 메타데이터: 공개 sample 메타데이터의 `age`, `sex`는 5개 연구 모두 값이 없다(열만 있음). BMI·smoking·Hurley도 없다. 임상 변수 ML은 논문 보충자료에서 대상자 단위 값을 구하지 않으면 할 수 없다.

### 2026-11-30 — 공개 보충자료 임상 메타데이터 재점검

- 05의 원래 sample 메타데이터에서 `age`, `sex`가 비어 있다는 사실은 그대로다. 별도로 논문 보충자료·저자 학위논문·대표 SRA/ENA BioSample을 조사했다. 조사 근거와 ID 대조 상태는 `data/metadata/clinical_metadata_source_audit_20261130.md`, 대상자별 후보값은 `data/metadata/clinical_metadata_candidates_20261130.tsv`에 저장했다(`docs/`에도 동일본 보존).
- Schneider 2020 보충 Table S1: HC 10명과 HS 11명, 총 21명의 나이·성별을 Normal 1–10 ↔ `N001`–`N010`, HS 1–11 ↔ `HS001`–`HS011`로 대조했다. HS Hurley도 있다. BMI는 없다.
- Lam 2021 저자 학위논문 Supplementary Table S1: 피부 swab 대상자 13명 전원의 나이·성별·BMI·흡연, HS 6명의 Hurley를 로컬 `subject_id`와 대조했다. 06에서는 사용자 결정에 따라 Lam을 제외한다.
- Naik 2020 보충 Table 1: HS 12명과 HC 5명의 나이·성별·Hurley가 있으나 논문 HS1–HS12와 로컬 `HS0003`–`HS0014`의 crosswalk가 없다. 번호에 2를 더해 임의로 붙이지 않는다. HC `HV1`–`HV5` ↔ `HV0001`–`HV0005`도 추가 확인 전에는 후보표에 넣지 않았다.
- Hsu 2022 보충 Table S1에는 로컬 ID와 일치하는 HS 19명의 Hurley·HS-PGA·치료 정보가 있다. 나이·성별·BMI·흡연은 본문 Table 1의 군별 요약만 확인했다. McCarthy 2022도 검토한 공개자료에서는 개별 age/sex/BMI를 찾지 못했다. 군 평균을 개별 대상자에게 배정하지 않는다.
- 현재 **확실히 대응된 age/sex 후보는 Schneider 21명 + Lam 13명 = 34명**이다. 후보 TSV를 기존 phyloseq RDS나 05/06 입력에 아직 병합하지 않았다. Lam을 제외하는 06의 연구 간 임상 변수 모델에는 현재 Schneider 21명만 남으므로, Naik crosswalk나 다른 연구의 개별값을 확보하기 전에는 임상 변수만/임상+미생물 CSV·LOSO를 실행하지 않는다. 미생물 단독 분석과는 분리한다.
- 2026-11-30 추가: NCBI에서 5개 BioProject의 **원본** `SraRunInfo.csv`와 전체 BioSample XML을 `data/metadata/`에 받았다. RunInfo/BioSample 행은 Schneider 133/133, Naik 83/83, Lam 53/53, McCarthy 263/263, Hsu 43/43. 5개 RunInfo의 `Sex`·`Subject_ID` 열은 모두 비어 있지만, Lam BioSample XML 53개에는 `age`·`gender`·신장·체중·Hurley가 있다. Schneider·Naik·McCarthy·Hsu의 전체 BioSample XML에는 age/sex 속성이 없다. Naik XML에도 논문 HS1–HS12 ↔ 시퀀싱 HS0003–HS0014 crosswalk는 없다. 자세한 원본 파일명과 확인 범위는 `data/metadata/clinical_metadata_source_audit_20261130.md` 참조.
- Naik 논문 Fig. 1a의 부위·상태별 시료 조성 막대와 보충 Fig. 1의 Hurley별 점에는 개별 대상자 ID가 없다. 우리 05 입력의 Naik 시료 조성은 논문과 군 수준 방향(Cutibacterium HC↑, 혐기균 HS↑)이 대체로 같지만, HS 시료는 모두 HSU이고 처리 파이프라인도 다르다. 따라서 조성 패턴만으로 논문 HS1–HS12와 로컬 `HS0003`–`HS0014`를 일대일 매칭하지 않는다. 비교 내용은 `data/metadata/clinical_metadata_source_audit_20261130.md`에 기록했다.
- 사용자 요청에 따라 Naik Fig. 1a 막대 68개를 수치화하여 우리 68개 시료와 부위·군 내 1:1 최근접 조성 매칭을 수행했다. **그림 막대 ↔ 로컬 시퀀싱 ID 후보**는 `data/metadata/naik_figure_bar_matches_20261130.tsv`에 있다(68개 중 60개는 독립 최근접과 일치). 네 부위에서 일관된 로컬 HS 표시 순서가 복원되지만, 논문 막대에는 임상표 `HS1`–`HS12` ID가 없고 HV 막대 순서도 숫자순이 아니다. 이 막대 매칭으로 나이·성별·Hurley를 병합하지 않으며 기존 Naik HSU를 변경하지 않는다.
- 2026-11-30 추가: 위 68개 대응 후보의 그림 상태를 `HC` 20, `HSL` 27, `HSN` 21로 읽은 **미검증 시료별 후보표**를 `data/metadata/naik_figure_status_candidates_20261130.tsv`에 분리 저장했다. `predicted_group`은 그림 막대와 시퀀싱 시료의 조성 유사성에서 추정한 값이므로 원본 01 메타데이터·02/03 phyloseq·05/06 입력의 Naik `HSU`를 덮어쓰지 않는다. 보충 Table 1의 `HS1`–`HS12`와도 연결되지 않아 age/sex/Hurley는 여전히 병합 불가다.
- 2026-11-30 ENA 확인: McCarthy 원 등록 프로젝트 [`PRJEB43835`](https://www.ebi.ac.uk/ena/browser/api/xml/PRJEB43835)와 직접 sample XML [`SAMEA8426447`](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA8426447)을 열고 원본을 `data/metadata/PRJEB43835_McCarthy_2022_ENA_SAMPLE_SAMEA8426447.xml`에 저장했다. 이 sample의 ENA 속성에는 나이·성별·BMI가 없다. NCBI에서 받은 동일 프로젝트의 전체 BioSample 263개 XML에도 해당 속성은 없다. 다만 ENA 전체 263개 sample XML을 별도로 일괄 내려받아 대조한 것은 아니므로, ENA 자체의 완전한 독립 검증으로 표현하지 않는다.

### 2026-11-30 — 05 설정 확정과 미룬 작업

- 05는 1차 실행 구성(`analysis/05_meta_analysis.Rmd`)을 그대로 쓴다. pilot(`result/old/four_study_combined`) 설정으로 되돌리지 않는다.
- Species: **보조 결과로 유지**(사용자 결정). 주 결과는 genus이고, species 표·그림은 보조로만 보고한다. 4절의 "V1–V3와 V3–V4는 genus 수준에서만 비교" 규칙의 예외이며, 해석할 때 Naik(V1–V3)의 species 이름은 연구 간 대응이 불안정함을 명시한다.
- CLR: **전체 taxon으로 계산한 뒤 core만 검정**하는 현재 방식을 유지한다(인계 메모의 남은 결정 5번 확정). core만으로 CLR(pilot 방식) 민감도 분석은 하지 않는다.
- 입력: **decontam 버전만** 쓴다(Schneider·Naik·McCarthy = 03 prevalence 0.5, Lam·Hsu = 02). 6절의 raw–decontam 병행 보고는 05에서 하지 않기로 했다(사용자 결정). 결과에 "모든 연구 decontam 완료"라고 쓰지 않는다.
- 미룬 작업(시간 부족, 나중에 진행): ① DA 도구 비교 — MaAsLin3, ANCOM-BC2(필요하면 ALDEx2)를 주 모형과 방향·유의 일치로 비교 ② 나이·성별 민감도 분석 — 보충자료에서 대응된 Schneider 21명 + Lam 13명으로 HS 효과 유지 확인 ③ MMUPHin 보정 전후 비교 ④ alpha 다양성 통합(04 rarefy depth 확정 후).
- 05 그림 설정(2026-11-30 사용자 결정, 05 Rmd 7절): forest·히트맵 표시 taxon은 one-stage 효과 크기 기준 HS↑ 10 + HC↑ 10(유의하지 않아도 순위에 들면 포함), 위아래는 two-stage 통합 효과 순. Forest 마름모 = two-stage 통합값, 별표 = one-stage q. I² ≥ 50%는 라벨에 `†`. 그림 라벨에서 GG2 숫자 접미사만 지움(겹치면 유지). 히트맵은 Lam 제외 4개 연구 + Pooled(two-stage) 열, 칸에 CLR 차이 숫자, Pooled 칸에 one-stage q 별표. Species forest도 같은 규칙(보조). 크기: 논문 forest 6×6.9, 히트맵 4.5×6.9 in / 포스터(`result/05_meta_analysis/for_poster/`) forest 3.4×3.9, 히트맵 3.2×3.9 in. 이전 그림 `S_forest_species_q005.*`는 옛 규칙의 잔여 파일이다. 그림은 Claude 작업 환경(R 4.3, speedyseq 대신 phyloseq::tax_glom, Liberation Sans)에서 그렸으므로 연구실 PC에서 다시 렌더링하면 Arial로 덮어써진다.
- 2026-11-30 수정: 연구별 효과 히트맵을 **시료 조성 히트맵**으로 바꾸고 forest 오른쪽에 붙였다(`F_forest_composition_genus` 11×7 in, 포스터 `poster_forest_composition_genus` 6.6×3.9 in). 행은 forest와 같은 genus 20개·같은 순서, 열은 Lam 제외 4개 연구의 시료 각각, 색은 시료별 CLR의 genus별 z-score(±2.5에서 자름). HC | HS 블록 안에서 Euclidean·Ward.D2 군집화로 정렬(표시용), 위에 연구·원래 군(HC/HSL/HSU) annotation. 성별·BMI annotation은 넣지 않는다. 이전 산출물 `F_heatmap_genus_study_effect.*`, `poster_forest_genus.*`, `poster_heatmap_genus_study_effect.*`는 옛 설정의 잔여 파일이다.
- 2026-11-30 수정: forest 색을 PCoA 그룹 색으로 바꿨다. one-stage q < 0.05이면 방향에 따라 HS↑ `#CC3311`, HC↑ `#4477AA`, 그 외 회색. 연구는 점 모양(● Schneider, ▲ Naik, ■ McCarthy, × Hsu)으로 구분한다. 통합 마름모는 같은 색 + 검은 테두리.

### 2026-11-30 — 06_machine_learning 버전 2 실행

- 사용자 결정: Schneider·Naik·McCarthy 3개 연구만, 05의 `genus_merged_decontam.rds` 사용. Lam·Hsu는 학습과 평가 모두 제외한다. 세 연구 모두 03 prevalence threshold 0.5를 거친 시료다. 임상 변수 모델은 보류한다.
- HS_case(HSL+HSU) vs HC가 주 비교, Schneider·McCarthy의 확정 HSL vs HC가 별도 비교다. Naik 그림 기반 추정 병변 라벨은 쓰지 않는다. 05 입력의 true swab·read ≥1,000·연구 내 두 군 공통 부위 기준을 유지한다(3연구 213시료/81명).
- `SIAMCAT` RF: 학습 fold의 연구별 prevalence ≥10%·total reads ≥10인 genus만 선택하고 선택 genus의 상대조성에 `1e-6`을 더해 CLR(주 결과); 변환하지 않은 상대조성은 민감도 분석. RF는 500 trees, `mtry=floor(sqrt(n_genera))`로 고정한다. 기본 내부 하이퍼파라미터 탐색은 작은 학습 세트에서 AUROC 오류가 나서 사용하지 않았다.
- **최종 사용자 결정은 모든 연구를 시료별로 학습**하는 것이다. SIAMCAT 내부 3-fold와 연구 내 5-fold × 5회는 `subject_uid`로 묶고, 같은 대상자의 시료가 양쪽에 들어가지 않게 한다. 평가에서는 시료 예측을 대상자 안에서 평균한 후 AUROC를 계산한다. Naik의 HC는 5명이라 Naik 내부 CV와 Naik 단독 학습 CSV는 탐색 결과로 표시한다.
- 연구 간 CSV는 방향 있는 모든 쌍, LOSO는 나머지 두 연구로 학습한다(주 결과). 05 부위 범위가 주 분석이고 세 연구 공통 Axilla·Groin만 사용한 CSV·LOSO가 부위 민감도 분석이다. 외부 AUROC는 대상자 층화 bootstrap 2,000회 95% CI를 함께 보고한다. 완벽한 순위 분리에서 CI `[1,1]`은 불확실성이 없다는 뜻이 아니다.
- R 4.5.2와 `RSTUDIO_PANDOC`으로 렌더링 완료(첫 전체 실행 약 207초, 캐시 재렌더 약 47초). 산출물: `result/06_machine_learning/06_machine_learning_v2_20261130.html`, 같은 접두어의 xlsx, `06_AUROC_matrix_v2_20261130.png/.pdf`. 사용자가 이전에 요청한 재적합 방지용 예측 캐시는 `result/06_machine_learning/cache/`에 입력·모형·분할 해시별로 저장했다. workbook에는 대상자별 예측과 CV 분할표를 포함한다.
- 주 분석 CLR LOSO AUROC(95% CI): McCarthy 0.825(0.686–0.941), Naik 0.917(0.750–1.000), Schneider 0.973(0.891–1.000). Naik 내부 CV 중앙값은 CLR 0.333(5회 범위 0.250–0.617), 상대조성 0.583(0.550–0.667)으로 외부 LOSO와 크게 다르다. 이 불일치를 숨기지 않고, 외부 AUROC가 높아도 Naik 단독 학습의 안정성이 증명된 것으로 해석하지 않는다.
- 최종 workbook 9개 sheet와 HTML 내 그림을 확인했고, 저장된 대상자 예측에서 모든 CSV·LOSO AUROC를 재계산해 일치함을 검증했다. CV 분할표는 각 대상자가 반복마다 평가 fold 하나에만 있고 각 fold에 HC·HS가 모두 있음을 확인했다.

### 2026-11-30 — 06 코드 점검 후 수정 (Claude, 실행 안 함)

- 예외 승인(사용자): 06의 `save` chunk는 확인 스위치 없이 실행해도 된다. `result/06_machine_learning/cache/`의 모형별 예측 `.rds`는 8절 "중간 객체 저장 금지"의 예외로 둔다.
- CLR pseudocount를 `1e-6`(선택 genus 상대조성)에서 **0.5(전체 genus count, 05와 같음)**로 바꿨다. 시료별로 전체 genus CLR을 계산한 뒤 학습 자료에서 고른 genus만 쓰고, SIAMCAT 정규화는 `pass`. 시료 안 계산이라 평가 자료 정보가 섞이지 않는다. 05는 이미 count + 0.5·전체 taxon CLR이므로 바꾸지 않는다. 이 변경으로 cache 해시가 바뀌어 다음 렌더링에서 전부 재적합된다. 이전 v2 결과(`06_machine_learning_v2_20261130.*`)는 1e-6 기준이다.
- AUROC 그림을 `plot_style.R`(`theme_pub`, `save_figure`, 그룹 색 HC 파랑–HS 빨강, 중앙 0.5)로 바꾸고, 패널 이름을 05 forest와 같은 "HS vs HC", "HSL vs HC"로 표시한다. Naik 단독 학습·Naik 연구 내 CV 칸은 `†`(탐색).
- 미확인: SIAMCAT `siamcat()`에 음수(CLR) feature를 넣을 때 경고가 나는지 첫 렌더링에서 확인한다. 수정 전 Rmd는 `analysis/06_machine_learning.Rmd.bak_20261130_0900`.

### 2026-11-30 — GPT 작업 인계 및 Naik 라벨 설명 정정

- 내가 실행·검증한 06 버전 2의 기준은 **선택 genus의 시료별 상대조성 + 1e-6 CLR**이다. `analysis/06_machine_learning.Rmd.bak_20261130_0900`에 그 실행 당시 코드가 남아 있다. `result/06_machine_learning/06_machine_learning_v2_20261130.html/.xlsx`와 `06_AUROC_matrix_v2_20261130.png/.pdf`도 이 기준의 결과다. Schneider·Naik·McCarthy 3개 연구를 시료별로 학습하고 대상자 단위로 분할·평가했다. workbook의 대상자 예측·CV 분할과 모든 CSV·LOSO AUROC를 다시 대조했고 HTML 그림도 확인했다.
- 내 결과 설명에서 Naik 병변·비병변 **후보표의 존재를 빠뜨려** 혼동을 줬다. 후보는 `data/metadata/naik_figure_status_candidates_20261130.tsv`에 68시료(HC 20, HSL 추정 27, HSN 추정 21)로 있다. 모든 행은 `unverified_candidate`이며, 논문 Fig. 1a의 조성 막대를 우리 시료 조성과 맞춘 추정값이다. 원본에서 검증된 시료별 병변 메타데이터를 확보했다는 뜻이 아니다.
- Naik의 05/06 입력은 여전히 HS 48시료를 `HSU`로 둔다. 따라서 내가 보고한 Naik LOSO AUROC 0.917은 **병변 HSL vs HC가 아니라 병변 여부 미확인 HS_case vs HC**다. 확정 HSL vs HC 분석은 Schneider·McCarthy만 포함한다. Naik 후보 라벨을 같은 미생물 조성의 분류 정답으로 쓰면 순환성이 생기므로, 독립적인 시료-ID 대응 근거 없이 주 분석 라벨로 바꾸지 않는다.
- **현재 작업 파일과 실행 결과를 구분할 것.** 내가 렌더한 후 Claude가 `analysis/06_machine_learning.Rmd`를 전체 genus count + 0.5 CLR 및 새 그림 스타일로 수정했다(바로 위 절). 현재 Rmd의 수정 시각이 v2 HTML보다 늦고 이 수정본은 아직 렌더링되지 않았다. 기존 v2 AUROC를 현재 Rmd 설정의 결과로 인용하지 않는다. 이후 실행 시 기존 v2 파일을 덮어쓰지 않는 새 결과 이름을 쓰고, 음수 CLR 입력·캐시 재적합·예측값과 AUROC 일치·HTML 그림을 다시 검증한다.
- 이번 인계 요청에서는 AGENTS.md 기록만 추가했다. 현재 06 Rmd나 결과 파일을 수정·재실행하지 않았다.
- 2026-11-30 사용자 결정(06): **Naik·Hsu에 후보 병변 라벨을 쓴다.** Naik은 `data/metadata/naik_figure_status_candidates_20261130.tsv`(HSL 27·HSN 21, 그림 조성 대조 추정), Hsu는 새로 만든 `data/metadata/hsu_status_candidates_20261130.tsv`(논문이 연구 단위로 "HS 병변 swab"이라고 적은 것을 근거로 HSU 33시료 → HSL 후보; 시점 포함). 둘 다 `unverified_candidate`, 원래 군은 `group_original`로 보존하고 01–05 메타데이터는 바꾸지 않는다. 06 스위치 `use_candidate_labels = TRUE`, `hsu_baseline_only = TRUE`(Hsu HS는 치료 전 baseline 17시료만). 추정 HSN은 HS_case 정의상 06에서 뺀다. Hsu를 06에 다시 넣어 4개 연구(Lam만 제외)로 하고, Hsu는 부위 NR이라 Axilla·Groin 민감도(`studies_common`)에서는 뺀다. 비교 A = 후보 포함 HSL vs HC(4개 연구), 비교 B = 확정 HSL(Schneider·McCarthy) vs HC. Naik 후보 라벨은 조성으로 붙였으므로 분류 성능이 부풀 수 있다(순환)는 한계를 결과에 적는다. 코드만 수정, 실행 전.
- 2026-11-30 Hsu 포함 범위 재확인: 05 실행 결과에는 Hsu가 들어 있다(one-stage 5연구, two-stage·forest 4연구; Hsu 10 HC·33 HSU 시료). 06 버전 2 결과에서만 Hsu를 제외했고, 최신 06 코드 초안은 Hsu를 다시 포함하되 미실행이다. Hsu 2021 JID 학회 초록은 HS **병변**과 건강인 정상 피부를 채취하고 치료 전후를 비교했다고 기술한다. 하지만 공개된 43개 SRA RunInfo/BioSample에는 `HS` 17개, `T.HS` 7개, `F.HS` 9개가 각각 어느 치료 시점인지 명시한 시료별 대응표가 없다. 06 후보표의 `baseline` 및 `followup_*_unknown`은 접두어로 추정한 미검증 값이다. 특히 `T`·`F`의 뜻과 정확한 시점은 확정하지 않는다. 시료별 HS 비병변(HSN) 표시도 확인되지 않았다. 따라서 Hsu의 시점이나 HSL 후보를 검증된 시료별 메타데이터로 설명하지 않는다.

### 2026-11-30 — 05·06 주 비교를 병변 vs 대조군으로 변경 (사용자 결정)

- 05·06 주 비교: **HSL vs HC**. HSN·HSU는 쓰지 않는다. **Hsu 2022는 05·06에서 제외**(병변 여부 시료별 미확인). 앞 기록의 Hsu 후보표(`hsu_status_candidates_20261130.tsv`)와 06 Hsu 추가는 폐기한다.
- **Naik 병변 라벨은 후보표(`naik_figure_status_candidates_20261130.tsv`)를 주 분석에 쓴다.** 05 import에서 적용하고 `group_original`·`label_source`를 06 입력 RDS에 함께 저장한다. 그림에서는 후보 라벨을 따로 구분하지 않는다(사용자 결정). 라벨이 조성 유사성에서 나왔다는 순환 한계는 본문에 적는다.
- 05: 4개 연구(Schneider·Naik·Lam·McCarthy) one-stage, Lam 제외 3개 연구 two-stage·forest·core. 미리보기(Claude 환경): genus core 47개 중 27개 q < 0.05(HSL↑ 22, HC↑ 5), species core 72개 중 35개. one- vs two-stage ρ 0.992(genus), 방향 일치 47/47. Species forest + 조성 히트맵(`S_forest_composition_species`, 11.5×7 in) 추가.
- 06: Schneider·Naik·McCarthy. 비교 `HSL_vs_HC`(주, Naik 후보 포함)와 `HSL_confirmed_vs_HC`(Schneider·McCarthy만, 민감도). 06은 새 05 RDS(`group_original`, `label_source` 열 필요)가 있어야 돌아간다 → **05를 먼저 다시 렌더링**한 뒤 06을 렌더링한다. 06 코드만 수정, 실행 전.
- **다음 할 일(05 그림, 사용자 요청 2026-11-30)**: forest·조성 히트맵에서 유의하지 않은 taxon(one-stage q ≥ 0.05, 회색)은 표시하지 않는다. 표시 taxon은 HSL↑ 10 + HC↑ 10 대신 **효과 크기 기준 top 20**(유의한 것 중 |one-stage 효과| 상위 20개)으로 바꾼다. genus·species, 논문용·포스터용 모두 적용. 아직 코드 미수정.

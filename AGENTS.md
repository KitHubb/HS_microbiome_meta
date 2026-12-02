# HS skin microbiome meta-analysis — 분석 지침

화농성 한선염(Hidradenitis suppurativa, HS) 피부 16S rRNA amplicon 공개 데이터를 같은 기준으로 다시 처리하여 연구 간 재현되는 신호를 확인하는 메타분석이다. 모든 작업 전에 이 문서를 먼저 읽는다.


### 2026-12-02 — 04 Alpha depth 두 버전 저장 및 Git 동기화

- 사용자 승인: 2,000 reads 공통 버전과 연구별 depth 버전을 함께 보존. 현재 `analysis/04_basic_analysis_decom_054.Rmd` / `result/04_basic_analysis_decom_054/`는 공통2,000 버전이며, 새 `analysis/04_basic_analysis_decom_054_study_depth.Rmd` / 동일 이름 result 폴더는 연구별 버전임.
- 연구별 승인값: Schneider swab30,000 / Naik5,000 / McCarthy8,000 / Hsu baseline30,000 / Schneider glue30,000 / Ring6,000 / Guenin-Macé2,000. Alpha에만 적용하며 beta·taxa 필터·값·색·계산 기준을 변경하지 않음. 서로 다른 depth의 alpha 절대값은 연구 간 직접 비교하지 않음.
- 두 버전 모두 ns와 비유의 bracket 및 LMM/LM 값은 그림에서 생략, q<0.05 bracket·별표만 표시. 모든 결과는 별도 TSV 유지. Hsu17/10, Naik 대상자 평균paired와 부위 차이 설명, Lam 제외 및 swab/biopsy 층 구성 유지.
- Hsu run–alias 대응표는 기존 저장소 밖 `02_Meta_papers/metadata_enriched/Hsu2022_PRJNA724864_sample_metadata.tsv`와 동일한 사본을 `data/metadata/`에 포함하여 Git checkout 내에서 읽도록 변경함. 원본 내용은 변경하지 않음.
- 사용자가 기존에 쌓인 03·04·05·07·99 분석 변경도 모두 commit·push하도록 승인함. 캐시·자동 생성 임시 그림·교체 전 로컬 백업은 재현 분석 산출물과 구분함.
- 검증 결과: 공통2,000 alpha448시료/181명, 연구별 alpha441시료/181명. Glue는60→53시료(HC14/HSL19/HSN20), 나머지 연구의 유지 시료 수 동일. Beta·taxa 관련23개 표 byte 단위 동일, 두 버전 각각 PNG/PDF41종·HTML 내장41그림 확인. 모든 전체 모형의 수렴 오류·특이적합 없음. `alpha_rarefaction_settings.tsv`와 시료 유지표·통계표를 각 폴더에 저장함.


### 2026-12-02 — 04 포스터 Alpha 검정 및 Hsu baseline 확정

- 최신 표시 수정: 포스터에서 ns 및 해당 비유의 bracket, 전체 LMM/LM q 문구를 제거함. q<0.05인 비교의 bracket·별표만 표시. 모든 검정의 p/q·표본수·검정 여부는 현재04 결과 폴더의 `poster_alpha_pairwise.tsv`, `poster_alpha_overall.tsv`에 별도 유지하며 계산 방법·값은 변경하지 않음. 아래 이전 ns/LMM 표시 기록보다 우선함.

- 최신 사용자 승인: 전체 검정은 대상자 반복을 반영한 혼합모형 검토, Naik는 대상자 평균 paired 검정 및 부위 차이 범례 명시, Hsu는 baseline HSL17·HC10임. 이 결정이 이전 Hsu43시료 유지/시점 미확정 기록보다 현재054 분석에서 우선함.
- 현재 `analysis/04_basic_analysis_decom_054.Rmd`의 alpha·beta·taxa 입력을 Hsu baseline27로 통일함. 공개 run–alias 대응표와 기존 timepoint 열의 일치, 17/10 및 고유27명을 검증. F./T. 후속16시료의 제외 내역을 저장하고 원본 phyloseq/metadata 및 05·06·08은 변경하지 않음. Hsu 음성대조군은 논문 시행 여부와 현재 공개 입력 부재를 구분함.
- 포스터 전체 검정: 연구·채취법 층·지수별 대상자×군 평균에 `value ~ group + (1|subject)` LMM, Satterthwaite F 검정. Hsu baseline은 반복 대상자가 없어 `value ~ group` LM F 검정으로 명시. 부위 보정 모형이 아니며 부위 교락을 제거한 질환 효과로 해석하지 않음. 수렴·특이적합·잔차 진단 및 실제 모형 입력 저장.
- 포스터 군 간 비교: HSL–HSN은 완전한 대상자 쌍의 평균 paired Wilcoxon, HC–HSL/HC–HSN은 대상자 평균 rank-sum. 짝 없는 대상자는 paired 비교에서만 제외. 프로젝트 규칙 exact=FALSE 유지. 최소3명/군 또는3쌍, McCarthy HSN2명 관련 검정 생략. Naik는 서로 다른 부위 평균의 대응 비교이며 추정 군 라벨과 부위 차이를 명시. Ring은 병변 인근 약5cm 비병변 채취 설계에 근거한 ID pairing이며 미상 개별 부위 임의 배정 금지.
- BH family: 모든 채취 층·두 지수의 수행된 포스터 pairwise 검정을 함께 보정, 전체 모형14검정은 별도 보정. 기존 부위별 alpha_tests 표와 혼동하지 않음. p/q·표본수·완전한 쌍·제외 이유 저장. bracket 및 q 기반 */**/***/ns, 패널별 전체 LMM/LM q 표시. 기존 가로형 alpha+taxa 포스터와 색 유지.
- 계산 검증: 현재054 beta·taxa453시료/182명, alpha448시료/181명, Hsu27시료/27명. baseline 제한 후 공통 taxa≥1%는14개에서11개+Other로 재선정되며 이름별 색 유지. 군 간34검정 p와 BH q 독립 재계산 일치, 전체14모형 수렴 오류·특이적합 없음. Shannon 잔차 정규성 Hsu/Schneider glue/Ring에서 p<0.05이며 소수 반복 대상자 모형은 탐색적으로 기록함. 입력MD5 불변·조성합100% 검증.
- 최종 시각 검증: 포스터8.2×4.2인치 PNG2460×1260/PDF, 군별 행 정렬 유지, q 문구·bracket 잘림 및 점 겹침 없음. PNG/PDF41종과 HTML 내장41그림을 확인함.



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

**2026-12-02 후속 사용자 결정:** 이번에 생성한 `_decom_0.4` downstream 스크립트·결과(04, Ring 추가 그림, 05 두 비교, 06, 08, 99 육안 비교)는 사용자 요청으로 삭제함. 기존 분석 파일과 03에서 확정한 decontam 0.4 phyloseq 및 07 Ring phyloseq은 보존함. 삭제한 결과를 최종 분석으로 인용하거나 후속 실행의 근거로 사용하지 않음.

Alpha 4,000 reads는 앞서 요청한 설정으로 기록하되, 삭제한 분석 결과가 최종 채택된 것은 아님. Naik 매칭은 사용자 육안 검토 전까지 미확정임. 기존 후보를 임의로 확정하거나, 이를 근거로 06·08을 다시 실행하지 않음. 추가 분석은 후속 사용자 지시에 따름.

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

### 2026-12-02 현재 04 재작성 결정

- 포스터 Alpha·Taxa 합본 추가: `poster_alpha_taxa_swab_biopsy` 8.2×4.2인치, 기존 포스터 가로형 배치를 사용함. 왼쪽 Observed ASV·Shannon, 오른쪽 taxa, 연구·군 행 공유 및 오른쪽 genus 범례. Alpha는 현재2,000 reads 값의 대상자×군 평균, n<3인 군은 violin 제외. 각 패널의 실제 y축 군 순서 일치를 검증하여 소수군에서 geom layer 순서에 따른 행 뒤바뀜 방지. 기존 alpha·beta·taxa 값과 단독 그림 보존.

- 포스터 taxa 후속 추가: 현재 054의 공통 군 평균 그림 아래에 `poster_taxa_swab_biopsy_group_means`를 추가함. 상단 Swab 4연구, 하단 Schneider glue·Ring·Guenin-Macé 3채취 층, 기존 by-site 포스터와 같은 연구 세로 배열·군별 가로 누적 막대임. 연구 안 위에서 HSL·HSN·HC 순서이며 왼쪽 연구명·Swab/Biopsy 구분과 오른쪽 범례 사용. 부위를 합쳐 대상자×군 평균 후 대상자 동일 가중, 공통14개 genus+Other와 기존 색 유지. 없는 군은 생성하지 않음. 3.9×4.2인치 PNG/PDF, 표시값 TSV, Rmd에서 직접 출력. 직전 12×6.5인치 세로 막대 버전은 사용자의 형식 정정에 따라 교체함. Hsu는 이번 요청에서 baseline만으로 바꾸지 않고 기존43시료를 유지함. 재현 렌더는 UTF-8 문자 인코딩과 `LC_COLLATE=C`를 함께 사용함.

- 최신 사용자 결정(Naik 재포함·biopsy 포스터 전후): Naik 조성 검토 후 기존 추정 군 사용 승인. 99 decontam 0.4 후보표는 기존 후보와 라벨 변경 0개이며 HC20/HSL27/HSN21을 현재 054 alpha·beta·taxa의 군별 그림·검정에 적용함. label_source에 figure_inferred_user_accepted_20261202를 기록하고 원본 group·phyloseq은 보존. 임상 원자료로 확인된 라벨로 격상하지 않음. 이전 Naik 보류 기록을 대체함. Swab 통합은 Schneider·Naik·McCarthy·Hsu 4연구.
- Biopsy도 swab과 같은 위 보정 전/아래 연구 보정 후, 왼쪽 연구/오른쪽 군의 2×2 포스터로 변경. 각 4.9×3.5인치, 합본4.9×7.4인치. 군을 보존한 대상자 가중 선형모형의 연구 항만 제거. 위·아래 HC 대 HSL 대상자 평균 CLR 거리 통계 표시, 연구 자유/군 연구 내 permutation9999회. Biopsy는 공통 부위 부족으로 모든 부위를 포함한 탐색적 연관성으로 표기하며 부위·채취법 교락을 해소한 질환 효과로 해석하지 않음. 보정 후 p는 추정 보정량 고정 참고값. 부위 shape판과 원형 포스터판 제공. 이전 biopsy 보정 전만 표시 기록을 대체함.
- 최종 렌더 검증: Naik68시료(HC20/HSL27/HSN21)가 alpha·beta·taxa 군별 출력에 포함되고 Pending 없음. Alpha 수치·공통14개 genus·기존 색·입력 phyloseq 해시 불변. Biopsy 전후166점/91명, HSL대HC 검정88명. 4.9×3.5인치 PNG1470×1050 확인, 총39개 PNG/PDF 및 HTML 내장 그림 검증. 변경은 현재054만 적용하며 05·06·08과 별도with_glue 보고서 보존.

- 최신 후속 요청(biopsy 통합 PCoA): 현재 054에 Schneider glue·Ring·Guenin-Macé 166시료/91명을 genus union·미검출 0·count+0.5 CLR로 통합한 보정 전 PCoA 추가. 점은 대상자×부위×군 평균. 연구 색/HC·HSN·HSL 색의 두 패널과 부위 shape 사용. 기존 swab 보정 전후 그림 위/biopsy 보정 전 통합 그림 아래 합본도 추가. 연구·채취법·부위 차이가 겹치는 탐색 시각화이며 biopsy 연구 보정 및 통합 질환 검정은 하지 않음. 두 자료의 좌표계는 별도. 이전의 biopsy를 연구별 그림에만 표시한다는 054 기록을 대체함. Alpha·taxa 및 swab 통합 결과 유지.
- 통합 biopsy 렌더 검증: 1,191 genera, 166시료/91명/166점, 축 설명력 13.324%·8.079%. 입력 read 합·phyloseq MD5 일치, 기존 alpha·taxa·swab beta 표 해시 불변, HTML 내장 그림 36개 및 추가 2개 PNG/PDF 시각 검토 완료.

- 최신 후속 사용자 결정(Schneider glue 추가): 현재 `04_basic_analysis_decom_054`에 Schneider glue를 biopsy 계열의 별도 채취법 층으로 추가함. 표기는 `Schneider 2020 (glue biopsy)`, 원래 sampling_method=glue와 subject_uid 유지. source_study_id=Schneider_2020, 표시용 study_id=Schneider_2020_Glue로 분리하되 신규 연구·대상자로 중복 집계하지 않음. 공용 Schneider decontam 0.4 phyloseq에서 true/glue/reads≥1,000 선택, alpha 2,000 적용. Alpha·taxa 및 독립 연구별 beta에 포함하며 swab 통합 beta와 14개 공통 taxa 선정 모집단에는 합치지 않음. Lam 제외·Guenin-Macé 포함·Naik 군별 분석 보류 유지. 기존 별도 with_glue 보고서는 보존함.
- Glue 추가 렌더 검증 완료: glue beta·taxa 63시료/21명, alpha 60시료(HC18/HSN21/HSL21). 전체 469시료/184고유 대상자, alpha 464시료, 원 연구 6개/채취법별 표시 층 7개. Swab 통합 beta 좌표·통계, 공통 14개 taxa, 기존 색, 입력 phyloseq 해시 불변 확인. 조성 합 100%, PNG/PDF 34종 및 HTML 내장 그림 34개 확인.

- 최신 사용자 결정(Guenin-Macé 추가/Lam 제외): `04_basic_analysis_decom_054`의 alpha·beta·taxa에서 Lam을 완전히 제외하고 Guenin-Macé 2020을 biopsy 탐색 연구로 추가함. Alpha는 모든 연구 2,000 reads로 변경함. Beta·taxa는 기존 true 시료 및 reads≥1,000 기준 유지함. Guenin-Macé는 NC가 없어 공용 02 filtered phyloseq 사용(24개 중 beta·taxa 20개, alpha 18개: HC 8/HSL 4/HSN 6). Guenin-Macé의 BioSample tissue 부위 값을 보존하며 본문 HC armpit 설명과의 불일치, 플랫폼 및 HC 수 불일치를 보고서에 명시함. 부위가 겹치지 않는 HC–HS 비교를 부위 보정 질환 효과로 해석하지 않음.
- 이 054 버전의 swab 통합 beta는 Schneider·McCarthy·Hsu 3연구이며, Naik를 포함한 보정 전 연구별 분포는 4 swab 연구임. Ring과 Guenin-Macé는 연구별 그림에만 추가함. 공통 taxa는 Lam을 제외한 4 swab 연구 대상자 동일 가중 평균≥1%로 재계산하며 기존 15개를 강제로 유지하지 않음. Naik 군별 분석 보류, 색·nested facet·그림 크기 유지. 05·06·08 및 별도 with_glue 버전은 이번 수정 대상 아님. 아래 이전 4,000 reads/Lam 포함 기록보다 이 결정이 우선함.
- 이번 재계산 검증: beta·taxa 406시료/184명, alpha 2,000에 404시료 유지. 공통 표시 목록은 swab 114명의 대상자 동일 가중 평균 기준 14개+Other임. Lam은 입력·표·그림에서 제외, Guenin-Macé alpha는 HC 8/HSL 4/HSN 6임. Naik 군 미확정 유지, 조성 합 100%, 입력 phyloseq MD5 불변 확인. 통합 taxa 그림의 좁은 facet에서 부위명이 잘리지 않도록 부위 strip 글자만 세로 배치함. 현재 결과 폴더의 이전 Lam 전용 그림 및 이름이 바뀐 공통 그림만 정리하며 이전 보고서는 보존함.

- Glue 추가 후 beta 후속 요청: 하단 Ring/Glue 개별 ordination 대신 두 연구 146시료/75명의 **통합 보정 전 beta**로 교체함. 전체 genus union·0 채움·count+0.5 CLR·대상자×부위×군 평균, 연구 보정 없음. 왼쪽 연구 색/오른쪽 HC·HSN·HSL 색으로 같은 좌표 표시. Swab 통합 beta는 기존 species 보조 시각화 그대로이며 두 자료의 좌표계는 별도임. 채취법과 연구가 겹친다는 설명 유지. `F_beta_Ring_and_Glue` 및 `F_beta_swab_above_Ring_Glue_site_shapes` PNG/PDF/native PPTX 갱신. Alpha·taxa 구성 유지. 아래 이전 기록의 “각각 독립 ASV CLR beta”는 개별 연구 추가 그림에만 해당하며 합본 하단에는 더 이상 적용하지 않음.

- 후속 Glue 추가(사용자 확인): `analysis/04_basic_analysis_with_glue_20261202.Rmd`와 동일 이름 결과 폴더에 분리 저장함. 기존 054 및 포스터 원본 보존. Schneider Glue와 Ring punch biopsy를 alpha·beta 하단에 나란히 배치하고 taxa에도 Glue를 별도 표시함. Glue는 공용 03 decontam 0.4, reads≥1,000의 63시료/21명, alpha는 기존 4,000 기준의 59시료. Swab과 동일 대상자이므로 6연구/181고유 대상자 유지(총465시료). `source_study_id`는 원래 연구, `study_id`는 표시용 채취법 층을 구분함. Glue와 Ring은 swab 통합 beta·15개 genus 선정에서 제외. 각각 독립 ASV CLR beta이며 좌표계의 직접 비교 금지. 기존 alpha 값 동일, swab beta 좌표·통계 및 15개 목록 수치 일치(1e-10). PNG/PDF/native PPTX 36종, 주요 3종 PowerPoint 렌더 확인. 05·06·08 미변경.

- Facet 표시 후속 수정: 사용자가 facet 영역 식별을 요청하여 alpha·taxa를 모두 `ggh4x::facet_nested()`로 통일함. 연구·부위·군 strip에 단계별 회색/흰 배경과 회색 테두리, 패널 테두리 및 1.5mm 가로 간격을 표시함. 이 파일에서는 이전 strip 배경 없음 규칙보다 우선함. 데이터 색·계산값·연구 포함 기준·그림 크기·막대 간격·x축 이름은 유지.
- 후속 사용자 정정: Ring 2017을 누락하지 말 것. 공용 03 decontam 0.4의 Ring biopsy 83시료/54명을 alpha·공통 taxa·연구 자체 1% taxa·연구별 beta에 포함하며 `(biopsy)` 표시. Swab 통합 beta와 확정한 swab 127명 기반 공통 15개 선정은 유지. Ring HC는 Axilla, HS의 `axilla_or_groin`은 부위 구별 불가로 유지하고 임의 배정하지 않음. Alpha 4,000 적용 가능(최소 7,023 reads).
- Ring 추가 렌더 검증 완료: 총 402시료/181명, 그림 PNG/PDF 및 HTML 내장 그림 30개. Ring 자체 평균 ≥1% 항목 11개 + Other. 기존 swab beta 통계 파일과 byte 단위 동일, 6개 입력 MD5 불변, 시료 및 군별 조성 합 100% 확인.
- `analysis/04_basic_analysis_decom_054.Rmd`와 동일 이름의 result 폴더 사용. `054`는 파일명이며 decontam threshold는 0.4임. 기존 by_site_20261130 원본 보존.
- 기존 5개 swab 연구 유지. 공통 taxa 표시 목록은 전체 127명에 동일 가중치를 부여한 평균 상대조성 ≥1%의 15개 + Other로 확정. 연구별 교집합 기준은 폐기. 개별 연구 추가 그림은 각 연구의 대상자 동일 가중 평균 ≥1% 목록 사용.
- Alpha는 4,000 reads, 세로 violin/boxplot. Taxa는 ggplot 세로 누적 막대, 막대 사이 간격 유지, SampleID·군의 모든 x축 눈금과 이름 표시. 연구·부위·군 facet 한 줄, 시료 그림 가로 20인치, 군 평균 가로 12인치.
- 색은 2026-11-30 확정 Nanopore 팔레트와 기존 04 by-site 정의 유지: HC #007CAA, HSN #F1B3D4, HSL #E6007D. 기존 연구·genus의 이름별 색 유지, 새 표시 taxa만 색 추가.
- Naik 매칭 확정 전 군별 그림·군 비교 보류(사용자 확인). 전체 taxa 선정 및 군을 나누지 않는 Naik 시료별 조성에는 포함. Naik 후보표 자동 적용 금지. 군 보존 study 보정 beta는 군이 정해진 나머지 4개 연구로 계산하며, 5개 연구의 보정 전 연구 분포는 별도 표시.
- Beta는 참고본의 2×2 배치, 왼쪽 제목 있는 범례, 위·아래 통계표 및 50% 흰 배경 유지. 부위 shape 유무 두 판의 크기 동일. 05·06·08은 이번 작업 범위 밖임.
- 군 평균은 최초 요청의 부위 구분을 유지해 연구·부위별 패널에 군 막대를 배치함. `mean_by_site=TRUE`로 명시. 2026-12-02 Rmd 렌더 완료: 26개 그림 PNG/PDF 및 HTML 내장 그림 확인, 319시료/127명 유지, alpha 4,000 미달 0. 시료·군 평균 조성 합 100%, 5개 입력 MD5 불변 검증. 전체 20인치 그림은 모든 SampleID를 표시하되 글자가 작으므로 연구별 20인치 그림을 함께 제공함.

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

### 2026-11-30 — 06 연구 내 CV 3-fold 변경 (사용자 결정)

- Naik을 학습·평가에 유지한다. 세 연구의 연구 내 CV를 대상자 단위 **3-fold × 5회**로 변경했다(약 67/33). RF는 500 trees, `mtry = floor(sqrt(n_genera))`로 고정하며 내부 하이퍼파라미터 튜닝은 하지 않는다. SIAMCAT 내부 3-fold의 고정 모형 예측 평균 절차는 유지한다. CSV·LOSO 설정은 그대로다.
- 현재 06 제목과 workbook·그림 출력명을 v3로 변경했다. 렌더링 시 HTML도 `06_machine_learning_v3_YYYYMMDD.html`로 지정해 기존 v2를 보존한다.
- 검증: R chunk 전체 문법 검사 통과. 기존 05 메타데이터에 Naik 후보 라벨을 메모리에서만 적용하고 공통 부위 기준을 다시 적용해, 실제 연구 내 CV 코드의 90개 학습/평가 분할(3연구 × 2변환 × 5회 × 3fold)을 점검했다. 대상자 중복 없이 각 학습·평가 세트에 두 군이 존재했다. Naik 평가 fold의 HC는 1–2명, HSL은 4명이다. 모형 학습·내부 SIAMCAT 분할 검증은 아직 하지 않았다.
- 실행 전 남은 사항: 이 PC의 `genus_merged_decontam.rds`에는 `group_original`·`label_source`가 없고 Naik은 HSU 48시료로 남아 있어 최신 05 입력 갱신이 필요하다. 현재 R 4.5.2 라이브러리에서 SIAMCAT을 찾을 수 없다. 이번에는 06 코드 변경과 분할 검증만 했으며, 전체 분석 결과를 생성하거나 기존 결과를 덮어쓰지 않았다.

### 2026-11-30 — 06 v3 실행·검증 완료

- 사용자 요청으로 필요한 패키지를 설치했다: SIAMCAT 2.14.0(Bioconductor 3.22), metafor 5.2-1 및 의존 패키지. R 4.5.2에서 기존 05 Rmd를 재렌더링해 최신 HSL vs HC 입력 RDS를 갱신했다. Naik 후보 라벨과 `group_original`·`label_source`가 저장된 것을 확인했다. 05 그림 선택 코드는 이번 작업에서 변경하지 않았다.
- 06 v3: Schneider·Naik·McCarthy 192시료/81명. Schneider HC 20시료/10명·HSL 22시료/11명, Naik HC 20시료/5명·HSL 후보 27시료/12명, McCarthy HC 55시료/19명·HSL 48시료/24명. 대상자 단위 3-fold × 5회, 내부 튜닝 없음, 고정 RF 설정과 SIAMCAT 내부 3-fold 모델 예측 평균, 전체 genus count + 0.5 CLR을 적용했다. 상대조성 및 Axilla·Groin 민감도, 확정 HSL 비교도 완료했다.
- 산출물: `result/06_machine_learning/06_machine_learning_v3_20261130.html/.xlsx`, `06_AUROC_matrix_v3_20261130.png/.pdf`. 기존 v2는 보존했다. 예측 캐시 126개는 `cache/9a57a96a97f1ecfac4897b35831b0e23/`에 있다.
- 검증: workbook 9개 sheet를 읽고 연구 내 CV 50개·CSV 32개·LOSO 12개 AUROC(재사용 비교 포함)를 대상자 예측에서 재계산해 모두 일치했다. 고유 대상자 분할 45개에서 학습·평가 대상자 중복이 없고 두 군이 모두 존재했다. SIAMCAT의 pass 정규화가 음수 CLR 값을 그대로 유지하며 실제 RF learner에 튜닝 토큰이 없음을 확인했다. PNG와 HTML에 포함된 그림을 시각적으로 확인했다.
- CLR 연구 내 CV AUROC 중앙값(5회 범위): Schneider 0.891(0.855–0.955), Naik 0.667(0.433–0.833), McCarthy 0.862(0.836–0.908). 주 범위 LOSO AUROC(대상자 bootstrap 2,000회 95% CI): McCarthy 0.875(0.750–0.969), Naik 0.917(0.750–1.000), Schneider 1.000(1.000–1.000). 작은 평가군의 CI [1,1]은 불확실성 부재를 뜻하지 않으며, Naik 후보 라벨의 조성 기반 순환성과 소수 HC 한계는 유지된다.
- 재실행 환경: R 실행 후 `Sys.setlocale('LC_ALL', 'English_United States.utf8')`를 적용해야 한글 프로젝트 경로를 올바르게 인식한다. `grDevices::windowsFonts(Arial = grDevices::windowsFont('Arial'))`로 HTML 그림의 Windows 글꼴 경고를 해결했다. `RSTUDIO_PANDOC`는 `C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools`. 06의 최종 캐시 재렌더링에서 렌더 경고는 0개다.

### 2026-11-30 — 04 군·부위 표시 및 편집 가능한 PPT 출력

- 사용자 결정: 04는 Schneider·Naik·Lam·McCarthy·Hsu 5개 연구를 유지한다. Naik은 후보 HSL 27·HSN 21·HC 20을 적용하며 원래 HSU와 미검증 출처를 보존한다. Hsu는 43시료를 유지하고 그림에서 HSU를 **HS**로 표시한다. 05·06의 Hsu 제외 결정과는 별개다.
- 새 실행 파일: `analysis/04_basic_analysis_by_site.Rmd`. 기존 04 코드·결과를 덮어쓰지 않고 `result/04_basic_analysis/by_site_20261130/`에 HTML, workbook, PNG/PDF, 개별 PPTX, 통합 PPTX를 저장했다. 입력은 기존 04와 같은 02 decontam 전 true swab·read ≥1,000으로, 319시료/127명이다.
- 사용자 승인 rarefaction depth: Schneider 30,000 / Naik 5,000 / Lam 4,000 / McCarthy 8,000 / Hsu 30,000. 319시료가 모두 유지된다. 연구별 곡선·유지율표를 출력했다.
- **Alpha 배치 최종 정정:** 부위별 facet을 주 그림으로 쓰지 않는다. 기존 `figures/poster_alpha_violin.png`처럼 **연구별 행, Observed·Shannon 두 열의 가로 violin**으로 표시한다. 연구 안에서 HC·HSN·HSL, Hsu는 HC·HS. 대상자·군별 시료 평균이며, 3명 미만 군은 box와 점만 표시한다. 부위별 통계는 별도 표로 제공하고 그 별표를 통합 부위 포스터에 옮기지 않는다. 초기 부위별 alpha 그림은 최종 산출물에서 제거했다.
- Beta: 첨부된 2×2 포스터 구성을 유지한다(위 보정 전, 아래 study-adjusted / 왼쪽 연구 색, 오른쪽 군 색). 점은 대상자×부위×군 평균, shape은 부위. 모든 부위와 HSN을 시각화한다. 대상자당 총 가중치를 같게 하여 군을 보존하고 study 항만 제거한다. 타원은 색별 분포이며 반복 시료에 대한 독립 표본 검정이 아니다.
- 통합 Beta 왼쪽 위 통계는 **HSL/HS vs HC 공통부위 부분집합의 대상자 평균 123명**을 대상으로 한다. 그림의 네 군 전체에 대한 검정과 구분하는 문구를 넣었다. 보정 후는 visualization only로 표시한다. 연구별 Beta도 각각 별도 출력한다.
- Taxa: 전체 genus(상위 rank로 채운 이름 포함)를 유지하며 Other로 합치지 않는다. 기존 포스터식 연구별 가로 평균 조성을 먼저 제공하고, 각 연구의 부위×군 시료 조성 및 평균 그림을 별도 제공한다. 모든 이름 범례는 별도 55슬라이드다.
- PPT는 officer/rvg DrawingML로 출력했다. 주 그림 23슬라이드에 native shape 37,760개, 범례 55슬라이드에 native shape 6,552개이며 raster picture 0개다. 실제 PowerPoint로 모든 슬라이드를 열어 PNG 렌더링하고 확인했다. Alpha 단독 PPT는 192개 도형·텍스트로 편집할 수 있다.
- 검증: 원본 군 보존, Naik/Hsu 군별 수, depth 전후 시료 수, 대상자·군별 alpha 중복 없음, 조성 합 1, PPT XML의 native shape/text 및 bitmap 부재를 확인했다. 현재 05·06 코드와 결과는 변경하지 않았다.
### 2026-11-30 — 06 최종 violin·통합 ROC·행렬 구성 완료

- 주 결과는 ① 논문형 CV·CSV·LOSO violin 성능 비교 `F06A_validation_performance_CLR`, ② 단일 macro-average CV·LOSO ROC `F06B_ROC_macro_CV_LOSO_CLR`, ③ 학습 연구(열) × 평가 연구(행) 행렬 `F06C_AUROC_matrix_CLR`로 각각 저장한다. 각 파일은 PNG 300 dpi와 벡터 PDF다. 이전 facet ROC·연구별 ROC 파일은 최종 산출물에서 제거했다.
- 성능 비교는 Romano et al. 2025 Fig. 2의 형식을 따른다. 각 평가 연구의 방향 있는 CSV AUROC 2개를 중앙의 회색 violin으로 그리고 평균±SD는 중앙의 회색 원·선, 연구 내 3-fold × 5회 AUROC 중앙값은 왼쪽의 파란 원, LOSO는 오른쪽의 노란 삼각형으로 표시한다. 원 저장소 `16S/R_analyses/AC_metaG_16S.Rmd`의 `position_dodge2(width = 0.5)`를 확인해 두 점을 연구 중심에서 각각 ±0.125만큼 분리했다. 배경색 띠와 전체 평균선은 넣지 않는다. 연구가 3개뿐이라 violin 밀도는 값 2개에 기반한 탐색적 표시다.
- 통합 ROC는 연구마다 대상자별 5회 OOF 평균 점수로 만든 CV ROC와 LOSO ROC를 공통 FPR 격자에서 보간한 뒤 TPR을 평균한 macro-average다. 연구별 모델 원점수를 대상자 수준에서 직접 합치지 않는다. 표시 AUC는 연구별 AUROC의 산술평균이며 CV 0.851, LOSO 0.931이다. 총 평가 대상자는 3연구 81명이다.
- 행렬 대각선은 CV 중앙값(회색 테두리), 비대각선은 방향별 CSV다. CSV mean은 대각선을 제외한 외부 CSV 평균이며 LOSO를 별도 열로 표시한다. Naik 단독 학습 결과는 탐색 결과 기호 †를 유지한다. 2연구 확정 HSL 비교에서는 외부 CSV와 중복되는 LOSO를 별도 표시하지 않는다.
- 모델 재학습 없이 기존 예측 캐시 126개를 재사용했다. 주 결과의 violin·통합 ROC·행렬과 상대조성·확정 HSL 보조 파일을 시각적으로 확인했고 v3 HTML에는 주 결과를 독립 그림으로 순서대로 반영했다.

### 2026-11-30 — 06 포스터용 patchwork 합본 추가

- 사용자 후속 지시에 따라 세 주 결과의 독립 파일을 유지하면서, 포스터 Machine learning 영역용 가로 1행 합본 `F06ABC_ML_validation_composite_CLR`을 추가한다. 순서는 성능 비교–통합 ROC–AUROC 행렬이고 상대 폭은 1.05:1.05:1.85다. PNG 300 dpi와 벡터 PDF로 저장하며 v3 HTML에도 표시한다.
- 통계값이나 모델은 변경하지 않는다. 기존 예측 캐시 126개로 세 ggplot 객체를 복원한 뒤 `patchwork::wrap_plots()`로만 조립한다.

### 2026-11-30 — Schneider AUROC 1.00 의심 결과 재점검

- 사용자 지적에 따라 주 CLR LOSO(Schneider 평가)를 캐시 없이 동일 seed 30001로 다시 학습했다. 기존 대상자 점수와 최대 차이는 5.55e-17이었다. 학습·평가 시료 ID 및 대상자 ID 교집합은 0, 학습·평가 간 동일 count profile도 0이었다. 이 검사는 ID/완전 동일 count 중복을 확인한 것으로 원자료 수준의 모든 중복·교란을 배제하지는 않는다.
- 동일 학습 모델에서 holdout HC/HS 라벨을 전부 반대로 바꿔 다시 예측해도 예측 행렬 차이는 0이었다. 평가 라벨로 점수가 결정되는 현상은 이 점검에서 발견되지 않았다.
- 시료 단위 AUROC는 0.9568182(42시료), 대상자 안에서 두 시료 점수를 평균한 뒤 AUROC는 1.000(21명)이었다. HC 10명 점수 0.108–0.539, HSL 11명 0.571–0.705로 110개 군 간 순서쌍이 모두 일치했다. 고정 0.5 임곗값 정확도는 20/21로 AUROC 1을 100% 정확도와 동일시하면 안 된다.
- 공통 부위 학습 민감도의 Schneider LOSO AUROC는 0.990909이며, 소수 대상자의 완전 순위 분리와 퇴화한 bootstrap CI [1,1]을 일반화 성능의 확정으로 해석하지 않는다. 기존 결과·그림 숫자는 재현되었으므로 수정하지 않았다.

### 2026-11-30 — 04 Beta·taxa 포스터 스타일 복원

- 사용자 후속 지시: Alpha는 괜찮으므로 그대로 유지하고, Beta·taxa는 AGENTS.md와 원본 포스터의 형식·색을 따를 것. 앞선 기록의 임의 전체-genus 색과 범례 55슬라이드는 사용자 확정 스타일이 아니며 이번 수정으로 대체한다.
- Alpha의 계산·배치·색 및 개별 PNG/PDF/PPTX를 보존했다. Alpha PNG SHA256은 `B493B19700AAF33DAF76B0B5455C7D7429923DDE6A899CBB46FDEE9FA39A467E`로 수정 전후 동일하다. 입력·rarefaction depth·Beta 좌표 계산도 변경하지 않았다.
- Beta는 원본 `for_poster/poster_beta_pooled_aitchison_ellipse.png`의 2×2 배치, 작은 점·타원, 축 제목만 표시, 좌하단 통계표, 하단 범례를 복원했다. 연구 색은 기존값, 군 색은 HC 파랑·HSL/HS 빨강·HSN 주황이다. shape=부위를 유지하며 부위 범례 공간만 추가했다. 보정 후 그림은 시각화 전용으로 검정값을 새로 붙이지 않는다. 통계표의 HS는 HSL/HS vs HC 공통부위 부분집합임을 본문에 명시한다.
- Taxa의 “다 보여줘”가 전체 군·부위인지 모든 genus인지 질문했으며, 답변 전에는 이번 원본 복원 지시에 따라 **원본에 표시된 12개 genus와 Other의 동일한 색·순서·오른쪽 범례**를 적용한다는 가정을 알렸다. 새 top-12 선정이나 prevalence filtering은 하지 않는다. 원본 12개 이름을 고정하고 나머지는 그림에서만 Other로 합친다. 전체 genus 값은 두 TSV에 보존한다.
- Taxa는 연구별 시료 그림 다음에 부위별 대상자 가중 평균을 표시하고, 마지막에 원본과 같은 연구별 가로 막대 포스터를 제공한다. Naik 후보 HSL/HSN, Hsu 표시 HS, 모든 부위를 유지한다.
- 개별 PPT의 native DrawingML을 원래 캔버스에서 만든 뒤 통합 PPT에서 그룹 전체를 비례 확대한다. 큰 캔버스에 재작도하여 글자·점만 작아지던 문제를 수정했다. PNG는 수정 그림에 대해 300 dpi다.

- 최종 검증: HTML 내 PNG 23개 디코딩 정상, 통합 PPT 23슬라이드를 실제 PowerPoint에서 렌더링했다. 원본 포스터 대비 색·배치·글꼴 비율과 Naik 부위 facet을 확인했다. native shape 7,371개, raster picture 0개이며 공통 범례는 1슬라이드다. 이전의 잘못된 전체-genus 범례 개별 파일 165개를 정리했다.

### 2026-11-30 — Beta 범례 위치·제목 후속 수정

- 사용자 명시 지시: Beta diversity 범례는 왼쪽에 배치하고 각 범례 제목을 지우지 않는다. 연구별 Beta는 Group·Body site, 통합 Beta는 Study·Group·Body site 제목을 표시한다. 왼쪽 범례 공간만 추가하고 색·shape·좌표·통계·Alpha·taxa 구성은 유지한다. 이전 하단 범례 지침보다 이 후속 지시를 우선한다.

### 2026-11-30 — Beta 표시 군을 HS·HC로 통합

- 사용자 지시: Beta 그림이 복잡하므로 HS와 HC 두 군으로 묶는다. 연구별 Beta와 통합 Beta의 군 색·타원·범례에 표시용 beta_group을 사용한다. HSL·HSN·미분류 HS는 HS(빨강), HC는 파랑이다. 왼쪽 범례와 Study·Group·Body site 제목 및 부위 shape을 유지한다.
- 이번 요청은 그림 표시 변경으로 적용했다. 점의 대상자×부위×원래 군 단위, ordination 좌표, study 보정 및 기존 HSL/미분류 HS vs HC 부분집합 검정은 변경하지 않는다. HSN을 포함한 표시 군과 기존 검정 대상의 차이는 보고서에 명시한다. Alpha·taxa의 병변/비병변 구분은 그대로 둔다.

### 2026-11-30 — 포스터용 Beta 부위 표시 없는 추가판

- 사용자 요청으로 기존 통합 2×2 Beta를 유지하면서 부위 shape·Body site 범례를 생략한 추가 그림 하나를 만든다. 모든 점은 원(shape 16), Study·Group 범례는 제목을 포함해 왼쪽에 표시한다. 군 색은 HC 파랑·HS 빨강이다.
- 부위나 시료를 제외하거나 좌표·타원·통계·대상자 평균 단위를 재정의하지 않는다. 파일 이름은 poster_beta_pooled_aitchison_no_site이며 PNG·PDF·편집 가능한 개별 PPTX와 보고서·통합 PPT에 추가한다.

### 2026-11-30 — 통합 Beta 보정 전·후 통계표 표시

- 사용자 후속 지시: 통계값은 위·아래 모두 표시한다. 부위 shape판과 부위 표시 없는 포스터판 모두 왼쪽 위에 보정 전, 왼쪽 아래에 보정 후 Study·HS의 R²·p 표를 둔다. 기존 보정 후 통계 생략 지시는 이 요청으로 대체된다.
- 보정 전과 같은 HSL/미분류 HS vs HC 공통부위 부분집합·대상자 평균·모형·permutation 설정을 쓴다. 아래쪽은 그림에 사용한 연구별 CLR 이동량을 동일 대상자 평균에 적용한 전체 차원 거리로 계산하며, 2D 축 좌표만 검정하지 않는다. 추정 보정량을 고정한 탐색적 참고 검정이므로 주 분석 또는 연구 효과 제거의 독립 검증으로 해석하지 않는다. 보정 전·후 각각 두 항에 BH를 적용하고 beta_pooled_adjusted sheet에 원래 정밀도 p·q·R²를 저장한다. 점·좌표·색·범례·Alpha·taxa는 바꾸지 않는다.

- 검증 결과: 위·아래 모두 동일 123명. 보정 후 Study R²=0.03938203517529552, p=q=0.0202; HS R²=0.04342477705409879, p=0.0001, q=0.0002. 이 부분집합의 보정 후 Study 효과는 0이 아니므로 0으로 강제 표시하지 않았다. 두 개별 PPT 모두 native R²·p 표 2개 및 bitmap 부재를 확인했고 Alpha·taxa PNG 해시는 동일하다.

### 2026-11-30 — 포스터 PCoA 75% 축소·통계표 배경

- 사용자 요청: 전체 plot 폭·높이를 3/4로 줄이되 범례 크기는 유지하고 통계표 뒤에 투명도 50% 흰색 배경을 둔다. 현재 부위 표시 없는 포스터판을 4.9×3.5 in에서 3.675×2.625 in로 줄이며, Study·Group 범례 제목 7.5 pt·항목 6.5 pt·기호 크기는 유지한다.
- 통계표는 텍스트를 투명하게 하지 않고 표 전체 뒤에 하나의 흰색 alpha 0.5 사각형을 추가한다. 부위 shape판에도 같은 표 배경을 적용한다. 작은 포스터에서 표가 패널 밖으로 나가지 않도록 inset 위치를 조정한다. 좌표·통계값은 유지한다.
- 통합 PPT에서 축소판을 다시 슬라이드 가득 키우지 않도록 이전 포스터의 확대율을 유지한다. 따라서 통합 PPT에서도 그림은 75% 크기가 되고 범례 글자·기호의 실제 크기는 유지된다.

- 최종 확인: 개별 PPT 캔버스 3.675×2.625 in, 범례 제목 7.5 pt·항목 6.5 pt 유지. 흰색 반투명 사각형 2개의 DrawingML alpha는 약 49.8%(8-bit 반올림)이고 텍스트는 불투명하다. 통합 PPT의 포스터는 기존 11.9×8.5 in에서 8.925×6.375 in로 줄었다. 실제 PowerPoint 렌더에서 통계표가 패널 안에 들어오는 것을 확인했다.

### 2026-11-30 — PCoA 축소 취소 및 Nanopore 색상 시안

- 사용자 후속 요청으로 부위 표시 없는 포스터 PCoA를 축소 전 4.9×3.5 in로 복구했다. 범례 글자·기호와 위·아래 통계표의 50% 투명 흰 배경은 유지한다. HTML·PNG·PDF·개별/통합 PPT를 재생성했다. 개별 PPT 캔버스 4480560×3200400 EMU, bitmap 0개이며 실제 PowerPoint 렌더를 확인했다. Alpha·taxa 기존 PNG 해시는 동일하다.
- 사용자가 Oxford Nanopore의 poster-apps-metagenomics.pdf에서 색상 영감을 받는 방향을 명시했다. 기존 팔레트 유지 규칙을 새 색상 시안을 막는 제약으로 적용하지 않는다. 별도 시안에서 HC 청록 #007CAA, HS/HSL 자홍 #E6007D, HSN 연분홍 #F1B3D4, Hsu alpha HS 진한 자홍 #A41A68을 적용했다. 연구·taxa·forest·heatmap·ML도 같은 계열로 맞췄다. 연분홍 등은 참조 팔레트에서 파생한 색이며 전부 원본의 직접 추출값이라고 주장하지 않는다.
- 시안은 `result/04_basic_analysis/poster_nanopore_palette_20261130/`에 7개 패널 PNG/PDF와 8쪽 색상 검토 PDF로 저장했다. 첫 페이지는 큰 Beta와 taxa 색상 견본이며 최종 포스터 배치가 아니다. 기존 분석의 색상은 시안 승인 전까지 보존한다. `analysis/Rscript/poster_nanopore_palette_20261130.R`는 저장된 통계·좌표·예측만 사용하며 모델을 새로 적합하지 않는다.

### 2026-11-30 — 사용자 결정으로 04 Hsu 병변 분류 확정·재분석

- 사용자가 Hsu의 HS 시료를 병변으로 확정하고 04 재실행을 지시했다. `data/metadata/hsu_hsl_adjudication_20261130.tsv`의 33개 시료를 HSL로 적용한다. 기존 04의 Hsu 표시 HS 지침을 대체하며, HC 10개는 유지한다. 근거는 저자들의 SID 2021 abstract 217에 기재된 병변 채취 방법과 사용자 판정이다. 연구 수준 근거이므로 개별 SRA 라벨을 독립 검증했다고 주장하지 않는다. 원래 HSU는 `group_original`, 판정은 `label_source=study_literature_user_confirmed` 및 별도 provenance 열에 보존한다. 해부학적 부위와 F/T 치료 시점은 미상으로 유지한다.
- 5연구 319시료/127명 및 승인된 연구별 rarefaction depth를 유지했다. Alpha·taxa의 Hsu는 HC/HSL, Beta는 표시용 HC/HS를 유지한다. Naik 후보 HSL/HSN과 그 출처는 변경하지 않았다. 05·06의 연구 포함 기준은 이번 04 요청에 따라 변경하지 않는다.
- 군을 보존하는 study 보정 모형의 Hsu 군이 HSL로 합쳐지므로 보정 후 좌표와 검정을 다시 계산했다. 123명 부분집합의 보정 전 Study R²=0.2312073, HS R²=0.0348773, 각각 p=0.0001. 보정 후 Study R²=0.0026314, p=1; HS R²=0.0452369, p=0.0001이며 보정 후 검정은 추정 이동량을 고정한 탐색 결과다. 정확히 p=0.0001인 결과를 <0.0001로 표시하던 포맷 경계도 바로잡았다.
- 같은 시료 ID, Alpha 수치와 보정 전 좌표가 변경 전과 동일함을 확인했다. 통합 PPT 24슬라이드는 native shape 8,621개, bitmap 0개다. Alpha·Beta·taxa 개별 PPT를 실제 PowerPoint로 열고 렌더링해 확인했다. PCoA 복구 크기, 왼쪽 범례 제목, 위·아래 통계표와 50% 흰 배경은 유지한다.
- Nanopore 색상 시안도 새 HSL 분류·좌표·통계로 갱신한다. 축 설명률은 하드코딩하지 않고 새 workbook의 `ordination_axes`에서 읽는다. Hsu만 별도 HS 색으로 표시하던 예외는 제거했다.


### 2026-11-30 — 연결된 HTML 갱신 누락 수정

- 사용자 지적을 확인한 결과, 이전 실행은 PNG/PPT/workbook을 새로 저장했으나 `rmarkdown::render()`의 기본 출력 경로 때문에 HTML만 `analysis/04_basic_analysis_by_site.html`에 생성됐다. 사용자가 열고 있던 `result/04_basic_analysis/by_site_20261130/04_basic_analysis_by_site_20261130.html`은 구버전이었다. 이전 HTML 검증은 이미지 개수·디코딩만 확인해 잘못된 최신성 판단을 했다.
- 재현 가능한 실행 진입점 `analysis/Rscript/render_04_basic_analysis_by_site.R`에서 output_file과 output_dir를 명시하여 연결된 최종 HTML을 갱신한다. 본문 첫머리에 생성 시간과 Hsu HSL 반영판 표시를 넣는다. 향후 검증은 반드시 배포 경로의 HTML에서 직접 추출한 그림·본문을 확인한다.
- Hsu 개별 Beta는 HC/HSL로 표시한다. 다른 연구 개별 Beta와 통합 Beta의 HS는 HSL+HSN을 묶은 기존 사용자 요청을 유지한다. Alpha 및 모든 Hsu 조성의 표시군은 HC/HSL이다.
- 부위 shape가 있는 통합 Beta와 없는 포스터 Beta는 모두 4.9×3.5 in, PNG/HTML 내장 이미지 1470×1050 px, 같은 개별 PPT 크기와 통합 PPT 배율을 사용한다. 구버전 HTML의 포스터 이미지는 1102×787 px로 남아 있었으며 이것도 올바른 HTML 배포로 해결한다. 이번 수정은 라벨·보고서 전달 수정이며 분석값을 변경하지 않는다.

### 2026-11-30 — Nanopore 색상을 04 본 결과에 적용 (사용자 확정)

- 사용자가 앞서 만든 Nanopore 색상 시안으로 alpha·beta·taxa를 바꾸어 보여 달라고 명시했다. 시안에만 적용하고 본 결과의 기존 색을 유지하던 지침은 이 요청으로 대체한다. `04_basic_analysis_by_site.Rmd`의 전체 그림(rarefaction 포함), HTML, PNG/PDF, 개별·통합 native PPT에 같은 팔레트를 적용한다.
- 군: HC #007CAA, HSL/HS #E6007D, HSN #F1B3D4. 연구: Schneider #007CAA, Naik #9FD6E5, Lam #00826C, McCarthy #494999, Hsu #F7A400. Genus 12개와 Other는 앞선 시안의 이름별 색을 그대로 사용하며 재선정하지 않는다.
- Hsu HSL 라벨, 연구별 alpha 배치, 두 통합 Beta의 동일 크기, 왼쪽 범례 제목, 위·아래 통계표 및 반투명 흰 배경을 유지한다. 데이터·통계·좌표·희석 깊이는 변경하지 않는다. 최종 HTML은 반드시 지정된 result 경로에 렌더링한다.

- 검증 완료: 색상표 외 workbook 모든 sheet의 값이 변경 전과 동일하다. 최종 HTML의 alpha·Hsu beta·두 통합 beta·taxa에 새 팔레트가 들어 있고, alpha의 0.75 투명도 혼합색도 확인했다. 통합 PPT 24슬라이드 모두 새 색상과 native 객체를 포함하며 기존 팔레트 색 및 bitmap은 없다.

### 2026-11-30 — PCoA 표시군을 HSL·HSN·HC로 분리 (사용자 확정)

- 사용자가 HSU라고 쓴 것은 비병변 HSN을 의미한다고 확인했다. 기존 Beta의 HS/HC 통합 표시를 대체하여 연구별 및 통합 Beta에서 HC #007CAA, HSN #F1B3D4, HSL #E6007D로 분리한다. Hsu에는 HC·HSL만 있으며 HSU 군을 새로 만들지 않는다.
- 통합 그림의 왼쪽 연구별 색은 유지하고 오른쪽 군 색·타원·범례를 세 군으로 나눈다. 타원은 기존처럼 고유 대상자 4명 이상인 군만 표시한다. 시료·점 집계·좌표·study 보정·PERMANOVA 비교는 바꾸지 않는다.
- 보정 전·후 통계표 행 이름을 HSL vs HC로 명시한다. HSN을 포함하는 세 군 전체 검정으로 오해하지 않도록 본문에도 같은 범위를 적는다. 긴 행 이름을 수용하도록 통계표 inset 위치만 조정하고 흰색 50% 배경·글자 크기를 유지한다.
- site shape판과 원형 포스터판의 동일 크기, 왼쪽 Study·Group·Body site 제목, Nanopore 색상 및 native PPT 출력은 유지한다.

- 검증: workbook의 표시용 beta_group 외 모든 값이 변경 전과 동일하다. 최종 HTML의 두 통합 Beta에서 세 군 색과 1470×1050 px를 확인했다. 두 개별 PPT의 HC·HSN·HSL 범례, HSL vs HC 통계행 2개, 동일 캔버스 및 native 객체를 확인했다. 별도 Nanopore 검토 PDF도 세 군으로 갱신했다.


### 2026-11-30 — 05 Genus HSL vs HC Nanopore 편집형 포스터

- 사용자 요청으로 기존 05 Genus forest + 조성 heatmap을 Nanopore 색상으로 다시 그렸다. HC #007CAA, HSL #E6007D, 연구 색은 최신 04와 같고 CLR z-score는 청록–흰색–자홍이다. 기존 20개 genus 선택·순서와 192시료(HC 95/HSL 97), 저장된 추정값·CI·q를 유지했다. 모델 재학습이나 05 연구 포함 기준 변경은 하지 않았다.
- 재현 스크립트: `analysis/Rscript/05_genus_nanopore_editable_20261130.R`. 기존 workbook 및 count/metadata RDS를 읽고 05 Rmd의 plotting 함수만 재사용한다. 앞선 색상 시안의 theme과 study 색을 사용한다.
- 결과: `result/05_meta_analysis/for_poster/05_genus_HSL_vs_HC_nanopore_editable_20261130.pptx` 및 같은 stem의 PNG/PDF·표시 genus TSV. 원래 보고서와 species 그림은 이번 개별 Genus 그림 요청에서 덮어쓰지 않았다.
- PPT 1슬라이드(316×196 mm), native shape 4,649개, text run 64개, bitmap/media 0개. Heatmap 셀과 연속 색상 범례도 개별 벡터 객체다. 실제 PowerPoint로 열고 PNG 렌더를 확인했고, 표시된 20개 pooled effect가 원본 workbook과 일치함을 확인했다.

### 2026-11-30 — 그림 변경 없이 세 군 PERMANOVA 참고값 계산

- 사용자 요청은 그림을 다시 그리지 않고 HSL·HSN·HC 전체 검정 R²·p를 확인하는 것이다. `analysis/Rscript/04_beta_three_group_permanova_20261130.R`에서 기존 species-union CLR과 study 보정량을 복원했으며, 보정 전·후 좌표가 저장된 04 좌표와 1e-8 이내로 같은지 검증했다. 2D 점 좌표가 아닌 전체 차원의 CLR 거리를 사용한다.
- 전체 319시료/127명을 대상자×군별로 평균하여 154개 profile(HC 51, HSN 27, HSL 76)을 분석했다. 모형 `distance ~ study_id + group`, marginal R², seed 42, 9,999 permutations. Group p는 연구 내 permutation, Study p는 자유 permutation이다. 모든 부위를 포함하므로 기존 HSL/HC 공통부위 123명 분석과 N·필터가 다르다.
- **탐색적 참고값만 제공한다.** 27명은 HSL·HSN 양쪽 profile에 포함되어 있어 study 내 permutation만으로는 반복측정 상관을 완전히 반영하지 못한다. subject strata만 걸면 HC와의 대상자 간 비교를 검정할 수 없어 그렇게 하지 않았다. 이 p를 반복측정이 해결된 확정적 세 군 omnibus 검정으로 쓰지 않는다. 보정 후도 추정 study 이동량을 고정한 참고값이다.
- 결과는 `result/04_basic_analysis/by_site_20261130/three_group_permanova_exploratory_20261130.tsv`에 별도 저장했다. 기존 그림·HTML·PPT·통계 workbook은 변경하지 않았다.


### 2026-11-30 — 05 Genus 범례 오른쪽 정렬·beta 색 연결

- 사용자 요청으로 05 편집형 Genus 그림의 heatmap 양 끝색과 질환 annotation 색을 현재 04 Beta 팔레트에서 직접 읽도록 연결했다(HC #007CAA, HSL #E6007D). 연구 annotation 색도 같은 04 정의를 사용한다. 연속 heatmap은 이 두 색 사이 흰색 중심의 CLR z-score다.
- 범례는 모두 오른쪽 세로 배치하며 Effect → Study → Annotation → CLR z-score 순서다. CLR z-score는 범례 묶음 맨 아래의 가로 색상 막대다. 글자 크기를 유지하며 오른쪽 범례 공간을 위해 전체 캔버스를 366×196 mm로 확장했다.
- 기존 PPT/PNG/PDF를 갱신했다. 표시 genus TSV는 변경 전과 byte 단위 동일하며, PPT의 범례 위치·순서와 bitmap 부재를 확인했다. 실제 PowerPoint 렌더에서 잘림 없이 표시됨을 확인했다.


### 2026-11-30 — 05 Study 범례 색 수정

- 사용자 지적으로 회색 Study 기호 범례를 수정했다. 05에 포함된 Schneider #007CAA, Naik #9FD6E5, McCarthy #494999를 beta와 동일하게 표시한다. Study 기호의 색은 heatmap의 연구 annotation, 모양은 forest의 연구 추정값을 나타낸다. Forest 점 자체의 색은 기존 효과 방향을 유지한다.
- 혼합 Annotation 범례를 없애고 중복된 연구 색 항목을 Study 범례에 합쳤다. 질환은 Group(HC #007CAA, HSL #E6007D)으로 별도 표시한다. 오른쪽 순서는 Effect → Study → Group → CLR z-score다. 포함되지 않은 Lam/Hsu/HSN 항목은 추가하지 않는다.
- PNG에서 색과 범례 구성을 확인했고 PPT XML에서 오른쪽 범례의 정확한 색 코드, Annotation 제목 제거, bitmap 부재를 확인했다. 기존 편집형 PPT/PNG/PDF를 갱신했다.

### 2026-11-30 — 06 Hsu 외부 검증 추가

- 사용자 확인: 이번 요청의 HSU는 비병변 HSN이 아니라 **Hsu 2022 연구**다. 기존 Schneider·Naik·McCarthy 학습에 Hsu를 넣지 않고 별도 외부 검증을 추가한다. 기존 06 v3의 CV·CSV·LOSO와 05 포함 기준은 변경하지 않는다. 04의 Hsu HSL 판정을 이번 외부 평가에도 적용한다.
- 새 보고서 `analysis/06_hsu_external_validation.Rmd`, 실행 진입점 `analysis/Rscript/render_06_hsu_external_validation.R`. 결과는 `result/06_machine_learning/hsu_external_20261130/`의 HTML·workbook·TSV·PNG/PDF·native PPTX다.
- 주 모델은 기존 06과 같은 SIAMCAT 고정 RF 500 trees, mtry=floor(sqrt(p)), 내부 대상자 단위 3-fold 모델 예측 평균이다. 학습 192시료/81명에서만 연구별 prevalence ≥10% 및 total ≥10 교집합 genus 47개를 선택한다. 기존 05/06의 1,374개 genus 좌표계(count +0.5 CLR)를 유지하고 Hsu-only genus를 추가하지 않는다. 이 기존 좌표계에는 Lam 유래 항목도 있으므로 완전히 학습 3연구에서만 생성된 좌표계라고 주장하지 않는다.
- Hsu 43시료/29명(HSL 33시료/19명, HC 10시료/10명)을 모두 예측해 대상자별 평균 점수로 평가한다. Baseline-labelled 27명(HSL 17/HC 10)을 같은 모델에서 별도 평가한다. HSL 2명은 추적 시료만 있다. F/T의 정확한 시점·치료 의미 및 부위는 미상이다. NC가 없어 Hsu는 02 filtered 입력이며, 학습 3연구의 03 decontam 입력과 조건이 다르다. Hsu read의 고정 genus 좌표계 보존 비율은 시료별 84.44–100%다.
- Naik 후보 라벨 민감도로 Schneider·McCarthy 145시료/64명만 별도 학습했으며 genus 123개다. Hsu 결과로 모델·cutoff를 선택하지 않았고 네 평가 조합을 모두 보고했다.
- AUROC(대상자 층화 bootstrap 2,000회 95% CI): 주 모델 전체 시점 1.000 [1.000–1.000], baseline-labelled 0.976471 [0.911765–1.000]; Naik 제외 전체 시점 0.994737 [0.968421–1.000], baseline-labelled 0.952941 [0.852941–1.000]. 전체 시점 평균의 완전 순위 분리로 생긴 [1,1]은 불확실성 부재 또는 100% 정확도가 아니다. CI는 고정 모델에 조건부이며 학습 불확실성을 포함하지 않는다.
- 검증: 학습–평가 시료/대상자 중복 0, 동일 aligned count profile 0, 내부 fold 대상자 중복 0. 평가 라벨 반전 시 예측 차이 0. 독립적인 HSL–HC 점수쌍 순위 계산으로 네 AUROC를 재확인했다. 두 번의 같은 seed 실행 결과도 일치했다. 입력 04/05 및 기존 06 workbook MD5 불변을 확인했다.
- 색은 최신 04에서 읽어 Hsu ROC 주황 #F7A400, HC 청록 #007CAA, HSL 자홍 #E6007D를 적용한다. 개별 ROC·점수·민감도와 ROC+점수 합본의 4개 PPTX는 bitmap/media 0, 모두 native 도형·텍스트다. 실제 PowerPoint에서 합본을 열어 렌더링했고, 최종 배포 HTML의 내장 PNG 2개 및 경고 부재를 확인했다.

### 2026-11-30 — 06 포스터 ML 3패널 크기 조정·편집형 PPT

- 사용자 첨부 포스터의 오른쪽 아래 ML 영역에 맞춰 기존 성능 비교–macro ROC–AUROC 행렬을 280×125 mm 한 슬라이드로 구성했다. Nanopore 계열 청록·회색과 teal 행렬을 적용하고 글자·범례·여백을 조정했다.
- 재현 스크립트 `analysis/Rscript/06_ml_poster_editable_20261130.R`는 기존 v3 workbook의 저장된 예측과 결과를 읽는다. 모델 재학습·원본 결과 변경 없이 기존 3연구 HSL vs HC, 81명 결과를 사용하며, 별도 Hsu 외부 검증 결과는 이 3패널에 포함하지 않는다. Macro ROC AUROC는 CV 0.851, LOSO 0.931이다.
- 출력은 `result/06_machine_learning/for_poster/06_ML_poster_editable_20261130.pptx`와 같은 stem의 PNG/PDF 및 `_values.xlsx`다. 기존 포스터 PPT 자체를 편집한 것이 아니라 삽입용 개별 그림이다.
- 검증: PPT 1슬라이드 280×125 mm, native shape 223개, text run 75개, bitmap/media 0개. 행렬 15개 값이 원본 workbook과 일치하며 실제 PowerPoint 렌더에서 잘림·겹침 없이 표시됨을 확인했다. 곡선·점·행렬 셀·연속 범례도 벡터 객체로 편집 가능하다.

### 2026-11-30 — 06 ML 왼쪽 패널 가로 폭 2/3

- 사용자가 '2.3'을 현재 폭의 2/3로 명확히 했다. 왼쪽 성능 비교의 plotting area 폭만 64.518→43.012 mm로 줄였다. 가운데 64.518 mm, 오른쪽 100.003 mm 및 글자·점·세로 크기는 유지했다. 캔버스는 약 258.49×125 mm로 줄어들며 동일 PPT/PNG/PDF를 갱신했다.
- 가운데 ROC의 정의를 코드에서 확인했다: CV는 대상자별 5회 OOF 점수 평균으로 연구별 ROC를 구하고, LOSO는 두 연구 학습→남은 연구 평가의 세 연구별 ROC를 구한다. 공통 FPR 격자에서 각 연구 ROC를 동일 비중으로 평균하며 AUC 표시는 세 연구별 AUC의 산술평균이다(CV 0.851, LOSO 0.931). 세 연구를 모두 합쳐 학습한 단일 모델의 ROC가 아니다.
- 동일 ragg 장치에서 변경 전후 세 패널 폭을 비교했고 실제 PowerPoint 렌더로 좁아진 연구명·범례 배치가 잘리지 않음을 확인했다. 데이터·예측·검증 방법은 변경하지 않았다.

### 2026-11-30 — Hsu baseline 출처 재점검 및 정정

- 사용자가 baseline 시료가 있었다면 05/06 포함 가능했는지 질문해 원자료와 메타데이터 생성 코드를 추적했다. `02_Meta_papers/metadata_enriched/build_harmonized_sample_metadata.py`의 `hsu_rows()`는 `HS...`를 baseline, `NC...`를 baseline_control, `F.HS...`/`T.HS...`를 followup_F_unknown/followup_T_unknown으로 직접 매핑한다. 이것은 공개 자료의 명시적 시점 변수가 아니라 ID 형식에 따른 로컬 파생값이다.
- `data/metadata/PRJNA724864_Hsu_2022_BioSample.xml` 43개 레코드의 속성은 collection_date(연도), 환경·숙주·국가·좌표·host_subject_id이며 baseline 또는 치료 시점 속성은 없다. F/T의 정확한 의미도 미확인이다. 따라서 앞서 baseline 중심 주 평가를 추천한 설명은 근거가 부족했다. 기존 baseline-labelled 27명 결과는 **접두사 없는 HS 17개 + NC 10개 부분집합**의 탐색 결과로만 해석하며, 치료 전 성능으로 인용하지 않는다.
- `docs/05_body_site_audit_20261130.md`의 '공개 시료 메타데이터에 baseline 기록'이라는 잘못된 표현을 정정했다. 원본 ID·파생 timepoint 열·기존 수치와 모형 포함 기준은 이번 확인에서 변경하지 않았다. Hsu를 05/06 학습에 포함할지 여부는 시점·부위 및 외부 검증 역할을 구분해 결정해야 한다. NC 부재 자체는 05의 Lam도 해당하므로 Hsu의 절대적인 제외 사유로 쓰지 않는다.

### 2026-11-30 — 07 Hsu·Ring 외부 검증 데이터 준비 및 캐시

- 사용자 요청으로 `analysis/07_RingData/`와 `result/07_RingData/`를 만들었다. 실행 진입점은 `render_07_RingData.R`, 계산 함수는 `07_RingData.R`, 보고서는 `07_RingData.Rmd`다. 이번 요청에서 phyloseq·계산 캐시 저장이 명시적으로 승인됐다.
- 서버 DADA2 feature-table.qza 및 GG2 taxonomy에서 시작해 기존 01 import/metadata와 02 taxonomy 정리 규칙을 재사용한다. FASTQ/DADA2 재수행은 아니다. Ring 92시료(83 biological/54명 + blank 9), Hsu 43시료/29명을 별도 유지한다. ASV 병합, ML 학습·예측, rarefaction 또는 외부 코호트 기반 feature selection은 하지 않는다.
- Hsu 33 HSL/10 HC 판정을 적용하고 원래 HSU 및 연구 수준 근거를 저장한다. 기존 timepoint 원문을 유지하되 `timepoint_source=alias_derived_unverified`, alias 및 unprefixed/F/T 구분을 추가했다. Hsu NC alias는 HC이며 음성대조군이 아니다. NC·DNA 농도가 없어 decontam은 평가 불가다.
- Ring은 ASV 수준 prevalence, threshold 0.1–0.9 sweep이다. 기존 03의 0.5를 새 07 최종값으로 승계하지 않는다. selected_threshold는 모두 NA이며 사용자 선택을 기다린다. 계산에서 mock·0-read를 제외하되 후보 객체에는 전체 시료를 보존한다. 전체 read ≥1,000은 참고 열이며 genus-assigned eligibility 확정 필터가 아니다.
- imported ASV 2개, preprocessed ASV/Genus/Species 6개, Ring 후보 ASV/Genus/Species 27개로 총 35개 phyloseq RDS를 저장했다. 연구별 preprocessing/sweep 캐시 4개에는 입력·코드·설정·패키지 버전 해시를 반영한다. Threshold 변경은 sweep만 새로 계산하고 report-only 변경은 계산 캐시를 유지한다. 이전 후보 파일은 보존하므로 현재 후보 목록은 해당 실행의 threshold_summary와 cache key로 확인한다.
- 전체 genus count·상대조성, sample provenance, taxonomy 제거 내역, ASV threshold flags, score/QC 표, 군별·핵심 genus read 유지율을 TSV로 저장했다. 조성·군별 유지율·핵심 genus 유지율 그림 PNG/PDF 및 HTML은 최신 04 Nanopore 팔레트다. 기존 01–06 코드와 결과는 변경하지 않았다.
- 검증 46개 통과: 새 import count·taxonomy가 기존 02와 일치하고 Ring 0.5 후보는 기존 03과 일치했다(재현성 확인일 뿐 threshold 선택 아님). 후보별 시료 및 집계 count 보존, 전체 genus 조성 합 1을 확인했다. 재실행에서 캐시 4개 모두 HIT였으며 최종 HTML에 분석 경고가 없다.
- Ring biological read 유지율은 t=0.1 97.9837%, t=0.5 86.2322%, t=0.9 41.4457%다. Ring은 swab 모델의 biopsy 전이 평가로 구분한다. 정확한 병변 부위 매핑 및 잔존 미분류 ASV marker 확인은 미해결이며 taxonomy filtering만으로 18S 완전 제거를 주장하지 않는다.

### 2026-11-30 — 07 Ring threshold 0.5 사용자 확정

- 사용자 후속 지시로 Ring의 최종 prevalence threshold를 0.5로 확정했다. 앞선 07의 미선택 상태를 대체한다. `finalize_07_RingData.R`가 계산 캐시와 별도로 최종 파일을 내보내며 Rmd/기존 render 진입점에서 자동 실행된다.
- `result/07_RingData/phyloseq/phy_Ring_2017_decontam_ASV.rds`, `_Genus.rds`, `_Species.rds`를 저장했다. 129 ASV 제거 후 3,380 ASV, 639 genus taxonomy 경로, 914 species taxonomy 경로이며 92시료(83 biological + 9 blank)와 2,445,250 reads를 보존한다.
- Hsu는 NC·DNA 농도 부재로 0.5를 적용하지 않는다. 같은 폴더의 `phy_Hsu_2022_no_decontam_ASV.rds`, `_Genus.rds`, `_Species.rds`에 43시료를 유지한다. `tables/final_phyloseq_manifest.tsv`에 최종 파일·방법·threshold·원본 후보·MD5를 기록했다. 기존 sweep 후보와 캐시를 보존했다.
- 보고서 및 inventory의 선택 상태를 갱신했다. 기존 46개 검증에 최종 파일 6개의 원본 동일성/목록 검증을 추가해 53개를 통과했다. 계산 캐시 4개는 모두 재사용했다. ML 외부평가는 실행하지 않았다.

### 2026-11-30 — 08 외부 검증 스크립트 작성 (모델 학습 미실행)

- 사용자 최종 지시: 08은 Hsu·Ring 모두 HSL vs HC만 평가한다. Ring HSN·blank를 포함하지 않는다. 외부 HS 전체 통합을 제안했던 이전 계획은 취소됐다. 이번 요청은 스크립트 먼저 작성하는 범위다.
- `analysis/08_external_validation/`에 engine R, plot/export R, Rmd, render 진입점을 작성했다. 기본 실행/`--check`는 읽기 전용 입력·recipe 점검이다. `--run`일 때만 모델 학습·캐시·그림·HTML 저장을 실행한다. 이번 턴에서는 `--check`와 R/Rmd parse, AUROC 방향·동점 검증만 실행했다. result/08_external_validation 및 새 모델/예측은 아직 생성하지 않았다.
- 기존 06 RDS 126개를 실제 확인한 결과 모두 대상자별 예측 tibble이며 forest 객체는 없다. 08은 Schneider·Naik·McCarthy 단독 모델 3개와 Pooled 1개를 새로 적합하는 코드다. 기존 SIAMCAT RF의 실제 ranger 엔진·500 trees·mtry sqrt(p)·permutation importance·1 thread 설정을 확인했다. 내부 fold 평균 대신 각 학습 자료 전체에 probability forest 1개를 적합한다. 모델 자체·학습 metadata·CLR recipe·seed·버전을 models RDS에 묶어 저장하고 재로딩 예측 동일성을 검사하도록 작성했다.
- 기존 학습 HSL/HC 및 Naik 추정 라벨을 계승한다. 각 모델의 학습 자료에서 양수인 genus만 CLR universe로 정의하고 count+0.5 CLR 후 연구별 prevalence ≥10% 및 total ≥10 교집합 변수로 학습한다. 기존 06의 Lam 유래 항목 포함 1,374-genus universe와 다름을 보고서에 명시한다. 외부자료로 변수/모델을 선택하지 않는다.
- 입력 점검: 학습 192시료/81명, Hsu 43시료/29명(HSL 33/19명, HC 10/10명), Ring 54시료/54명(HSL 30, HC 24). 07 manifest 해시와 Ring threshold 0.5, Hsu no-decontam을 확인한다. 모델별 CLR universe/선택 genus: Schneider 1060/274, Naik 220/54, McCarthy 754/134, Pooled 1316/47.
- 외부 주 결과는 대상자 평균 점수 AUROC 및 대상자 층화 bootstrap 2,000회 95% CI다. 시료 단위는 기술 AUROC만 보고하고 반복측정 무시 CI를 붙이지 않는다. Hsu unprefixed alias subset은 미확인 baseline으로 부르지 않는다. Hsu 이전 성능 열람 사실을 명시한다. Ring HSN 보조 평가도 이번 범위에서 제외했다.
- 그림 코드: A 4행(단독3/Pooled)×2열(Hsu/Ring) AUROC 행렬, B Hsu ROC, C Ring ROC. 단독은 얇은 회색 선 종류 구분, Pooled는 굵은 청록색. 기존 Nanopore 스타일을 사용하고 Pooled 행 강조, 공통 모델 범례, AUROC/CI/N을 표시한다. 개별/합본 PNG·PDF·native PPTX 출력 코드를 포함한다. 실제 학습·보고서 렌더·PPT 시각 검증은 후속 실행 때 수행해야 한다.

### 2026-11-30 — 08 외부 검증 코드 점검·수정 (Claude, 실행 안 함)

- Hsu 주 평가: **접두어 없는 HS + HC alias**(치료 전으로 보이는 시료)만 사용(사용자 결정). F.HS·T.HS를 포함한 전체 시점은 민감도 `hsu_all_timepoints`. alias 유도 구분이며 독립 확인된 baseline은 아니다. 코드에서 Hsu HC가 모두 `healthy_control_NC_alias`인지 확인한다.
- 민감도(모델 재적합 없음, 외부 입력만 변경): `external_prevalence_filter`(각 외부 데이터에서 prevalence < 10% 또는 total < 10 genus 제거 후 예측), `ring_no_bacteria_k`(Ring에서만 `Bacteria_k` 제거 후 예측). Ring `Bacteria_k`는 decontam 0.5 후 전체 read의 약 15%, 군별 중앙값 HSL 7.5%·HC 17.3%·HSN 29.8%(07 표 기준)로 군 간 차이가 있어 확인용으로 둔다.
- AUROC 히트맵 색은 06 포스터 그림과 같게 `#F2F8FA` → `#99CCDA` → `#006880`(0–1). 민감도 히트맵 `S08_sensitivity_AUROC`(6.4×4.2 in) 추가.
- 수정 파일: `analysis/08_external_validation/08_external_validation.R`, `plot_08_external_validation.R`, `08_external_validation.Rmd`. 08은 아직 실행 전.

### 2026-11-30 — 08 최초 실행 및 포스터 그림 완료

- 사용자가 직접 실행을 지시해 08의 네 RF 모델을 최초 적합했다. 외부 주 결과는 추가 genus prevalence/total 필터 미적용 `as_is`이며 Ring decontam 0.5는 유지한다. Hsu는 접두어 없는 HS 17명+HC 10명(27시료/27명), Ring은 HSL 30명+HC 24명(54시료/54명)이다. 치료 전후 시점은 확정하지 않는다.
- 첫 실행의 계산 완료 후 inclusion_audit 병합에서 phyloseq sample_data S4 형식 오류가 발생했다. `as.data.frame(sample_data(p))`를 `data.frame(sample_data(p), check.names=FALSE)`로 수정했다. 이후 모델 4개·예측 20개·평가 24개 캐시를 모두 재사용해 보고서와 그림을 완료했다. 스타일 수정에 따른 재렌더에서는 모델 재학습을 하지 않았다.
- 주 AUROC(Hsu/Ring): Schneider 0.911765/0.851389, Naik 0.964706/0.766667, McCarthy 0.952941/0.798611, Pooled 0.982353/0.819444. Pooled 95% CI는 Hsu [0.929412,1], Ring [0.691632,0.931944]. Ring에서는 Schneider 단독 AUROC가 더 높으므로 pooled 우월성을 주장하지 않는다.
- 민감도: Pooled Hsu 전체 alias는 1.000, 외부 genus 필터 Hsu 0.982353/Ring 0.815278, Ring Bacteria_k 제거 0.843056. 네 모델 모두 Bacteria_k가 선택 변수다. 외부 Ring에서만 이를 제거하는 것은 재학습이 아닌 입력 교란 민감도이며 전체 CLR 값도 변할 수 있다.
- 저장 결과는 `result/08_external_validation/`의 HTML/XLSX, tables 12종, models 4개, cache 및 figures 5종 PNG/PDF/PPTX다. 포스터 합본은 280×125 mm로 06의 Arial 11pt 기반, 축 0.28mm, AUROC 팔레트 #F1F8FA/#BDE1EA/#4EA6BE/#006880과 하단 제목 있는 범례를 사용한다. ROC Pooled 청록/단독 회색 구분을 유지하고 통계는 50% 흰색 배경이다. Hsu pre-tx 표시는 삭제하고 unprefixed HS + HC로 명확히 했다.
- 검증: 저장된 대상자 예측값으로 24개 AUROC를 독립적인 HSL–HC 쌍 비교로 확인했고 군별 N/고유 대상자가 모두 일치했다. train/test ID 중복 및 동일 aligned count profile 0, 모델 재로딩 예측 차이 0. PPT 5개 모두 bitmap/media 0이며 합본·민감도 PPT를 실제 PowerPoint에서 렌더링해 검토했다. HTML의 내장 그림 2개를 디코딩 확인했고 pre-tx 표시가 없다. 보고서의 유일한 warning은 ggplot2가 R 4.5.3에서 빌드됐다는 버전 안내(R 실행 4.5.2)이며 계산 경고/오류는 없다.

### 2026-11-30 — Figure 4 연구별 ROC 선 구분 강화

- 사용자 요청으로 얇은 회색 ROC를 기존 연구 색으로 변경했다: Schneider #007CAA 긴 파선(82), Naik #9FD6E5 점선(13), McCarthy #494999 일점쇄선(4313). Pooled는 #007CAA 굵은 실선을 유지한다. 단독 선 두께 0.65mm(Naik 0.8mm), pooled 0.85mm로 조정하고 범례 선 견본 폭을 14mm로 늘렸다.
- `render_08_external_validation.R --plots`를 추가해 저장된 TSV만 읽어 그림/HTML을 갱신한다. 모델 적합·예측·bootstrap 함수는 호출하지 않는다. 개별 ROC 및 합본 PNG/PDF/native PPTX와 배포 HTML을 갱신했다.
- performance.tsv와 subject_predictions.tsv SHA256이 변경 전과 동일함을 확인했고 합본을 실제 PowerPoint로 렌더링해 선 구분·범례를 확인했다. 앞서 작성한 Figure 4 영문 legend의 'single-study models in grey'는 연구별 색/선 종류 표시 설명으로 대체해야 한다.

### 2026-12-01 — Ring alpha·taxa 포스터 그림 추가

- 사용자 요청: v4 포스터 크기·색을 참고해 Ring을 alpha·taxa에 추가하고 편집형 그림을 별도로 출력한다. 원본 포스터 직접 편집 금지. 원본은 읽기만 했으며 beta·05/06/08은 변경하지 않았다.
- Ring 입력은 사용자 선택에 따라 07 decontam prevalence 0.5 ASV 최종 객체다. Alpha depth 6,000 reads, seed 42, 비복원 rarefaction을 승인했다. NC 9개 제외, biopsy 83시료/54명(HC 24, HSN 29, HSL 30시료)을 모두 유지한다. 대상자×군 안에서 alpha 및 상대조성을 평균한다.
- 기존 5개 swab 연구는 04 저장값(오염 제거 전 입력)을 재사용했다. Ring만 오염 제거 후이고 연구별 depth도 다르다는 점을 README/inclusion_depth.tsv에 기록한다. 추가 genus prevalence 필터 없이 기존 12개 표시 항목+Other와 전체 genus 분모를 유지한다.
- 코드: analysis/Rscript/04_alpha_taxa_ring_poster_20261201.R. 기존 04 alpha plot/composition-data 코드를 재사용하며 v4의 Pretendard, Nanopore 팔레트, 교대 회색 행 배경을 따른다. HC/HSN/HSL의 세로 위치를 alpha·taxa에서 맞추고 마지막 Ring 행은 (biopsy)와 점선으로 구분한다.
- 결과: result/04_basic_analysis/with_ring_poster_20261201/에 합본 420×180 mm, alpha 160×180 mm, taxa 260×180 mm PPTX/PNG/PDF, 값 XLSX/TSV와 설명을 저장했다.
- 검증: 기존 alpha 값 동일, 기존 5연구 genus 평균 독립 계산 최대 차이 1.11e-16, 조성 합 1, depth 미달 0. PPT native shape 합본 494/alpha 222/taxa 273개, 그림·bitmap 0개, Pretendard 글꼴. 세 파일을 실제 PowerPoint에서 렌더링해 잘림·겹침 없이 확인했다.

### 2026-12-01 — Taxa 상단 Pooled swab 추가

- 사용자 요청으로 연구별 taxa 위에 Pooled swab의 HC·HSN·HSL 막대 3개를 추가했다. Schneider·Naik·Lam·McCarthy·Hsu의 기존 swab만 포함하며 Ring biopsy는 통합에서 제외한다. 원본 포스터는 수정하지 않았다.
- 동일 대상자×군 안에서 먼저 평균하고 모든 swab 대상자에 동일 가중치를 주는 기술 통합이다. 기존 연구×군 평균에 해당 연구×군 대상자 수를 곱해 합친 후 전체 군 대상자 수로 나누며 미검출 genus의 구조적 0도 분모에 포함한다. 연구를 같은 가중치로 평균한 값이나 study 보정 추정값이 아니다.
- 319시료/127고유 대상자, 군별 HC 51명(112시료), HSN 27명(46시료, 4연구), HSL 76명(161시료). HSL·HSN 사이에 같은 대상자가 중복되므로 군별 N을 합산하지 않는다. 기존 오염 제거 전 swab 입력·Naik 추정 라벨·색상·개별 연구값은 유지한다.
- 코드 analysis/Rscript/04_taxa_pooled_swab_poster_20261201.R은 저장된 표와 기존 plotting/export 정의만 재사용한다. Rarefaction·오염 제거·모델 학습은 재실행하지 않고 pooled alpha도 만들지 않는다.
- 결과 result/04_basic_analysis/pooled_swab_poster_20261201/: 합본 420×220 mm, taxa 260×220 mm, pooled 단독 145×48 mm의 PPTX/PNG/PDF와 XLSX/TSV. PPT native shape 540/318/46개, bitmap 0. 실제 PowerPoint 렌더 확인. 원본 sample-level 조성으로 독립 계산한 pooled 평균 최대 차이 8.33e-17, 군별 합 1 확인.


### 2026-12-01 — 05 one-stage에서 Lam 제외 및 Figure 2 별표 정정

- 사용자 지시로 05 one-stage까지 Schneider·Naik·McCarthy 3개 연구로 통일했다. 기존 Figure 2는 점/마름모/heatmap은 3연구였지만 별표/유의성 색은 Lam 포함 4연구 one-stage에서 가져온 불일치가 있었다.
- Lam 제외 사유는 Sphingomonas 우세 및 피부 상재균 부족에 따른 오염 의심이다. Hsu는 치료 전후 시료를 구분할 메타데이터 부족으로 05에서 제외한다. Hsu의 HS 병변 판정 자체를 취소하지 않으며, 08 외부 검증 사용과 구분한다.
- analysis/05_meta_analysis.Rmd의 studies_keep와 studies_forest를 동일 3연구로 변경하고 species/genus, one-stage/two-stage/LOSO를 재실행했다. 기존 필터·부위 보정·Naik 추정 라벨·decontam 0.5·CLR pseudocount는 유지한다. CLR taxon universe는 Lam 제외 입력에서 다시 만든다.
- 결과는 result/05_meta_analysis/three_study_20261201/에 분리 저장했다. 기존 05 historical workbook/merged RDS와 06/08 입력·모델·결과는 보존했다. 05 최신 결과를 사용할 때 이 날짜 폴더를 기준으로 한다.
- 192시료/81명, HC 95/HSL 97시료. Genus 검정 47개 전체에 BH 보정, 28개 q<0.05. 포스터는 기존 20개 genus를 유지하며 새 결과의 효과·CI·I2·별표·색으로 갱신했다(새 one-stage 순위 top20을 다시 고른 것이 아님).
- analysis/Rscript/05_genus_nanopore_editable_20261130.R은 새 결과를 읽는다. PPT 366×196mm 및 기존 팔레트/폰트 유지, 연구별 기호 1.3→1.9로 확대. 별표 변경은 Staphylococcus 없음→*, Streptococcus **→*, Ezakiella ***→**.
- 별도 편집형 PPT/PNG/PDF, HTML/XLSX, 표시값·별표 비교 TSV와 README/validation.json 저장. 47개 genus 독립 재적합 효과/q 최대 차이 1e-7 미만, convergence warning/특이 적합 없음. PPT native shape 4,641개/bitmap 0, 원본과 slide 크기 동일, 실제 PowerPoint 렌더 확인. 원본 포스터는 수정하지 않았다.


### 2026-12-01 — 개별 연구 q값 색상 및 사용자 편집 PPT 보존

- 사용자 첨부 Downloads/05_genus_HSL_vs_HC_three_study_editable_20261201.pptx를 기준으로 개별 연구 점/CI만 색 변경했다. 원본을 덮어쓰지 않았다. 연구별 47개 genus p값을 기존 모형에서 산출하고 연구별 BH q<0.05이면 방향색, 나머지는 A6A6A6 회색이다.
- analysis/Rscript/05_individual_study_colors_20261201.R 및 result/05_meta_analysis/three_study_20261201/individual_study_colors_20261201/에 연구별141검정/표시60검정 TSV와 참조그림, 최종 native PPT/PNG, 검증 JSON/README 저장. 표시20개 기준 유의개수 Schneider12/Naik0/McCarthy10. 특이적합7개는 TSV에 표기, 기존모형을 임의 변경하지 않았다.
- 원래 벡터/색상참조의 개별 shape 위치를 완전히 대조한 뒤 첨부 PPT에서 stable shape name으로 대응했다. 52개 도형의 색만 변경; 역변환 시 slide XML이 원본과 동일하다. 사용자 편집 글꼴·배경·범례·축·마름모·별표 모두 보존. PowerPoint PNG 4323×2315 렌더 검토.
- 첨부본 Ezakiella/Paracoccus 별표는 수정 통계표의 **/***와 차이가 있으나 이번 개별 색 변경에서는 원문 유지하고 안내한다.

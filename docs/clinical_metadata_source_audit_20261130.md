# 05–06 임상 메타데이터 공개자료 점검 (2026-11-30)

범위: 최종 분석 5개 연구의 논문·보충자료·공개 BioSample과 `result/02_preprocessing/phyloseq/`의 true 시료 `subject_id`를 대조했다. 원래 RDS는 수정하지 않았다. 연구별 나이·성별 열이 현재 비어 있으므로, 아래의 대상자별 값은 **후보 자료**이며 분석 투입 전 원본과 ID 대응을 다시 확인한다.

| 연구 | 현재 true 대상자 | 대상자별로 찾은 값 | 현재 `subject_id` 연결 | 05–06에서의 상태 |
|:--|--:|:--|:--|:--|
| Schneider 2020 | 21 | 나이·성별·Hurley, 추가 생활/약물 정보 | 보충 Table S1의 Normal 1–10 ↔ N001–N010, HS 1–11 ↔ HS001–HS011 | 21명 전원 age/sex 후보 확보; BMI 없음 |
| Naik 2020 | 17 | 나이·성별·Hurley(HS 12명, HC 5명) | 보충 Table 1의 HS1–HS12와 로컬 HS0003–HS0014 사이 대조표 없음. HV1–HV5 ↔ HV0001–HV0005는 가능성이 높지만 추가 확인 필요 | HS 값은 합치지 않음; BMI 없음 |
| Lam 2021 | 13 | 나이·성별·BMI·흡연·Hurley(HS 6명, HC 7명) | 학위논문 보충 Table S1의 피부 swab 표시 ID가 로컬 13개 `subject_id`와 일치 | 13명 전원 후보 확보. 06 ML에서는 사용자 결정에 따라 Lam 제외 |
| McCarthy 2022 | 47 | 논문/학위논문에는 군별 요약과 sample별 Qubit; 개별 age/sex/BMI는 찾지 못함 | 개별 임상값 대응 불가 | 임상 변수 모델에 사용 불가 |
| Hsu 2022 | 29 | 보충 Table S1에 HS 19명의 Hurley·HS-PGA·치료 반응; 본문 Table 1에 age/sex/BMI/흡연의 군별 요약 | HS01–HS14, HS17, HS19–HS22가 로컬 HS ID와 일치. 10 HC는 개별 임상값 없음 | age/sex/BMI는 합치지 않음 |

## 바로 사용할 수 있는 후보표

`docs/clinical_metadata_candidates_20261130.tsv`에 Schneider 21명과 Lam 13명의 **대상자 단위** age/sex를 적었다. Lam의 BMI·흡연 및 두 연구의 HS Hurley도 포함했다. Schneider의 흡연, 약물, 인종 등은 이 표에 옮기지 않았다. 빈칸은 원자료에서 없거나 아직 추출하지 않은 값이며, 0이나 `No`가 아니다. 이 TSV는 원래 phyloseq 메타데이터에 아직 병합하지 않았다.

## 확인 근거와 주의점

- [Schneider 논문 보충 PDF, Table S1](https://www.jidonline.org/cms/10.1016/j.jid.2019.06.151/attachment/235fde6a-a63f-4482-88b8-2e4530420201/mmc1.pdf): Normal 10명/HS 11명의 age·sex를 개별 수록. NCBI [대표 BioSample SAMN12096963](https://www.ncbi.nlm.nih.gov/biosample/SAMN12096963)에는 `HS010` 같은 isolate ID와 채취 정보가 있으나 age/sex는 보이지 않았다.
- [Naik 논문 보충 PDF, Supplemental Table 1](https://pmc.ncbi.nlm.nih.gov/articles/instance/7075718/bin/NIHMS1542868-supplement-1.pdf): HS1–HS12 및 HV1–HV5의 age/sex/Hurley. 로컬 HS ID가 HS0003에서 시작하므로 번호에 단순히 2를 더해 매칭하는 것은 근거가 없다. NCBI [대표 BioSample SAMN12906313](https://www.ncbi.nlm.nih.gov/biosample/SAMN12906313)에도 age/sex는 보이지 않았다.
- [Lam 학위논문, Supplementary Table S1](https://repub.eur.nl/pub/135701/thesis-SY-Lam.pdf): 피부 swab 13명의 나이·성별·BMI·흡연·Hurley. [BioSample SAMN17138705](https://www.ncbi.nlm.nih.gov/biosample/SAMN17138705)의 H9 나이 27세·여성이 논문과 일치한다.
- [McCarthy 원논문](https://www.jidonline.org/article/S0022-202X(21)01657-2/fulltext), [저자 학위논문](https://cora.ucc.ie/server/api/core/bitstreams/56437f2a-d3a2-4372-887e-3f10641b0411/content): age·gender·BMI 등은 수집했지만 검토한 공개 표는 군별 요약이다. [대표 ENA BioSample SAMEA8426275](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA8426275?includeLinks=false)에도 임상값이 없다.
- [Hsu 원논문](https://www.jidonline.org/article/S0022-202X(21)02090-X/fulltext): Table 1은 군별 요약이고 Supplementary Table S1은 개별 HS 중증도·치료 정보. [BioProject PRJNA724864](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA724864)의 [대표 BioSample SAMN18863702](https://www.ncbi.nlm.nih.gov/biosample/SAMN18863702)에는 `F.HS14` ID가 있으나 age/sex는 보이지 않았다.

### SRA RunInfo·전체 BioSample 원본 추가 확인 (2026-11-30)

`data/metadata/`에 연구별 NCBI SRA `SraRunInfo.csv`와 BioProject에 연결된 **전체 BioSample XML**을 저장했다. Naik의 SRA 전체 experiment XML(`PRJNA543491_Naik_2020_SraExperimentPackage.xml`)도 저장했다. 이는 논문에서 재작성한 요약표가 아니라 NCBI에서 내려받은 원본이다.

| 연구 | RunInfo 행 | BioSample XML 레코드 | 전체 BioSample 임상 속성 |
|:--|--:|--:|:--|
| Schneider | 133 | 133 | age/sex 없음; `isolate`와 채취 정보 있음 |
| Naik | 83 | 83 | age/sex 없음; `isolate`·`dermatology_disord` 등 있음. HS1–HS12 대응표 없음 |
| Lam | 53 | 53 | `age`, `gender`, `subject_length`, `subject_weight`, `hs_hurley_stage`가 각 레코드에 있음. 피부 시료는 16개/13명 |
| McCarthy | 263 | 263 | age/sex/BMI 없음; 제출자 ID와 환경 속성 있음 |
| Hsu | 43 | 43 | age/sex/BMI 없음; `host_subject_id` 있음 |

5개 `SraRunInfo.csv`의 `Sex`·`Subject_ID` 열은 모두 비어 있다. 특히 **Lam의 BioSample에는 나이·성별이 있는데 RunInfo에는 없다**. 따라서 RunInfo의 빈 열만으로 BioSample까지 값이 없다고 판단해서는 안 된다. 위 XML의 전체 레코드에서 직접 속성 이름을 집계했다. 논문의 군 평균이나 범위에서 개별 값을 역산하지 않는다. Naik HS ID 대응, McCarthy·Hsu의 개별 임상값은 원저자 데이터나 추가 공개 crosswalk가 필요하다.

### Naik 조성 그림으로 ID 대응 시도 (2026-11-30)

[원논문 Fig. 1a](https://pmc.ncbi.nlm.nih.gov/articles/PMC7075718/figure/F1/)는 부위(Ic/Gc/Ax/Im) × 상태(HV/HS unaffected/HS affected)별 **시료 조성 막대**이지만, 막대에 대상자 ID가 없다. [보충 Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7075718/)은 Hurley 단계별 조성 점을 보이지만 점에도 ID가 없다. 공개 SRA/현재 메타데이터의 HS는 모두 HSU이며, 논문 그림의 affected/unaffected 구분과 연결되지 않는다. 따라서 막대의 유사성만으로 HS1–HS12를 로컬 HS0003–HS0014에 일대일 대응시킬 수 없다.

`result/05_meta_analysis/genus_merged_decontam.rds`의 Naik 시료별 genus 상대조성을 군별로 단순 평균하면 HC 20시료에서 Corynebacterium 46.7%, Staphylococcus 25.9%, Cutibacterium 3.8%, HS 48시료에서 각각 42.9%, 18.6%, 0.46%였다. HS 쪽에는 Porphyromonas_A 4.7%, Finegoldia 4.4%, Peptoniphilus_A 3.8%, Prevotella 2.7%가 나타나 **논문이 기술한 방향**과 대체로 맞는다. 이 값은 우리 decontam·DADA2·GG2 결과의 전체 시료 평균이며, 논문의 mothur·rarefaction 및 부위별 결과와 직접적인 수치 재현 비교는 아니다. 조성의 군 수준 일치는 개별 ID 대조의 근거가 되지 않는다. Naik의 개별 age/sex/Hurley는 crosswalk 확보 전까지 후보 TSV와 05/06 입력에 병합하지 않는다.

2026-11-30 추가: 사용자의 요청에 따라 Fig. 1a의 **개별 막대 68개**를 JPEG 색상으로 수치화했다(4부위 × 17명). Corynebacterium, Cutibacterium, Staphylococcus, Anaerococcus, Finegoldia, Peptoniphilus, Prevotella, Porphyromonas의 비율을 우리 05 genus 상대조성과 비교하고, 부위·군 안에서 1:1 최소 총 L1 거리로 배정했다. 결과는 `data/metadata/naik_figure_bar_matches_20261130.tsv`에 저장했다. 68개 중 60개는 각 막대의 독립적인 최근접 시료와 1:1 배정이 일치했고 거리 중앙값은 0.133이다. 특히 Ax의 고유 조성 막대들이 잘 맞는다. 네 부위에서 서로 일관된 **로컬 HS 시료 표시 순서**는 `HS0008, HS0004, HS0011, HS0007, HS0012, HS0010, HS0014, HS0009, HS0006, HS0003, HS0013, HS0005`로 복원된다(그림의 U/A 그룹 안 순서가 이 전체 순서의 부분순서).

이 배정은 **논문 그림의 막대 ↔ 로컬 시퀀싱 시료**에 대한 후보이며, 막대에는 논문의 임상 ID `HS1`–`HS12`가 붙어 있지 않다. 그림의 HV 표시 순서도 로컬 ID의 숫자 순서(`HV0001, HV0003, HV0004, HV0005, HV0002`)가 아니므로, 그림 순서를 임상표의 HS 번호로 간주할 수 없다. 그림의 U/A 상태 역시 조성 추정값이므로 Naik의 기존 HSU 메타데이터를 바꾸지 않는다. 후보 막대 매칭에서 나이·성별·Hurley로 이어지는 검증 가능한 연결은 여전히 없다.

2026-11-30 추가: 이 68개 막대 대응을 시료별로 보기 쉽도록 `data/metadata/naik_figure_status_candidates_20261130.tsv`에 `predicted_group`으로 정리했다(HC 20, HSL 27, HSN 21). 모든 행의 `validation_status`는 `unverified_candidate`다. 이는 그림 상태를 조성 유사성으로 시퀀싱 시료에 옮긴 **탐색용 추정치**이며 원본 Naik HSU를 대체하지 않는다. 또한 이 표에는 보충 Table 1의 개별 임상 ID 연결이 없으므로 age/sex/Hurley를 붙일 수 없다.

### McCarthy ENA 원본 직접 확인 (2026-11-30)

[ENA 프로젝트 PRJEB43835](https://www.ebi.ac.uk/ena/browser/api/xml/PRJEB43835)와 [ENA sample SAMEA8426447의 전체 XML](https://www.ebi.ac.uk/ena/browser/api/xml/SAMEA8426447)을 직접 열었다. 내려받은 원본은 `data/metadata/PRJEB43835_McCarthy_2022_ENA_SAMPLE_SAMEA8426447.xml`에 저장했다. 대표 sample의 ENA `SAMPLE_ATTRIBUTES`는 환경·채취·시퀀싱 정보 위주이며 age/sex/BMI가 없다. 별도로 저장한 `data/metadata/PRJEB43835_McCarthy_2022_BioSample.xml`은 NCBI BioSample에서 내려받은 이 프로젝트의 263개 전체 레코드로, 그쪽에도 age/sex/BMI 속성이 없다. **ENA 원본 전체 263개 sample XML을 별도 일괄 다운로드해 대조한 것은 아직 아니다.** ENA의 표 검색은 색인된 열만 표시하므로 전체 XML 확인 범위와 구별한다.

## 06에 미치는 영향

Lam을 06에서 제외하면 현재 확실하게 연결된 age/sex는 Schneider 21명뿐이다. 따라서 연구 간 검증(CSV/LOSO)의 `임상 변수만` 및 `임상+미생물` 모델을 지금 자료만으로 실행할 수 없다. 06의 미생물 단독 분석과 분리하여, 임상 모델은 연구 간 age/sex 확보 여부를 다시 평가해야 한다.

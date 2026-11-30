# 05 분석 전 채취 부위 대조 (2026-11-30)

기준: `result/02_preprocessing/phyloseq/phy_<study>_filtered.rds`의 `sample_data`를 읽어 true 시료를 셌다. Schneider는 Swab만 포함했다. 수치는 read depth 및 HS vs HC 비교 필터 적용 전이다. 원문이 제시한 채취 부위는 시료별 메타데이터를 대체하지 않는다.

| 연구 | 원문 채취 부위 | 원본 `body_site` → `body_site_harmonized` (시료 수) | 확인 사항 |
|:--|:--|:--|:--|
| [Schneider 2020](https://doi.org/10.1016/j.jid.2019.06.151) ([연구자 후속 설명](https://doi.org/10.1111/exd.14398)) | Axilla, Groin; Swab 및 Glue | Axilla → Axilla (32), Groin → Groin (32), Swab 64개 | 부위 일치. Glue 64개는 05의 Swab 분석에서 제외 |
| [Naik 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7075718/) | Axilla, gluteal crease, inguinal crease, inframammary fold | Axilla → Axilla (17), Gluteal-crease → Gluteal (17), Inguinal-crease → Groin (17), Inframammary → Inframammary (17) | 해부학적 부위는 일치. HS 병변 여부는 공개 시료 메타데이터에 없어 HSU |
| [Lam 2021](https://pure.eur.nl/ws/files/60351845/HS_microbiome_to_the_Editor_Manuscript.pdf) | Axillary skin | Axilla → Axilla (16) | 일치 |
| [McCarthy 2022](https://doi.org/10.1016/j.jid.2021.05.036) ([저자 방법](https://cora.ucc.ie/server/api/core/bitstreams/56437f2a-d3a2-4372-887e-3f10641b0411/content)) | Axilla, inframammary, inguinal, perineal/nates; nasal swab 별도 | Axilla → Axilla (30), Back → Back (24), Groin → Groin (34), Inframammary → Inframammary (15), Not-recovered → Not-recovered (27) | `Back`은 저자 방법의 채취 부위 목록에 없다. Perineal/nates의 시료별 대응도 확인되지 않았다. 임의로 다시 매핑하지 않는다 |
| [관련 Hsu 학회 초록](https://research.wright.edu/ws/portalfiles/portal/39894523/2021-AbstractsIndicesFINAL.pdf) | HS 병변; HC의 Axilla 또는 Buttocks | NR → NR (43) | HC 10·HSU 33 모두 해부학적 부위 불명. 초록과 BioProject의 시료별 연결이 확인되지 않아 원문 부위를 임의 배정하지 않는다 |

## 군별 확인과 05에 미치는 영향

- Schneider Swab 64개: Axilla HC 10·HSL 11·HSN 11, Groin HC 10·HSL 11·HSN 11. HSL vs HC의 1차 비교는 42개다.
- Naik 68개: 네 부위마다 HC 5·HSU 12.
- Lam 16개: Axilla HC 7·HSL 6·HSN 3.
- McCarthy 130개: Axilla HC 6·HSL 24, Back HC 19·HSL 5, Groin HC 17·HSL 17, Inframammary HC 13·HSL 2, Not-recovered HSL 25·HSN 2. 마지막 27개는 공통 부위 규칙상 HS vs HC 주 분석에서 빠진다. `body_site_code`에는 L1·RM·LM·SP·RAB·LSP·AB·Not-specified가 섞여 있으나, 검증된 해부학적 매핑 없이 재코딩하지 않는다.
- Hsu 43개: HC 10·HSU 33, 전부 NR. 공개 시료 메타데이터에는 HS baseline 17, 후속 시점 16, HC baseline_control 10으로 기록돼 있다. 현재 객체의 HS 대상자는 19명, HC는 10명이다. 관련 학회 초록은 HS 13명·HC 10명과 치료 후 HS 6명으로 보고해 대상자 수가 다르다. 두 자료의 시료별 연결은 검증되지 않았다. 현재 `analysis/05_meta_analysis.Rmd`의 `sampling_method == "Swab"` 필터는 `skin swab`이라고 적힌 Hsu 시료를 모두 제외한다. 05를 실행하기 전에 필터 표현과 시점 기준을 검토해야 한다.

## 통일 규칙

| 원본 표현 | 통일 값 | 근거 |
|:--|:--|:--|
| Axilla | Axilla | 동일 부위 |
| Groin, Inguinal-crease | Groin | 서혜부 표현 통일 |
| Gluteal-crease | Gluteal | 둔열 표현 통일 |
| Inframammary | Inframammary | 동일 부위 |
| Back | Back | 원본 유지; McCarthy 원문 목록과의 차이는 미해결 |
| Not-recovered, NR | 원본 그대로 | 부위 미확인이므로 추정하지 않음 |

출처 확인 범위: Schneider는 논문 DOI와 연구진의 후속 설명, Naik·Lam은 논문 본문/저자 원고, McCarthy는 논문 DOI 및 저자 학위논문의 해당 연구 방법 절, Hsu는 관련 학회 초록이다. Hsu의 시료별 부위 대응은 초록에 없다.

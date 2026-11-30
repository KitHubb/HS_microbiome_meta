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
- Hsu 43개: HC 10·원래 HSU 33, 전부 부위 NR. **시점 출처 정정(2026-11-30):** `baseline` 17, `followup_F_unknown` 9, `followup_T_unknown` 7, `baseline_control` 10은 공개 BioSample의 명시적 시점 항목이 아니다. `02_Meta_papers/metadata_enriched/build_harmonized_sample_metadata.py`의 `hsu_rows()`가 SRA SampleName의 접두사 없는 HS / F.HS / T.HS / NC를 각각 위 값으로 변환했다. 공개 BioSample XML에는 host_subject_id와 연도 수준 collection_date가 있지만 baseline·치료 전후를 명시한 속성은 없다. 따라서 접두사 없는 HS 17개를 검증된 치료 전 시료라고 부르지 않는다. 정규화한 ID로 HS 19명·HC 10명으로 집계했으며 F/T의 정확한 의미와 대상자 연결은 추가 확인이 필요하다. 관련 학회 초록의 HS 13명·HC 10명 및 치료 후 HS 6명과 현재 자료의 시료별 연결은 검증되지 않았다. 이 문서 작성 당시의 Swab 문자열 문제는 현재 05의 대소문자 무시 swab 검색으로 수정됐으며, 현재 Hsu 제외는 명시적인 연구 선택에 따른다. 이후 사용자 결정으로 04 및 06 외부 평가에서는 HS 33개에 HSL 판정을 적용했다.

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

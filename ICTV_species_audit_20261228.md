# Betaflexiviridae ICTV 종 중복 감사 (2026-12-28)

## 판정

교수님 지적이 맞습니다. 중복 종이 있었습니다. GenBank organism label 409개를 그대로 세면 같은 ICTV 종이 여러 이름으로 쪼개집니다. 원고 v11은 이를 "organism label, MSL 미검증"으로 명시해 거짓 종수는 피했지만, 종 순위는 틀어졌습니다. ICTV MSL41로 대조해 v12에서 종 단위로 수정했습니다.

## 방법

- 기준: ICTV Master Species List 41 v1 (2025 release, 2026-03-20, DOI 10.5281/zenodo.19154110)의 *Betaflexiviridae* 159종과 대응 Virus Metadata Resource.
- 배정 규칙은 세 가지뿐이며 fuzzy matching과 legacy map은 쓰지 않았습니다.
  1. organism label이 MSL41 종명과 정확히 일치
  2. NCBI taxonomy terminal이 MSL41 종명과 정확히 일치
  3. 위 둘이 없을 때 organism label이 VMR virus name과 정확히 일치하고 한 종에만 대응
- 어느 규칙에도 안 맞으면 미배정으로 남겼고 임의 병합하지 않았습니다.
- 서열 동일성 검사는 하지 않았습니다. 따라서 배정은 분류 라벨 근거이며, 잘못 기탁된 기록은 잘못 배정될 수 있습니다. 원고 제한점에 명시했습니다.

## 결과

| 항목 | 값 |
|---|---:|
| 포함 기록 | 16,302 |
| organism label | 409 |
| MSL41 배정 기록 | 15,659 (96.06%) |
| 배정된 ICTV 종 | 159 (MSL41의 과 전체 종) |
| 미배정 기록 | 643 (3.94%) |
| 미배정 label | 215 |
| 복수 organism label을 가진 종 | 25종, 10,113기록 |
| 두 종으로 쪼개진 organism label | 0 |
| 배정 기록의 속 불일치 | 0 |

배정 근거: NCBI taxonomy terminal 일치 12,528건, organism label 자체가 종명 3,128건, VMR virus name 일치 3건.

주목할 점은 binomial organism label 3,128건 전부 MSL41 종명이었고, 그 기록들의 taxonomy terminal은 속까지만 적혀 있었다는 것입니다. 반대로 established virus name 기록은 taxonomy terminal에 종명이 있었습니다. 두 필드를 함께 봐야 종이 합쳐집니다.

## 순위 변화 (상위 5)

| 종 (MSL41) | 종 기록 | label 수 | v11 label 순위와의 차이 |
|---|---:|---:|---|
| *Foveavirus rupestris* | 2,313 | 8 | 2,298 → 2,313 |
| *Trichovirus pinovitis* | 1,587 | 2 | 1,585 → 1,587 |
| *Capillovirus mali* | 1,221 | 4 | 916 (5위) → 1,221 (3위) |
| *Trichovirus mali* | 1,116 | 1 | 동일 |
| *Foveavirus mali* | 1,021 | 2 | 1,020 → 1,021 |

*Capillovirus mali* 내역: *Capillovirus mali* 916 + citrus tatter leaf virus 303 + apple stem grooving virus 1 + pear black necrotic leaf spot virus 1.
*Foveavirus rupestris* 내역: grapevine rupestris stem pitting-associated virus 2,298 + 번호 붙은 변형 label 10 + *Foveavirus rupestris* 4 + grapevine Rupestris stem pitting virus 1.

한국 표본도 바뀝니다. 441건 중 422건이 36종에 배정됐고, *Capillovirus mali* 90 → 91건, *Robigovirus viridiavii*는 cherry green ring mottle virus 30건에 binomial label 2건이 합쳐져 32건입니다.

## 미배정 643건

215개 provisional label입니다. 큰 것은 Yam virus Y 87건, Cherry virus Turkey 60건, Grapevine Kizil Sapak virus 38건, Actinidia seed-borne latent like virus 21건, Iris domestica betaflexivirus 1 17건, Asian prunus virus 3 15건입니다. 속별로는 unclassified/other 303건이 가장 많고, named genus 안에도 *Carlavirus* 120건, *Robigovirus* 64건 등이 있습니다. 이 기록들은 새 종 후보일 수도, 기존 종의 오기탁일 수도 있어 서열 비교 없이는 병합하면 안 됩니다.

특이 사례: Sint-Jan onion latent virus 2건의 taxonomy terminal은 *Carlavirus cornutum*인데 MSL41에 없는 종명이라 미배정으로 남겼습니다.

## 원고 v12 반영

- Abstract, Introduction, Results, Discussion, Methods, 결론에 MSL41 배정 수치 반영. "not MSL verified" 문구 제거, MSL AUTHOR QUERY 해소 (남은 AUTHOR QUERY 4건).
- Table 2에 속별 ICTV 종수 열 추가. Table 3을 organism label 순위에서 ICTV 종 순위로 교체하고 label 수 표시.
- Figure 2C를 종 순위로, Figure 6A를 한국 종 순위로, Figure 6C를 상위 5종 누적 곡선으로 다시 그림. 그림 파일 `figures/Figure2_v12.png`, `figures/Figure6_v12.png`.
- 보충 표 S16 종별 집계, S17 label→종 매핑 409행, S18 복수 label 종 25종, S19 미배정 label 추가.
- 핵심 수치(16,581 → 16,302, complete-like 26.44%, 국가 불일치 11.28%, 한국 441건)는 변하지 않았습니다.
- 참고문헌 31편, 본문 인용 1–31 일치 재확인. Abstract 180단어.

## 파일

- 원고: `Betaflexiviridae_PRISMA_manuscript_v12_ScientificReports_20261228.docx` / `.pdf` (30쪽)
- 배정 포함 데이터: `data/betaflexiviridae_included_ictv_msl41_20261228.tsv.gz`
- 종 집계: `data/ictv_species_counts_msl41_20261228.tsv`
- label 매핑: `data/organism_label_to_ictv_msl41_20261228.tsv`
- 복수 label 종: `data/ictv_species_multiple_organism_labels_20261228.tsv`
- 미배정: `data/ictv_unassigned_organism_labels_20261228.tsv`
- 요약 JSON: `data/ictv_species_audit_summary_20261228.json`
- 스크립트: `scripts/05_ictv_species_audit.py` (MSL41/VMR xlsx를 ICTV에서 받아 실행)

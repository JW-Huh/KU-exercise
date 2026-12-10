# R 재현판 (R reproduction edition)

논문의 수치는 Python 파이프라인(`Analysis/06_scripts/python`)에서 나온 것입니다.
이 폴더는 같은 분석을 R로 다시 돌려 볼 수 있게 만든 재현용 판입니다. 단계마다 R 결과를 Python 결과와 자동으로 비교합니다.

## 실행 방법

1. R 4.2 이상과 RStudio를 설치합니다.
2. 단계별 실행 파일을 RStudio에서 열어 **Source**를 누르거나, 같은 이름의 `.cmd`를 더블클릭합니다.
   - `run_stage1.R`: Figure 1, Table 1
   - `run_stage2.R`: 1단계를 다시 돌린 뒤 Figure 2까지 (2분 안팎)
   - `run_stage3.R`: Figure 3과 Supplementary Fig. S1
   - `run_stage4.R`: Figure 4 (3분 안팎)
   - `run_stage5.R`: Figure 5 (3, 4단계 결과가 있어야 하고 glmnet 패키지를 씁니다)
3. 필요한 패키지(ggplot2, svglite, rmarkdown, knitr, glmnet)가 없으면 처음 한 번 CRAN에서 설치합니다.
4. 끝나면 `logs/stageN_check.txt`에서 Python 결과와의 일치 여부를 확인합니다. `[ OK ]`이면 일치, `[DIFF]`이면 아래에 차이가 난 열이 나옵니다.

## 폴더 구성

| 위치 | 내용 |
|---|---|
| `run_stage1.R`, `run_stage1.cmd` | 1단계 전체 실행 |
| `scripts/` | 번호 순서대로 실행되는 계산 스크립트 |
| `notebooks/` | Figure별 설명 노트북 (.Rmd, 결과를 불러와 설명과 그림을 보여줌) |
| `reference_python/` | 비교 기준이 되는 Python 결과 표 |
| `output/` | R이 만든 결과 표(.tsv)와 캐시(.rds). 실행하면 생김 |
| `panels/` | R이 만든 그림 패널(svg, png). 실행하면 생김 |
| `logs/` | 실행 로그와 비교 결과. 실행하면 생김 |

입력은 `Analysis/04_input`을 그대로 읽고, Python 결과(`Analysis/05_output`, `03_figure_panels`)는 건드리지 않습니다.

## 단계

| 단계 | 스크립트 | 노트북 | 논문 대응 | 상태 |
|---|---|---|---|---|
| 1 | `00_setup`, `01_import`, `02_clinical`, `02b_figure1_panels`, `90_compare_stage1` | `Figure1.Rmd` | Figure 1B–D, Table 1, 임상변수 forest | PC 실행 확인 (2026-11-30) |
| 2 | `03_diversity`, `04_rarefaction_curves`, `05_ternary`, `06_lefse`, `07_figure2_panels`, `91_compare_stage2` | `Figure2.Rmd` | Figure 2A–E | PC 실행 확인 (2026-11-30) |
| 3 | `08_taxa_da`, `09_sparcc_clusters`, `10_cochange`, `11_cluster_scores`, `12_figure3_panels`, `92_compare_stage3` | `Figure3.Rmd` | Figure 3A–C, Supplementary Fig. S1 | PC 실행 확인 (2026-11-30) |
| 4 | `13_screen`, `14_screen_permutation`, `15_carriers`, `16_kleb_copro`, `17_figure4_panels`, `93_compare_stage4` | `Figure4.Rmd` | Figure 4A–E | 작성 완료, PC 실행 확인 전 |
| 5 | `18_network_fit`, `19_network_edges`, `20_figure5_panels`, `94_compare_stage5` | `Figure5.Rmd` | Figure 5A–D | 작성 완료, PC 실행 확인 전 |
| 6 | 보충 그림과 표 | | Supplementary Fig. S2, 네트워크 재현성(반분), 군내 중심화 등 | 예정 |

## 1단계 스크립트가 하는 일

- `00_setup.R`: 경로 자동 탐색, 색과 테마, 통계 함수(ANCOVA 대비, paired Wilcoxon, Gower 거리, PCoA, PERMANOVA).
- `01_import.R`: 입력 6개 파일을 읽고 Family, Genus, Species, ASV 수준 표를 만듭니다. 최소 깊이(21,770 reads)로 비복원 rarefaction, CLR(zero는 multiplicative replacement), robust CLR. 임상변수는 전, 후, 변화량 행렬로 정리합니다.
- `02_clinical.R`: 78개 임상변수와 파생변수 4개에 대해 baseline 보정 ANCOVA(대비 4개), 군내 paired Wilcoxon, BH 보정. Table 1, 임상 trajectory(Gower PCoA와 PERMANOVA 9,999회), 사전 정의 composite index 7개.
- `02b_figure1_panels.R`: Figure 1B(체중), 1C(trajectory), 1D(radar), 보충 forest plot.
- `90_compare_stage1.R`: R 표와 Python 표를 행과 열 단위로 비교해 `logs/stage1_check.txt`에 기록합니다.

## 2단계 스크립트가 하는 일

- `03_diversity.R`: rarefied 표의 alpha diversity(4수준 × 4지수), 거리 3종(Bray–Curtis, Aitchison, robust Aitchison)과 PCoA, PERMANOVA(9,999회), 축별 이동, week 12 축별 ANCOVA. 논문에 쓰인 것은 genus 수준 robust Aitchison(Fig. 2B–C)이고 나머지는 민감도 분석입니다.
- `04_rarefaction_curves.R`: 깊이별 비복원 추출 5회 평균으로 rarefaction 곡선(Fig. 2A).
- `05_ternary.R`: week 12 종별 평균 상대풍부도의 세 군 비율(Fig. 2D)과 번호 붙는 종 목록.
- `06_lefse.R`: robust CLR 기반 LEfSe 방식 분석(Fig. 2E). Mann–Whitney 선별 후 Ledoit–Wolf shrinkage LDA.
- `07_figure2_panels.R`: Figure 2A–E 패널. 예전 Fig. 2F(trajectory)는 최종 그림에서 빠져 그리지 않습니다. 해당 통계는 `03_beta_permanova_all_designs`의 `P_deltaPos_ExC`, `R2_deltaPos_ExC` 열에 남아 있습니다.

## 3단계 스크립트가 하는 일

- `08_taxa_da.R`: 4개 수준의 모든 분류군에 대해 군내 paired 검정, ANCOVA 대비, BH 보정 (보충표 S4).
- `09_sparcc_clusters.R`: 흔한 종(출현율 50% 이상, 평균 0.1% 이상)의 SparCC 상관을 R로 구현하고, Ward 군집과 silhouette로 군집 수를 정합니다.
- `10_cochange.R`: 여성 내 12주 CLR 변화의 Spearman 상관(co-change)과 군집 라벨 순열검정 5,000회.
- `11_cluster_scores.R`: 문헌 기반 분류군 집합의 군집별 구성(Fig. 3B), 군집 점수와 검정(Fig. 3C).
- `12_figure3_panels.R`: Figure 3A–C와 Supplementary Fig. S1.
- `annotation/`: SCFA 생산균 목록과 문헌 기반 분류군 집합. 사람이 정리한 주석이라 입력 자료로 취급합니다.

## 4단계 스크립트가 하는 일

- `13_screen.R`: 운동군 28명에서 181 taxa × 39 임상변수 = 7,059쌍. 방향 일치도 C_w(부호 뒤집기 검정)와 변화량의 partial Spearman(Δρ; 나이, baseline BMI, arm 보정). 부호 뒤집기 *P*는 모든 부호 조합을 세는 정확검정도 함께 계산합니다.
- `14_screen_permutation.R`: 임상 변화를 같은 arm 안에서 섞어, 운동에 대한 공통 반응만으로 생기는 일치도(E0)와 그 이상인지에 대한 *P*를 구합니다.
- `15_carriers.R`: 두 시점 모두 미검출인 여성을 뺀 carriers-only Δρ와 그림에 실린 쌍의 목록.
- `16_kleb_copro.R`: *Klebsiella*, *Coprobacillus* baseline 보유 여부에 따른 인슐린 변화(Fig. 4E).
- `17_figure4_panels.R`: Fig. 4A, 4B, 4E와 쌍별 원점 화살표 그림(`panels/Fig4CD_origin/`).

## 5단계 스크립트가 하는 일

- `18_network_fit.R`: 75종 + 39 임상변수의 12주 변화에 SPIEC-EASI(MB 이웃 선택 + StARS)를 운동군과 대조군에 각각 적합합니다. lasso는 glmnet을 씁니다.
- `19_network_edges.R`: θ ≥ 0.47 엣지, 대조군에서의 유지 여부, 부호 있는 modularity 모듈, 핵심 30쌍의 군간 Fisher z 비교.
- `20_figure5_panels.R`: 네트워크, 대조군 inset, 이웃(hub) 패널. 노드 배치는 R에서 새로 계산한 것이라 논문 그림과 위치가 다릅니다.

## 논문 수치를 그대로 재현하기 위해 Python에서 가져오는 무작위 추출 다섯 가지

무작위 추출은 난수 발생기가 다르면 같은 seed로도 결과가 달라집니다. 그래서 논문에 쓰인 추출 결과 다섯 개를 `reference_python/`에 넣어 두고 기본값으로 읽습니다.

| 파일 | 내용 | 끄는 방법 |
|---|---|---|
| `_rarefied_asv_counts_seed123.tsv` | 21,770 reads로 rarefaction한 ASV 표 | 실행 전에 `USE_PYTHON_RAREFIED <- FALSE` |
| `_lefse_bootstrap_rows_seed1.tsv` | LEfSe LDA 단계의 부분표본 30개 | 실행 전에 `USE_PYTHON_DRAWS <- FALSE` |
| `16_corr_sparcc_Species.tsv` | SparCC 상관행렬 (Dirichlet 추출 20회의 중앙값) | 실행 전에 `USE_PYTHON_SPARCC <- FALSE` |
| `41_screen_pairs.tsv`의 `P_C` | 부호 뒤집기 Monte-Carlo *P* (99,999회) | 실행 전에 `USE_PYTHON_SCREEN_P <- FALSE` (정확검정 *P*로 선별) |
| `_net74_species_*.tsv` | SPIEC-EASI의 θ, 계수, 부호 행렬 (부분표본 50개) | 실행 전에 `USE_PYTHON_NETWORK <- FALSE` |

끄면 R이 직접 추출하고, 해당 결과는 조금 달라집니다. LEfSe 점수는 부분표본에 따라 최대 0.15 정도 움직여서, 표시 기준 0.5 근처의 분류군은 그림에 들어오거나 빠질 수 있습니다.

## Python 결과와 달라질 수 있는 부분

- 순열검정 *P*: 난수 발생기가 달라 조금 달라집니다. PERMANOVA는 모두 9,999회이고 허용 오차는 0.02입니다.
- Rarefaction 곡선(Fig. 2A): 5회 추출 평균이라 표본별 값이 5% 이내에서 달라집니다.
- PCoA 축의 부호는 임의여서 그림이 뒤집혀 보일 수 있습니다. 비교 스크립트는 부호를 맞춘 뒤 비교합니다.
- paired Wilcoxon: 동점이나 0 차이가 있을 때 R의 `wilcox.test()`와 scipy의 처리 규칙이 다릅니다. 논문 수치는 scipy 규칙을 따르므로 `00_setup.R`의 `signed_rank_p()`가 같은 규칙을 구현합니다.
- 그림은 ggplot2로 다시 그린 것이라 글꼴과 배치가 논문 그림(matplotlib으로 만든 뒤 Illustrator에서 편집)과 똑같지는 않습니다.

`06_scripts/R/`에 있는 예전 R 스크립트 11개는 일부 분석만 옮겨 둔 것으로, 이 폴더가 그것을 대신합니다.

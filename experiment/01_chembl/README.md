# 1단계 — ChEMBL FLT3(CHEMBL1974) 활성 데이터 (2026-11-24)

## 출처
ChEMBL REST API 직접 수집. DB ChEMBL_37 (release 2026-05-01), status UP.
서버 쿼리는 `target_chembl_id=CHEMBL1974` 하나로만 최소화했고,
모든 필터는 내려받은 뒤 pandas에서 적용했다 (교안 W12 권장).

재현: `python scripts/01_fetch_flt3_activities.py` → `02_filter_and_split.py` → `03_stats_and_figures.py`

## 파일
| 파일 | 내용 |
|---|---|
| `flt3_activities_raw.csv` | 수집 원자료 20,112행 (필터 전) |
| `fetch_metadata.json` | 수집 시각·DB 버전·행 수 |
| `flt3_curated.csv` | 분자 단위 최종 4,251개 (scaffold·라벨·split 포함) |
| `flt3_split.csv` | 모델 학습용 최소 열 |
| `counts_step1.csv` | 단계별 잔존 수 |
| `excluded_step1.csv` / `_summary.csv` | 필터로 제외된 activity와 사유 |
| `failures_step1.csv` | 계산 실패 (0건 — RDKit 파싱 전부 성공) |
| `reference_drugs.csv` | 기준 약물 4종 확인 |
| `split_metadata.json` | split 요약 |

## 단계별 수
raw 20,112 → IC50/Ki 8,663 → relation '=' 5,797 → nM 5,784 →
assay B/F 5,768 → pchembl 존재 5,747 → validity clean 5,747 →
SMILES 존재 5,745 → **분자 단위 4,251**

같은 분자의 여러 측정은 **중앙값**으로 집계했다.

## 라벨·split
- active cut: pChEMBL >= 7.0 → active 2,255 / inactive 1,996 (**53.1%**)
  → 균형이 맞으므로 기준을 8로 올리지 않았다.
- Murcko scaffold 2,069종. scaffold 단위로 train/val/test = 3,401 / 425 / 425
  (80/10/10), **split 간 공유 scaffold 0개** (leakage 없음).
- seed 42.

## 확인 필요한 한계 (보고서 기재)
1. **Gilteritinib(CHEMBL3545311)의 pChEMBL 중앙값이 6.80 → inactive로 라벨됨.**
   승인된 FLT3 저해제가 기준선 아래에 놓인다. 효소 assay 조건 차이 때문으로
   보이며, "pChEMBL 7.0 컷은 임상 유효성이 아니라 측정값의 경계선"임을
   보여주는 사례로 보고서에 싣는다.
2. 측정이 2회 이상인 분자 839개 중 **161개는 최대-최소 차이가 1 log 이상**이다.
   단일 측정 분자(중앙값 측정 수 1회)가 많아 라벨에 불확실성이 있다.
3. scaffold 2,069종 중 **1,525종이 분자 1개짜리**이고 최대 그룹은 66개다.
   scaffold split이 보수적(어려운) 평가가 된다.

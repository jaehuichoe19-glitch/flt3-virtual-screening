# 3. 활성 예측 모델 비교
limit: 600

4종 모델을 같은 조건에서 재평가한 결과 Morgan FP + RandomForest가 val과 test 모두에서 가장 높았다. val→test 순위 변동이 없어(val 기준 선택 판단이 정당함), RF의 val→test ROC-AUC 하락은 −0.013에 불과하다.

PR-AUC는 val 활성 비율(0.5624)과 test(0.6212)가 다르므로 무작위 기준 대비비로 비교했다. RF는 val PR/무작위 1.597, test 1.469로 가장 높았다. EF 5%는 RF와 LR이 이론상 최대값 1.778(=1/0.5624)에 도달해 변별력이 없으므로 주 지표는 PR-AUC로 한다.

Chemprop GNN 기본 설정은 예측 확률 범위가 0.4703~0.5213(폭 5%)에 불과해 분자를 거의 구별하지 못했다. ChemBERTa의 test PR-AUC 상승(0.7923→0.8654)은 성능 향상이 아니라 기준선 상승 효과다. 모든 지표는 sklearn으로 재계산한 값만 사용하며 Chemprop 내부 로그 수치는 인용하지 않는다.

@table
모델 4종 검증·시험 성능 비교 (동일 코드 sklearn으로 재계산)
@widths 5.0 2.1 2.1 2.1 2.1 1.9 1.9
| 모델 | val ROC-AUC | val PR-AUC | test ROC-AUC | test PR-AUC | 정밀도 | 재현율 |
| Morgan FP + RandomForest | 0.8756 | 0.8980 | 0.8631 | 0.9124 | 0.810 | 0.837 |
| Morgan FP + LogisticRegression | 0.8496 | 0.8773 | 0.8268 | 0.8746 | 0.707 | 0.939 |
| ChemBERTa(frozen) + LR | 0.7882 | 0.7923 | 0.8043 | 0.8654 | 0.771 | 0.814 |
| Chemprop GNN (기본) | 0.6519 | 0.6727 | 0.6082 | 0.7051 | 0.629 | 1.000 |

@fig fig03_baseline_val.png
Morgan 지문 기준선 두 모델의 val 성능 비교.

@fig fig04_val_model_comparison.png
4종 모델 val 성능 비교. Morgan+RF가 가장 높은 ROC-AUC와 PR-AUC를 보인다.

@fig fig05_chemprop_training.png
Chemprop 학습 곡선(기본 vs 조정). 절대값은 인용하지 않고 조정 후 학습이 진행되는 추세만 보여준다.

@fig fig06_final_test.png
test ROC-AUC·test PR-AUC 및 val→test 변화. 4종 모두 val 순위가 test에서 유지되었다.

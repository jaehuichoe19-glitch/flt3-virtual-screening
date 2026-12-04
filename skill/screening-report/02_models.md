# 02_models — 모델 선정과 계산 조건



배점 1번(모델 활용 다양성 + 계산자원 제약 고려)의 근거 문서.

수치는 전부 `experiment/`의 파일에서 읽은 값이며 추정치가 아니다.



---



## 1. 사용한 모델 6종



| # | 모델 | 종류 | 역할 | 버전 |

|---|---|---|---|---|

| 1 | Morgan FP + LogisticRegression | 선형 분류기 | 활성 예측 기준선 | scikit-learn 1.9.1 |

| 2 | **Morgan FP + RandomForest** | 앙상블 트리 | **활성 예측 최종 채택** | scikit-learn 1.9.1 |

| 3 | ChemBERTa-77M-MLM (frozen) + LR | Transformer | 분자 표현 학습 비교 | transformers 5.24.0 |

| 4 | Chemprop | GNN / MPNN | 그래프 기반 비교 | chemprop 2.3.1 |

| 5 | ADMET-AI | multitask GNN | 물성·독성 예측 | admet_ai 2.0.1 |

| 6 | REINVENT4 | 생성 모델 (강화학습) | 탐색 공간 확장 | reinvent 4.8.24 |

| 7 | GNINA | CNN 기반 도킹 | 구조 기반 검증 | gnina v1.3.3 |



ChemBERTa 가중치는 `DeepChem/ChemBERTa-77M-MLM`을 commit

`ed8a5374f2024ec8da53760af91a33fb8f6a15ff`로 고정했다. 캐시에 revision이 2개

공존하고 있어 고정하지 않으면 재현되지 않는 상태였다.



## 2. 입력·출력·단위



| 모델 | 입력 | 출력 | 단위·방향 |

|---|---|---|---|

| Morgan FP + RF / LR | SMILES → Morgan 지문 (radius 2, 2048 bit) | 활성 확률 | 0~1, 높을수록 활성 |

| ChemBERTa + LR | SMILES → 384차원 임베딩 (평균 풀링) | 활성 확률 | 0~1 |

| Chemprop | SMILES → 분자 그래프 | 활성 확률 | 0~1 |

| ADMET-AI | SMILES | hERG·DILI·AMES 등 | 확률 0~1, 양성=위험 |

| ADMET-AI | SMILES | Caco2_Wang, Solubility_AqSolDB | 회귀, 높을수록 양호 |

| REINVENT4 | prior + 목표 함수 | 생성 SMILES | — |

| GNINA | 수용체 PDB + 리간드 SDF | CNNaffinity / CNNscore / affinity | 앞 둘은 높을수록, affinity(kcal/mol)는 낮을수록 결합 강함 |



단위·양성 클래스의 전체 목록은 `experiment/endpoint_metadata.csv`에 있다.



## 3. 활성 예측 모델 비교 결과



같은 골격 분리(scaffold split), 같은 코드(sklearn)로 재계산한 값이다.

**도구 내부 로그 수치는 사용하지 않았다** (5절 참조).



### 3-1. 검증(val) 세트



| 모델 | ROC-AUC | PR-AUC | precision | recall | F1 | EF 5% |

|---|---|---|---|---|---|---|

| **Morgan FP + RandomForest** | **0.8756** | **0.8980** | 0.780 | 0.904 | 0.837 | 1.778 |

| Morgan FP + LogisticRegression | 0.8496 | 0.8773 | 0.714 | 0.950 | 0.815 | 1.778 |

| ChemBERTa (frozen) + LR | 0.7882 | 0.7923 | 0.731 | 0.874 | 0.796 | 1.355 |

| Chemprop GNN (기본 설정) | 0.6519 | 0.6727 | 0.576 | 1.000 | 0.731 | 1.185 |



### 3-2. 시험(test) 세트 — **한 번만 열었다**



| 모델 | test ROC-AUC | test PR-AUC | precision | recall |

|---|---|---|---|---|

| **Morgan FP + RandomForest** | **0.8631** | **0.9124** | 0.810 | 0.837 |

| Morgan FP + LogisticRegression | 0.8268 | 0.8746 | 0.707 | 0.939 |

| ChemBERTa (frozen) + LR | 0.8043 | 0.8654 | 0.771 | 0.814 |

| Chemprop GNN (기본 설정) | 0.6082 | 0.7051 | 0.629 | 1.000 |



**val 순위가 test에서 그대로 유지되었다**(4종 모두 순서 불변). val 기준으로

모델을 고른 판단이 정당했음을 뜻한다. RandomForest의 val→test 하락은

ROC-AUC −0.013뿐이다.



### 3-3. PR-AUC는 무작위 기준으로 나눠야 비교 가능



val의 활성 비율은 0.5624, test는 0.6212로 다르다. 따라서 PR-AUC 원값을

그대로 비교하면 안 된다.



| 모델 | val PR/무작위 | test PR/무작위 |

|---|---|---|

| Morgan+RF | 1.597 | 1.469 |

| Morgan+LR | 1.560 | 1.408 |

| ChemBERTa+LR | 1.409 | 1.393 |

| Chemprop GNN | 1.196 | 1.135 |



ChemBERTa의 test PR-AUC 상승(0.7923 → 0.8654)은 성능 향상이 아니라

**기준선 상승 효과**다.



### 3-4. EF 5%는 이 데이터에서 변별력이 없다



기준선 두 모델이 **1.778 = 이론상 최대값(1/0.5624)에 정확히 도달**했다.

val 425개의 상위 5%(21개)가 전부 활성이었다는 뜻이며, 두 모델이 동시에

상한에 붙어 서로 구별되지 않는다. **주 지표는 PR-AUC로 한다.**



## 4. 모델 선정 이유



**Morgan FP + RandomForest를 선택한 이유**는 네 모델을 같은 조건에서 비교한

결과 val과 test 모두에서 가장 높았기 때문이다. 교안이 지적한

"ChemBERTa vector가 더 낫다는 보장은 없다"가 실측으로 확인되었다.

**데이터가 4,251개로 작고 골격 분리 평가라 사전학습 표현의 이점이

드러나지 않았고, 단순한 지문 기반 모델이 가장 강했다.**



Chemprop은 기본 설정에서 예측 확률 범위가 0.4703~0.5213(폭 5%)에 그쳐

분자를 거의 구별하지 못했다. 설정을 조정하면 val ROC-AUC가 0.7798까지

올랐으나, **다른 모델은 기본 설정으로 평가했으므로 비교표에는 기본 설정만

수록**했다. 조정판은 "조건을 바꾸면 개선된다"는 부가 기록으로만 남긴다.



## 5. 지표 계산 방식을 통일한 이유



Chemprop이 학습 중 기록한 내부 로그의 val PR-AUC는 우리가 sklearn으로

계산한 값보다 일관되게 높았고, **모델이 약할수록 차이가 컸다**.



| run | 내부 로그 PR-AUC | sklearn PR-AUC | 차이 |

|---|---|---|---|

| 기본 설정 | 0.8357 | 0.6727 | +0.163 |

| 조정 설정 | 0.8907 | 0.7759 | +0.115 |



ROC-AUC·PR-AUC는 전체를 한 번에 계산해야 하는 지표인데 배치(32개) 단위로

계산해 평균하면 체계적으로 과대평가된다. 체크포인트 파일명에 적힌 값이

우리 계산과 일치하는 것이 결정적 근거였다. test 지표는 학습 종료 후 전체를

한 번에 계산하므로 양쪽이 **정확히 일치**(0.6082)했다.



→ **모든 모델 지표는 동일 코드(sklearn)·동일 데이터로 재계산한 값만 쓴다.**



## 6. 계산자원 제약과 그에 따른 설계 (배점 1번 핵심)



하드웨어는 **RTX 4060 (VRAM 8GB) 단일 GPU + 28코어 CPU**다.

이 제약 아래 다음과 같이 모델을 선정하고 순서를 설계했다.



**(1) 새로 학습하지 않는다**

사전학습 가중치는 고정(frozen)하고 그 위에 경량 분류기만 학습했다.

8GB GPU에서 Transformer 전체 미세조정은 비현실적이다. ChemBERTa는

3,427,440 파라미터를 고정한 채 임베딩만 추출(1.0초)하고 LogisticRegression을

얹었다.



**(2) 290만 개 물성·ADMET 계산은 한 번만 하고 재사용한다**

ADMET-AI를 ChEMBL_37 배포 SMILES 2,897,819개 전량에 직접 실행했다

(2026-11-10~21). 순차 실행이 240만 7천 개에서 중단되어 병렬로 재개해

완료했고, 그 과정에서 분자 1개(CHEMBL4094722)가 누락된 것을 ID 대조로

확인했다. 이후 모든 단계는 이 결과를 읽어 쓰기만 한다.



**(3) 비싼 계산은 뒤로 미루고 대상을 줄인다**

도킹은 가장 비싼 계산이므로 필터를 전부 통과한 소수에만 적용했다.

823,135 → (ADMET) 4,689 → (적용 범위) 39개 + 생성 분자 42개 = 81종에만 도킹.



**(4) 실측된 소요 시간**



| 작업 | 대상 | 시간 |

|---|---|---|

| 라이브러리 축소 | 290만 개 | 0.3분 |

| 골격 대표 선택 (워커 26개) | 152만 개 | 0.7분 |

| ChemBERTa 임베딩 | 4,251개 | 1.0초 |

| 전체 라이브러리 스크리닝 (워커 26개) | 823,135개 | 32초 |

| REINVENT 강화학습 500스텝 | 32,000개 생성 | 약 12분, GPU 최대 876MB |

| 생성 분자 전량 ADMET | 31,215개 | 7.9분 |

| 도킹 (exhaustiveness 16) | 40개 × 5자세 | 약 2분 |



도킹이 예상보다 훨씬 빨랐던 이유는 **탐색이 CPU 병렬이라 28코어를 모두

사용하고 CNN 점수 계산만 GPU를 쓰기 때문**이다. GPU 메모리는 병목이 아니었다.



## 7. 재현을 위한 고정값



| 항목 | 값 |

|---|---|

| 난수 시드 | 데이터 분할 42 / REINVENT 42 / 3D 좌표 생성 42 / 도킹 42 |

| ChemBERTa revision | ed8a5374f2024ec8da53760af91a33fb8f6a15ff |

| Docker 이미지 | gnina/gnina:**v1.3.3** (`latest` 태그를 쓰지 않는다) |

| 도킹 설정 | `--autobox_ligand ligand_A.pdb --seed 42 --exhaustiveness 16 --num_modes 5 --gpus all` |

| 골격 대표 선택 | QED 내림차순, 동점은 chembl_id 오름차순(mergesort) |



**탐색 강도를 16으로 올린 이유**: 강도 4로 시험했을 때 기준 물질 quizartinib이

CNN affinity 5.87로 나왔으나, 16에서는 8.52로 결정 구조 재도킹 값 8.47과

거의 일치했다. 강도가 낮으면 회전 결합이 많은 큰 분자의 좋은 자세를 놓쳐

**기준 물질이 후보보다 낮게 평가되는 왜곡**이 생긴다.



전체 환경 정보는 `experiment/run_metadata.json`에 있다.


\# 04\_figures — 그림·표 목록과 배치 규칙



그림 \*\*11개\*\*, 표 \*\*5개\*\*를 모두 사용한다. 이 문서의 배치가 기준이다.

그림 파일은 전부 `experiment/figures/` 아래에 있다.



\---



\## 배치 규칙



\- 그림 설명(캡션)은 \*\*2문장 이내\*\*로 쓴다.

\- 캡션 끝에 \*\*원본 파일의 상대경로\*\*를 적는다. 예: `(experiment/figures/fig06\_final\_test.png)`

\- 그림을 본문에서 한 번은 언급한다. 언급 없이 끼워 넣지 않는다.

\- \*\*본문에서 이미 말한 숫자를 캡션에서 반복하지 않는다.\*\* 캡션은 그림이

&#x20; 무엇을 보여주는지만 적는다.

\- 그림의 축·범례는 영문이다(matplotlib 기본 폰트에 한글 glyph가 없어 영문으로

&#x20; 통일했다). 본문과 캡션은 한글로 쓴다.

\- 색은 색약 검증을 통과한 팔레트를 쓴다:

&#x20; `#0173B2`(파랑) `#DE8F05`(주황) `#029E73`(초록) `#CC78BC`(보라).



\## 그림 11개



| 그림 | 파일 | 내용 | 들어갈 절 |

|---|---|---|---|

| fig01 | `fig01\_pchembl\_dist.png` | pChEMBL 값 분포와 활성/비활성 기준선 | 2 데이터와 방법 |

| fig02 | `fig02\_scaffold\_and\_split.png` | 골격 분포와 train/val/test 분할 | 2 데이터와 방법 |

| fig03 | `fig03\_baseline\_val.png` | Morgan 지문 기준선 두 모델의 val 성능 | 3 모델 비교 |

| fig04 | `fig04\_val\_model\_comparison.png` | 4종 모델 val 비교 | 3 모델 비교 |

| fig05 | `fig05\_chemprop\_training.png` | Chemprop 학습 곡선 (기본 vs 조정) | 3 모델 비교 |

| fig06 | `fig06\_final\_test.png` | test ROC / test PR / val→test 변화 | 3 모델 비교 |

| fig07 | `fig07\_screening.png` | 필터 깔때기 / 점수 분포 / logP–hERG 평면 | 4 스크리닝 |

| fig08 | `fig08\_reinvent.png` | 스텝별 종합 점수 / RF 점수 / 신규성 | 6 생성 모델 |

| fig09 | `fig09\_domain.png` | 네 집단 logP / 최근접 Tanimoto 분포 / 세 기준 깔때기 | 5 적용 범위 |

| fig10 | `fig10\_final\_ranking.png` | 활성 vs 도킹 / 적용범위 vs 도킹 / 종합 순위 | 7 최종 후보 |

| fig11 | `fig11\_structures.png` | 최종 후보 6개 + 기준 물질 구조 | 7 최종 후보 |



\*\*fig05 주의\*\* — PR-AUC 축 제목에 `(chemprop internal log, batch-averaged)`가

붙어 있다. 이 그림의 \*\*절대값은 본문에 인용하지 않는다.\*\* 추세(조정 후 학습이

진행된다)만 사용한다. 이유는 `02\_models.md` 5절 참조.



\*\*fig10 주의\*\* — 기준 물질은 점이 아니라 가로 점선으로만 표시되어 있다.

quizartinib은 학습 데이터에 포함된 분자라 RF 점수와 적용 범위를 그대로

비교하면 자기 자신과 비교하는 셈이기 때문이다. 도킹 점수만 독립 비교가 가능하다.



\*\*fig11 주의\*\* — 캡션에 각 분자의 출처(ChEMBL / REINVENT de novo)를 반드시

밝힌다. 생성 분자를 ChEMBL 화합물로 오해하게 두면 안 된다.



\## 표 5개



| 표 | 내용 | 출처 | 들어갈 절 |

|---|---|---|---|

| 표1 | 타겟 정보 (단백질·UniProt·ChEMBL·PDB·해상도·돌연변이 유무) | `01\_context.md` 2·4절 | 1 서론 |

| 표2 | 모델 4종 val·test 성능 비교 | `03\_results.md` 2절, `02\_models.md` 3절 | 3 모델 비교 |

| 표3 | 생성 분자 다양성·신규성 (유효율·고유율·골격 수·신규 골격 비율) | `03\_results.md` 6-2·6-3절 | 6 생성 모델 |

| 표4 | 최종 후보 상위 6개 + 기준 물질 (출처·RF·도킹·적용범위·평균순위) | `03\_results.md` 8절 | 7 최종 후보 |

| 표5 | 재현 정보 (패키지 버전·모델 식별자·난수 시드·도킹 설정) | `experiment/run\_metadata.json` | 9 재현 정보 |



\## 분량이 넘칠 때



본문을 줄이고 \*\*표로 옮긴다.\*\* 그림을 빼거나 글자 크기를 줄이지 않는다.

본문 11pt는 고정이다.


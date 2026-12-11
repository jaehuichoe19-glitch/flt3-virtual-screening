# 7. 도킹과 최종 후보
limit: 700

재도킹 결과 quizartinib의 1위 자세 RMSD는 1.813 Å로, 2.0 Å 기준을 통과했다.

후보 도킹은 ChEMBL 후보 39개(적용 범위 ≥0.35)와 생성 후보 42개, 총 81종에 quizartinib을 더해 수행했다. 결과 quizartinib(CNN affinity 8.517), G01553(7.245), CHEMBL4916167(7.220), CHEMBL498947(7.219) 순이었다.

최종 후보는 RF 활성, 도킹 CNN affinity, 적용 범위 세 기준 순위를 평균해 결정했다. 가중치는 임의로 주지 않았고 서로 다른 척도의 raw score는 더하지 않았다.

1위 CHEMBL498947은 quizartinib의 등배전자체(bioisostere)로, 퀴즈아트닙의 이속사졸(O-N)이 피라졸(N-N)로 바뀐 약화학 치환이다. 적용 범위 0.493이 전체 최고인 이유가 구조로 설명된다. 생성 분자 상위 6개도 우레아·아마이드 연결기 + 방향족 질소 고리 + 염기성 아민이라는 같은 구조 문법을 공유하며, REINVENT가 키나아제 저해제의 구조 문법을 재발견했다.

세 기준 간 Spearman 상관계수는 RF 활성 vs 도킹 CNN affinity 0.239, 적용 범위 vs 도킹 CNN affinity −0.072, RF 활성 vs 적용 범위 0.312로, 기준들이 서로 다른 정보를 제공함을 확인했다.

@table
최종 후보 상위 7개 + 기준 물질 (순위 평균 기준)
@widths 1.6 3.4 2.8 1.9 2.6 2.0 2.0
| 종합 순위 | 분자 | 출처 | RF 활성 | 도킹 CNN affinity | 적용 범위 | 평균 순위 |
| 1 | CHEMBL498947 | ChEMBL | 0.677 | 7.219 | 0.493 | 2.83 |
| 2 | G20807 | REINVENT de novo | 0.621 | 6.993 | 0.493 | 8.17 |
| 3 | G07923 | REINVENT de novo | 0.641 | 7.157 | 0.414 | 11.00 |
| 4 | G01553 | REINVENT de novo | 0.623 | 7.245 | 0.388 | 14.00 |
| 5 | G13265 | REINVENT de novo | 0.692 | 6.646 | 0.387 | 17.50 |
| 6 | G20789 | REINVENT de novo | 0.550 | 6.888 | 0.431 | 19.67 |
| 7 | G21117 | REINVENT de novo | 0.606 | 6.310 | 0.508 | 20.67 |
| — | REF_AC220 (quizartinib) | 승인 약물 (기준) | — | 8.517 | — | — |

@fig fig10_final_ranking.png
RF 활성 vs 도킹, 적용 범위 vs 도킹, 종합 순위 산점도. 기준 물질은 도킹 점수만 비교 가능하도록 가로 점선으로 표시했다.

@fig fig11_structures.png
최종 후보 6개 + 기준 물질(quizartinib) 구조. 생성 분자는 REINVENT de novo임을 밝힌다.
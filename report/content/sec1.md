# 1. 서론 — 질병과 타겟 선정
limit: 500

급성골수성백혈병(AML)은 골수계 전구세포가 성숙하지 못하고 증식하는 혈액암으로, 성인에서 가장 흔한 급성 백혈병이며 예후가 나쁘다. AML 환자의 약 30%에서 FLT3 돌연변이가 발생하며, 막근접부 내부 직렬 중복(ITD)이 약 25%, 티로신 키나아제 도메인(TKD) 점돌연변이가 약 7~10%를 차지한다(Daver N et al., Leukemia 2019;33:299-312, PMID 30651634; 2025년 메타분석 DOI 10.1002/cam4.71205).

FLT3는 사이토카인 FLT3LG의 세포 표면 수용체로 작용하는 티로신 키나아제이며 조혈전구세포와 수지상세포의 분화·증식·생존을 조절한다(UniProt P36888). 활성화 돌연변이는 증식과 세포자멸 저항을 촉진한다. 본 보고서는 FLT3를 타겟으로 ChEMBL_37에서 수집한 4,251개 활성 데이터로 분류 모델을 구축하고 290만 개 라이브러리를 스크리닝하여 후속 검증 대상 후보를 선별했다.

@table
타겟 정보와 구조 근거
@widths 4.2 8.4 4.0
| 항목 | 값 | 출처 |
| 단백질 이름 | Receptor-type tyrosine-protein kinase FLT3 | UniProt P36888 |
| 유전자 | FLT3 (별칭 CD135, FLK2, STK1) | UniProt P36888 |
| 생물종 | Homo sapiens (9606) / 길이 993 아미노산 | UniProt P36888 |
| 키나아제 도메인 / 촉매 잔기 | 잔기 610–943 / proton acceptor 811 | UniProt P36888 |
| ChEMBL target | CHEMBL1974 | ChEMBL_37 |
| PDB 구조 | 4XUF (quizartinib 공결정, 해상도 3.20 Å) | RCSB PDB 4XUF |
| 돌연변이 / 리간드 | 없음 (야생형) / quizartinib (AC220), C29H32N6O4S | 4XUF 엔트리 |

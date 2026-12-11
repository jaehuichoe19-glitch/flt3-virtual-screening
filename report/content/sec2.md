# 2. 데이터와 방법
limit: 700

ChEMBL_37(release 2026-05-01)에서 타겟 CHEMBL1974의 원시 데이터 20,112행(8,899분자)을 수집했다. IC50·Ki 중 relation '=', nM 단위, assay B·F, pChEMBL 존재, SMILES 존재로 5,745행(4,251분자)로 정제하고 pChEMBL 중앙값을 취해 활성(≥7.0) 2,255개(53.1%), 비활성 1,996개로 라벨링했다. 골격 기준 train 3,401 / val 425 / test 425로 분할했으며 공유 골격 0개, RDKit 파싱 실패 0건이다.

라이브러리는 ChEMBL_37 배포 SMILES 2,897,819개 전량이다. ADMET-AI(admet_ai 2.0.1, Python 3.12)로 hERG, DILI, AMES, QED, Caco2, 용해도 예측을 2026-11-10~21에 직접 실행해 저장했으며(순차 중단 후 병렬 재개, 분자 1개 누락은 ID 대조로 확인), 이후 단계는 이 결과를 읽어 쓰기만 한다.

활성 예측은 Morgan 지문(radius 2, 2048 bit) + RandomForest를 최종 채택했다. 4종 모델(Morgan+RF, Morgan+LR, ChemBERTa+frozen+LR, Chemprop GNN)을 같은 골격 분리, 같은 sklearn 코드로 재평가했다. ChemBERTa 가중치는 commit ed8a5374로 고정했다. 도킹은 GNINA v1.3.3(gnina/gnina:v1.3.3)으로 수행했다.

@fig fig01_pchembl_dist.png
pChEMBL 값 분포와 활성(pChEMBL 7.0) 기준선.

@fig fig02_scaffold_and_split.png
Murcko 골격 분포와 train/val/test 골격 분할. 공유 골격이 0개임을 시각화한다.

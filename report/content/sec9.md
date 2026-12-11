# 9. 재현 정보
limit: 200

모든 실험은 RTX 4060(VRAM 8GB) 단일 GPU + 28코어 CPU 환경에서 수행했다. 난수 시드는 데이터 분할·REINVENT·3D 좌표 생성·도킹 모두 42로 통일했다. Docker 이미지는 gnina/gnina:v1.3.3을 사용했으며 latest 태그를 쓰지 않았다.

@table
재현을 위한 주요 설정값
@widths 4.4 12.2
| 항목 | 값 |
| 난수 시드 | 데이터 분할 42 / REINVENT 42 / 3D 좌표 생성 42 / 도킹 42 |
| ChemBERTa revision | ed8a5374f2024ec8da53760af91a33fb8f6a15ff |
| Docker 이미지 | gnina/gnina:v1.3.3 |
| 도킹 설정 | --autobox_ligand ligand_A.pdb --seed 42 --exhaustiveness 16 --num_modes 5 --gpus all |
| 골격 대표 선택 | QED 내림차순, 동점은 chembl_id 오름차순(mergesort) |
| 사용 소프트웨어 | admet_ai 2.0.1 / chemprop 2.3.1 / reinvent 4.8.24 / gnina v1.3.3 / scikit-learn 1.9.1 / transformers 5.24.0 |
| 재도킹 검증 | quizartinib 1위 자세 RMSD 1.813 Å (2.0 Å 기준 통과, RDKit CalcRMS 제자리 비교) |

"""
32_finalize_experiment.py
플랜 5-6절 규격에 맞춘 통합 산출물을 experiment/ 최상위에 만든다.
단계별 원본 파일(counts_step1.csv 등)은 그대로 두고 통합본을 따로 생성한다.
출력: experiment/ counts.csv, audit.csv, predictions.csv,
                  failures.csv, endpoint_metadata.csv, run_metadata.json
"""
import json
import platform
import subprocess
import sys
from datetime import datetime
from importlib.metadata import version, PackageNotFoundError
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
E = ROOT / "experiment"


def ver(pkg):
    try:
        return version(pkg)
    except PackageNotFoundError:
        return "미설치"


# ---------- 1. counts.csv : 전 단계 통합 ----------
rows = [
    ("1단계 데이터", "ChEMBL CHEMBL1974 활성 raw", 20112, "행 기준"),
    ("1단계 데이터", "IC50/Ki + '=' + nM + assay B/F + pchembl", 5745, "행 기준"),
    ("1단계 데이터", "분자 단위 집계(중앙값)", 4251, "active 2255 / inactive 1996"),
    ("1단계 데이터", "scaffold split train", 3401, ""),
    ("1단계 데이터", "scaffold split val", 425, ""),
    ("1단계 데이터", "scaffold split test", 425, "split 간 공유 scaffold 0"),
    ("3단계 라이브러리", "배포 SMILES 전량", 2897819, "ADMET CSV는 2,897,818 (1개 누락)"),
    ("3단계 라이브러리", "전체 결측 제외", 2897803, "결측 15행"),
    ("3단계 라이브러리", "Ro5 위반 <= 1", 2502040, "4 - Lipinski 변환"),
    ("3단계 라이브러리", "PAINS 경고 제외", 2365127, ""),
    ("3단계 라이브러리", "BRENK 경고 제외", 1521639, "가장 센 필터"),
    ("3단계 라이브러리", "골격당 대표 최대 3개", 823135, "QED 내림차순, 동점 ID 오름차순"),
    ("4단계 스크리닝", "RF 점수 계산 완료", 823135, "Morgan+RF, test ROC-AUC 0.8631"),
    ("4단계 ADMET A", "hERG<0.5 DILI<0.5 AMES<0.5 QED>=0.5 Caco2>-5.5 Sol>-6.0", 24826, ""),
    ("4단계 ADMET B", "hERG/DILI/AMES pct<=50, QED pct>=50", 5555, "승인약물 백분위"),
    ("4단계 ADMET", "A 교집합 B", 4689, ""),
    ("4단계 적용범위", "최근접 Tanimoto >= 0.35", 39, "학습 활성 1752개 기준"),
    ("5단계 생성", "REINVENT 생성", 32000, "500스텝 x batch 64"),
    ("5단계 생성", "유효 + 중복 제거", 31215, "유효 31,647 중 고유"),
    ("5단계 생성", "ADMET A 교집합 B", 1194, "ChEMBL과 동일 기준"),
    ("5단계 생성", "적용 범위 >= 0.35", 42, ""),
    ("6단계 도킹", "도킹 수행 분자", 81, "ChEMBL 39 + 생성 42 (+기준물질 1)"),
    ("6단계 도킹", "기준물질 초과 후보", 0, "REF_AC220 CNN affinity 8.517"),
]
counts = pd.DataFrame(rows, columns=["단계", "조건", "잔존수", "비고"])
counts.to_csv(E / "counts.csv", index=False, encoding="utf-8-sig")
print("counts.csv %d행" % len(counts))

# ---------- 2. audit.csv : 최종 후보 81종 상세 ----------
fin = pd.read_csv(E / "06_docking" / "final_candidates.csv")
sh = pd.read_csv(E / "04_screening" / "shortlist_both_full.csv")
gen = pd.read_csv(E / "05_reinvent" / "generated_admet_all.csv")

keep = ["QED", "molecular_weight", "logP", "tpsa", "hERG", "DILI", "AMES",
        "Caco2_Wang", "Solubility_AqSolDB", "ClinTox", "murcko_scaffold"]
sh_sub = sh[["chembl_id"] + [c for c in keep if c in sh.columns]].rename(
    columns={"chembl_id": "name"})
gen_keep = [c for c in keep if c in gen.columns]
gen_sub = gen[["gen_id"] + gen_keep].rename(columns={"gen_id": "name"})
props = pd.concat([sh_sub, gen_sub], ignore_index=True)

audit = fin.merge(props, on="name", how="left")
audit["판정"] = audit["name"].apply(
    lambda n: "기준물질(비교용)" if n == "REF_AC220" else "최종 후보")
audit["선정근거"] = "활성 RF + ADMET A∩B + 적용범위>=0.35 + 도킹 완료"
audit["제외이유"] = ""
audit.to_csv(E / "audit.csv", index=False, encoding="utf-8-sig")
print("audit.csv %d행 × %d열" % (len(audit), len(audit.columns)))

# ---------- 3. predictions.csv : 긴 형식 ----------
long_rows = []
endpoints = ["rf_score", "cnn_affinity", "cnn_pose", "affinity", "nn_tanimoto",
             "hERG", "DILI", "AMES", "QED", "Caco2_Wang", "Solubility_AqSolDB"]
for r in audit.itertuples():
    for ep in endpoints:
        v = getattr(r, ep, None)
        long_rows.append({
            "row_id": r.name,
            "smiles": r.smiles,
            "endpoint": ep,
            "prediction": v,
            "status": "ok" if pd.notna(v) else "NA",
        })
pred = pd.DataFrame(long_rows)
pred.to_csv(E / "predictions.csv", index=False, encoding="utf-8-sig")
print("predictions.csv %d행" % len(pred))

# ---------- 4. failures.csv : 실패·결측 통합 ----------
fails = [
    ("1단계", "ChEMBL SMILES 파싱", 0, "실패 없음", "01_chembl/failures_step1.csv"),
    ("3단계", "ADMET CSV 전체 결측", 15, "구조 파싱 실패 추정. SMILES 원본 직접 파싱에서도 15건 실패로 재확인",
     "03_library/failures_step3_allna.csv"),
    ("3단계", "Solubility 범위 이탈", 413, "[-13,2] 밖. 0 대체 금지, NA 처리 후 행 유지",
     "03_library/failures_step3_solubility.csv"),
    ("3단계", "골격 계산 RDKit 파싱 실패", 7, "", "03_library/failures_step3b_rdkit.csv"),
    ("3단계", "ADMET CSV 누락 분자", 1, "CHEMBL4094722 — 병합 경계 누락",
     "03_library/missing_ids_step3.csv"),
    ("4단계", "스크리닝 RDKit 파싱 실패", 0, "823,135개 전부 성공", "04_screening/counts_step4.csv"),
    ("5단계", "생성 SMILES 무효", 346, "SMILES_state=0 개수와 정확히 일치", "05_reinvent/reinvent_diversity.csv"),
    ("6단계", "후보 3D 좌표 생성 실패", 0, "ChEMBL 40 + 생성 42 전부 성공", "06_docking/candidates_list.csv"),
]
fdf = pd.DataFrame(fails, columns=["단계", "실패유형", "건수", "처리", "원본파일"])
fdf.to_csv(E / "failures.csv", index=False, encoding="utf-8-sig")
print("failures.csv %d행" % len(fdf))

# ---------- 5. endpoint_metadata.csv ----------
eps = [
    ("rf_score", "확률 0~1", "높을수록 활성", "Morgan FP(r=2,2048) + RandomForest",
     "자체 학습 (train 3,401개). test ROC-AUC 0.8631"),
    ("cnn_affinity", "pKd 유사 척도", "높을수록 결합 강함", "GNINA CNN",
     "자체 실행 gnina v1.3.3 master:6fe1ce2"),
    ("cnn_pose", "0~1", "높을수록 자세 신뢰", "GNINA CNN pose score", "자체 실행 gnina v1.3.3"),
    ("affinity", "kcal/mol", "낮을수록 결합 강함", "Vina 계열 점수", "자체 실행 gnina v1.3.3"),
    ("nn_tanimoto", "0~1", "높을수록 학습 데이터와 유사", "Morgan FP(r=2,2048) Tanimoto",
     "자체 계산. 학습 활성 1,752개 기준"),
    ("hERG", "확률 0~1", "양성 = 심장독성 위험", "ADMET-AI", "자체 실행 admet_ai 2.0.1"),
    ("DILI", "확률 0~1", "양성 = 간독성", "ADMET-AI", "자체 실행 admet_ai 2.0.1"),
    ("AMES", "확률 0~1", "양성 = 변이원성", "ADMET-AI", "자체 실행 admet_ai 2.0.1"),
    ("Caco2_Wang", "log(cm/s) 회귀", "높을수록 흡수 양호", "ADMET-AI", "자체 실행 admet_ai 2.0.1"),
    ("Solubility_AqSolDB", "logS 회귀", "높을수록 용해도 양호", "ADMET-AI",
     "자체 실행 admet_ai 2.0.1. 범위 이탈 413건 NA 처리"),
    ("QED", "0~1", "높을수록 약물유사", "RDKit QED", "admet_ai 내부 계산"),
    ("ClinTox", "확률 0~1", "방향 미확인 — 필터에 쓰지 않음", "ADMET-AI",
     "분포만 기록 (중앙값 0.188)"),
    ("BBB_Martins", "확률 0~1", "뇌 투과 — AML은 요건 아님, 미사용", "ADMET-AI", "미사용"),
]
edf = pd.DataFrame(eps, columns=["endpoint", "단위·척도", "양성/방향", "모델", "출처"])
edf.to_csv(E / "endpoint_metadata.csv", index=False, encoding="utf-8-sig")
print("endpoint_metadata.csv %d행" % len(edf))

# ---------- 6. run_metadata.json ----------
try:
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(ROOT),
                                     text=True).strip()
except Exception:
    commit = "확인 실패"

meta = {
    "생성일시": datetime.now().isoformat(timespec="seconds"),
    "git_commit": commit,
    "실행환경": {
        "os": platform.platform(),
        "python": sys.version.split()[0],
        "conda_env": "flt3",
        "gpu": "NVIDIA GeForce RTX 4060 (8GB)",
        "cpu_cores": 28,
    },
    "패키지": {p: ver(p) for p in
               ["rdkit", "pandas", "numpy", "scikit-learn", "torch",
                "chemprop", "transformers", "admet-ai", "pyarrow"]},
    "별도환경_reinvent4": {"reinvent": "4.8.24", "torch": "2.12.0+cu126", "비고": "REINVENT는 flt3가 아닌 reinvent4 환경에서 실행"},
    "외부도구": {
        "gnina": "gnina/gnina:v1.3.3 (image 9da3dc61eef2), gnina v1.3.3 master:6fe1ce2",
        "docker": "Engine 29.7.2",
    },
    "모델_식별자": {
        "ChemBERTa": "DeepChem/ChemBERTa-77M-MLM @ ed8a5374f2024ec8da53760af91a33fb8f6a15ff",
        "활성모델": "data/models/morgan_rf_train.joblib (train 3,401개로 학습)",
        "REINVENT prior": "reinvent_pubchem.prior (22.4MB)",
    },
    "입력데이터": {
        "ChEMBL_target": "CHEMBL1974 (FLT3)",
        "ChEMBL_release": "ChEMBL_37 (2026-05-01), 고유 화합물 2,921,148",
        "배포_SMILES": {
            "경로": r"C:\Users\DS\딥러닝\01_데이터셋\chembl_37_id_smiles\chembl_37_id_smiles.txt",
            "화합물수": 2897819,
        },
        "ADMET_사전계산": {
            "경로": r"C:\Users\DS\딥러닝\chembl_37_admet_ai_predictions.csv",
            "행수": 2897818,
            "출처": "자체 실행 (admet_ai 2.0.1, Python 3.12, 2026-11-10~21, 중단 후 병렬 재개)",
            "주의": "저장소에 포함하지 않음 (4.45GB)",
        },
        "단백질구조": "RCSB PDB 4XUF (3.20 A, FLT3 + quizartinib/P30), A 사슬 사용",
    },
    "주요_실행명령": {
        "REINVENT": "reinvent -s 42 -l experiment/05_reinvent/reinvent_rl.log configs/reinvent_rl.toml",
        "재도킹검증": "docker run --rm --gpus all -v <repo>:/work gnina/gnina:v1.3.3 gnina -r receptor_A.pdb -l ligand_A.pdb --autobox_ligand ligand_A.pdb --seed 42 --exhaustiveness 16",
        "후보도킹": "위와 동일, -l candidates.sdf / generated_candidates.sdf, --num_modes 5",
    },
    "검증": {
        "재도킹_RMSD": 1.813,
        "재도킹_판정": "통과 (< 2.0 A)",
        "결정성검증": "shortlist 재실행 결과 4,689행 완전 동일",
        "필터재현": "ADMET 13단계 개수 전부 일치",
    },
    "난수시드": {"split": 42, "REINVENT": 42, "3D생성": 42, "도킹": 42},
}
(E / "run_metadata.json").write_text(
    json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
print("run_metadata.json 저장")
print("\n패키지 버전: %s" % meta["패키지"])
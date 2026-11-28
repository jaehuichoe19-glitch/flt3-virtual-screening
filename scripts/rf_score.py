"""REINVENT4의 ExternalProcess 컴포넌트용 점수 프로그램.

표준입력으로 SMILES를 한 줄에 하나씩 받아,
{"payload": {"flt3_rf": [점수, ...]}} 형식의 JSON을 표준출력으로 돌려준다.

점수는 2단계-D에서 저장한 Morgan+RandomForest 모델의 active 확률이다.
새로 학습하지 않고 같은 모델 파일을 쓰므로, 생성 모델이 최적화하는 대상이
보고서에 적힌 test ROC-AUC 0.8631짜리 모델과 동일함이 보장된다.

파싱되지 않는 SMILES는 0.0점을 준다. 생성 모델은 잘못된 SMILES를 만들 수
있으므로 예외로 죽지 않고 낮은 점수로 처리해야 한다.
"""
import sys, os, json
import numpy as np, joblib
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
MDL = os.path.join(HERE, "..", "data", "models", "morgan_rf_train.joblib")

bundle = joblib.load(MDL)
clf = bundle["model"]
clf.n_jobs = 4
gen = rdFingerprintGenerator.GetMorganGenerator(radius=bundle["radius"],
                                                fpSize=bundle["nbits"])

smiles = [line.strip() for line in sys.stdin if line.strip()]
scores = np.zeros(len(smiles), dtype=float)

rows, idx = [], []
for i, s in enumerate(smiles):
    m = Chem.MolFromSmiles(s)
    if m is None:
        continue
    rows.append(np.asarray(gen.GetFingerprintAsNumPy(m), dtype=np.uint8))
    idx.append(i)

if rows:
    p = clf.predict_proba(np.vstack(rows))[:, 1]
    for i, v in zip(idx, p):
        scores[i] = float(v)

sys.stdout.write(json.dumps(
    {"payload": {"flt3_rf": [round(float(x), 6) for x in scores]}}))
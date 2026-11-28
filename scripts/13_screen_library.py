"""4단계: 축소 라이브러리(823,135개)에 Morgan+RandomForest를 적용해 순위화한다.

- 모델은 10번 스크립트가 저장한 것을 불러오기만 한다. 재학습하지 않으므로
  2단계-D에서 보고한 test 성능(ROC-AUC 0.8631)과 동일한 모델임이 보장된다.
- 임계값은 val에서 정한 값을 그대로 쓰고, 비교용으로 0.5 고정 시 잔존 수도 기록한다.
- 파일을 한 개씩 처리해 메모리 사용을 일정하게 유지한다.

입력:  data/interim/library_reduced_parts/*.parquet
       data/models/morgan_rf_train.joblib
출력:  experiment/04_screening/library_scores.parquet      (전체 점수)
       experiment/04_screening/top_candidates.parquet      (상위 10,000개 + ADMET)
       experiment/04_screening/score_histogram.csv
       experiment/04_screening/counts_step4.csv
       experiment/04_screening/run_metadata_step4.json
"""
import os, glob, json, time, platform
import numpy as np, pandas as pd, joblib
import sklearn, rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from multiprocessing import Pool

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.join(os.path.dirname(__file__), "..")
LIB = os.path.join(ROOT, "data", "interim", "library_reduced_parts")
OUT = os.path.join(ROOT, "experiment", "04_screening")
MDL = os.path.join(ROOT, "data", "models", "morgan_rf_train.joblib")
TOPN = 10000
NPROC = 26

_gen = None


def _init(radius, nbits):
    global _gen
    _gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius,
                                                     fpSize=nbits)


def _fp(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        return None
    return np.asarray(_gen.GetFingerprintAsNumPy(m), dtype=np.uint8)


def main():
    os.makedirs(OUT, exist_ok=True)
    bundle = joblib.load(MDL)
    clf = bundle["model"]
    radius, nbits = bundle["radius"], bundle["nbits"]
    thr = float(bundle["threshold_from_val"])
    print(f"model: Morgan r={radius} bits={nbits}, trained_on={bundle['trained_on']}")
    print(f"threshold from val = {thr:.4f}")

    parts = sorted(glob.glob(os.path.join(LIB, "*.parquet")))
    print(f"library parts: {len(parts)}")

    t0 = time.time()
    frames, n_fail = [], 0
    with Pool(NPROC, initializer=_init, initargs=(radius, nbits)) as pool:
        for i, path in enumerate(parts, 1):
            d = pd.read_parquet(path, columns=["chembl_id", "smiles"])
            fps = pool.map(_fp, d["smiles"].tolist(), chunksize=500)
            ok = np.array([f is not None for f in fps])
            n_fail += int((~ok).sum())
            X = np.vstack([f for f in fps if f is not None])
            p = clf.predict_proba(X)[:, 1]
            frames.append(pd.DataFrame({"chembl_id": d.loc[ok, "chembl_id"].to_numpy(),
                                        "score": p.astype(np.float32)}))
            print(f"  [{i}/{len(parts)}] {os.path.basename(path)} "
                  f"n={len(p)} max={p.max():.4f} ({time.time()-t0:.0f}s)")

    scores = pd.concat(frames, ignore_index=True)
    scores = scores.sort_values(["score", "chembl_id"],
                                ascending=[False, True],
                                kind="mergesort").reset_index(drop=True)
    scores.to_parquet(os.path.join(OUT, "library_scores.parquet"), index=False)

    n = len(scores)
    counts = pd.DataFrame([
        {"stage": "축소 라이브러리 입력", "n": n + n_fail},
        {"stage": "RDKit 파싱 실패", "n": n_fail},
        {"stage": "점수 계산 완료", "n": n},
        {"stage": f"score >= val 임계값 {thr:.4f}", "n": int((scores.score >= thr).sum())},
        {"stage": "score >= 0.5 (고정)", "n": int((scores.score >= 0.5).sum())},
        {"stage": "score >= 0.7", "n": int((scores.score >= 0.7).sum())},
        {"stage": "score >= 0.9", "n": int((scores.score >= 0.9).sum())},
        {"stage": f"상위 {TOPN}개 선택", "n": min(TOPN, n)},
    ])
    counts.to_csv(os.path.join(OUT, "counts_step4.csv"), index=False,
                  encoding="utf-8-sig")

    edges = np.linspace(0, 1, 51)
    h, _ = np.histogram(scores["score"].to_numpy(), bins=edges)
    pd.DataFrame({"bin_left": edges[:-1], "bin_right": edges[1:],
                  "count": h}).to_csv(
        os.path.join(OUT, "score_histogram.csv"), index=False)

    top_ids = set(scores["chembl_id"].head(TOPN))
    tops = []
    for path in parts:
        d = pd.read_parquet(path)
        tops.append(d[d["chembl_id"].isin(top_ids)])
    top = pd.concat(tops, ignore_index=True).merge(
        scores.head(TOPN), on="chembl_id", how="inner")
    top = top.sort_values(["score", "chembl_id"], ascending=[False, True],
                          kind="mergesort").reset_index(drop=True)
    top.to_parquet(os.path.join(OUT, "top_candidates.parquet"), index=False)

    with open(os.path.join(OUT, "run_metadata_step4.json"), "w",
              encoding="utf-8") as f:
        json.dump({"model_file": "data/models/morgan_rf_train.joblib",
                   "retrained": False,
                   "fingerprint": f"Morgan radius={radius}, nBits={nbits}",
                   "threshold_from_val": round(thr, 4),
                   "n_input": n + n_fail, "n_scored": n, "n_rdkit_failed": n_fail,
                   "top_n": TOPN, "n_processes": NPROC,
                   "elapsed_sec": round(time.time() - t0, 1),
                   "versions": {"python": platform.python_version(),
                                "numpy": np.__version__,
                                "pandas": pd.__version__,
                                "scikit-learn": sklearn.__version__,
                                "rdkit": rdkit.__version__}},
                  f, ensure_ascii=False, indent=2)

    print()
    print(counts.to_string(index=False))
    print()
    print("상위 10개:")
    print(top.head(10)[["chembl_id", "score", "QED", "molecular_weight",
                        "logP", "hERG", "DILI"]].to_string(index=False))
    print(f"\n총 소요 {time.time()-t0:.0f}초")


if __name__ == "__main__":
    main()
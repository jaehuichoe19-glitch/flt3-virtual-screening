"""
17_novelty_full_chembl.py
생성 분자의 신규성을 ChEMBL_37 배포 SMILES 전량(2,897,819개)과 대조한다.
82만 축소 라이브러리는 골격당 3개만 남긴 부분집합이므로 전량 대조가 필요하다.
출력: experiment/05_reinvent/novelty_vs_full_chembl.csv , .json
"""
import json
import time
import multiprocessing as mp
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RL = ROOT / "experiment" / "05_reinvent" / "rl_1.csv"
CHEMBL_TXT = Path(r"C:\Users\DS\딥러닝\01_데이터셋\chembl_37_id_smiles\chembl_37_id_smiles.txt")
OUT = ROOT / "experiment" / "05_reinvent"

N_WORKERS = 26
BATCH = 5000
CHUNK = 200_000

GEN_SMI = set()
GEN_SCAF = set()


def _init(smi_set, scaf_set):
    global GEN_SMI, GEN_SCAF
    GEN_SMI = smi_set
    GEN_SCAF = scaf_set


def _work(batch):
    hit_s = set()
    hit_c = set()
    fail = 0
    for smi in batch:
        if not isinstance(smi, str) or not smi:
            fail += 1
            continue
        m = Chem.MolFromSmiles(smi)
        if m is None:
            fail += 1
            continue
        cs = Chem.MolToSmiles(m)
        if cs in GEN_SMI:
            hit_s.add(cs)
        sc = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
        if sc in GEN_SCAF:
            hit_c.add(sc)
    return hit_s, hit_c, fail


def main():
    t0 = time.time()
    if not CHEMBL_TXT.exists():
        raise SystemExit("파일 없음: %s" % CHEMBL_TXT)

    gen = pd.read_csv(RL)
    smi_set = set()
    scaf_set = set()
    for s in gen["SMILES"]:
        if not isinstance(s, str) or not s:
            continue
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        smi_set.add(Chem.MolToSmiles(m))
        scaf_set.add(Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)))
    print("생성 분자 고유 SMILES %d / 고유 골격 %d" % (len(smi_set), len(scaf_set)))

    header = pd.read_csv(CHEMBL_TXT, sep="\t", nrows=0)
    print("ChEMBL txt 열: %s" % list(header.columns))
    if "smiles" not in header.columns:
        raise SystemExit("'smiles' 열이 없음. 열 목록 확인 필요.")

    hit_s_all = set()
    hit_c_all = set()
    n_rows = 0
    n_fail = 0
    with mp.Pool(N_WORKERS, initializer=_init, initargs=(smi_set, scaf_set)) as pool:
        reader = pd.read_csv(CHEMBL_TXT, sep="\t", usecols=["smiles"], chunksize=CHUNK)
        for ci, chunk in enumerate(reader, 1):
            vals = chunk["smiles"].tolist()
            n_rows += len(vals)
            batches = [vals[i:i + BATCH] for i in range(0, len(vals), BATCH)]
            for hs, hc, f in pool.imap_unordered(_work, batches):
                hit_s_all |= hs
                hit_c_all |= hc
                n_fail += f
            print("  chunk %2d  누적 %d행  겹침 SMILES %d / 골격 %d  (%.1f분)"
                  % (ci, n_rows, len(hit_s_all), len(hit_c_all), (time.time() - t0) / 60))

    res = {
        "chembl_rows_read": n_rows,
        "chembl_parse_fail": n_fail,
        "gen_unique_smiles": len(smi_set),
        "gen_unique_scaffolds": len(scaf_set),
        "overlap_smiles": len(hit_s_all),
        "overlap_scaffolds": len(hit_c_all),
        "novel_smiles": len(smi_set) - len(hit_s_all),
        "novel_smiles_frac": (len(smi_set) - len(hit_s_all)) / max(1, len(smi_set)),
        "novel_scaffolds": len(scaf_set) - len(hit_c_all),
        "novel_scaffolds_frac": (len(scaf_set) - len(hit_c_all)) / max(1, len(scaf_set)),
        "reference": CHEMBL_TXT.name,
        "elapsed_min": round((time.time() - t0) / 60, 2),
    }
    pd.DataFrame([res]).to_csv(OUT / "novelty_vs_full_chembl.csv", index=False, encoding="utf-8-sig")
    with open(OUT / "novelty_vs_full_chembl.json", "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=2)
    if hit_c_all:
        pd.DataFrame({"overlapping_scaffold": sorted(hit_c_all)}).to_csv(
            OUT / "overlapping_scaffolds_full_chembl.csv", index=False, encoding="utf-8-sig")

    print("\nChEMBL 전량 %d행 (파싱 실패 %d)" % (n_rows, n_fail))
    print("신규 SMILES %d (%.1f%%) / 신규 골격 %d (%.1f%%)"
          % (res["novel_smiles"], 100 * res["novel_smiles_frac"],
             res["novel_scaffolds"], 100 * res["novel_scaffolds_frac"]))
    print("완료 %.1f분" % ((time.time() - t0) / 60))


if __name__ == "__main__":
    main()
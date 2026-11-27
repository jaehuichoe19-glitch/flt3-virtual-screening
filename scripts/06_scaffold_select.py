import os, time, json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

PARTS_DIR = Path("data/interim/library_filtered_parts")
SCAF_DIR  = Path("data/interim/scaffold_parts")
FINAL_DIR = Path("data/interim/library_reduced_parts")
OUT_DIR   = Path("experiment/03_library")
N_PER_SCAFFOLD = 3
BATCH = 5000

def scaffold_of(smi):
    try:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return None
        return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
    except Exception:
        return None

def batch_scaffolds(smis):
    return [scaffold_of(s) for s in smis]

if __name__ == "__main__":
    for d in (SCAF_DIR, FINAL_DIR, OUT_DIR):
        d.mkdir(parents=True, exist_ok=True)
    workers = max(1, (os.cpu_count() or 4) - 2)
    print(f"워커 {workers}개 사용 (CPU {os.cpu_count()})", flush=True)

    t0 = time.time()
    parts = sorted(PARTS_DIR.glob("part_*.parquet"))
    print(f"=== A) Murcko 골격 계산 — 조각 {len(parts)}개 ===", flush=True)

    with ProcessPoolExecutor(max_workers=workers) as ex:
        for k, pf in enumerate(parts, start=1):
            out = SCAF_DIR / pf.name
            if out.exists():
                print(f"[{k:3d}] 이미 있음, 건너뜀", flush=True)
                continue
            df = pd.read_parquet(pf, columns=["chembl_id", "smiles", "QED"])
            smis = df["smiles"].tolist()
            batches = [smis[i:i+BATCH] for i in range(0, len(smis), BATCH)]
            res = []
            for r in ex.map(batch_scaffolds, batches):
                res.extend(r)
            df["scaffold"] = res
            df.to_parquet(out, index=False)
            print(f"[{k:3d}] {len(df):,}개 완료  경과 {(time.time()-t0)/60:.1f}분", flush=True)

    print()
    print("=== B) 골격별 대표 선택 ===", flush=True)
    scaf = pd.concat([pd.read_parquet(p) for p in sorted(SCAF_DIR.glob("*.parquet"))],
                     ignore_index=True)
    n_in = len(scaf)

    bad = scaf["scaffold"].isna()
    n_fail = int(bad.sum())
    if n_fail:
        scaf.loc[bad, ["chembl_id", "smiles"]].to_csv(
            OUT_DIR / "failures_step3b_rdkit.csv", index=False, encoding="utf-8-sig")
    scaf = scaf.loc[~bad].copy()

    acy = scaf["scaffold"].fillna("") == ""
    n_acyclic = int(acy.sum())
    cyc = scaf.loc[~acy].copy()
    print(f"파싱 실패 {n_fail} / 고리 없는 분자 {n_acyclic:,} (전부 유지)")

    sizes = cyc.groupby("scaffold", sort=False).size()
    n_scaf = len(sizes)
    n_single = int((sizes == 1).sum())
    print(f"골격 {n_scaf:,}종 / 단일 골격 {n_single:,}종 / 최대 그룹 {int(sizes.max()):,}개")

    cyc["QED"] = pd.to_numeric(cyc["QED"], errors="coerce").fillna(-1.0)
    cyc = cyc.sort_values(["scaffold", "QED", "chembl_id"],
                          ascending=[True, False, True], kind="mergesort")
    sel = cyc.groupby("scaffold", sort=False).head(N_PER_SCAFFOLD)

    keep = pd.concat([sel[["chembl_id", "scaffold"]],
                      scaf.loc[acy, ["chembl_id", "scaffold"]]], ignore_index=True)
    n_keep = len(keep)
    print(f"대표 선택 후: {n_keep:,} (고리형 {len(sel):,} + 비고리 {n_acyclic:,})")

    print()
    print("=== C) 최종 라이브러리 저장 ===", flush=True)
    smap = dict(zip(keep["chembl_id"], keep["scaffold"]))
    kept_ids = set(smap)
    n_out = 0
    for k, pf in enumerate(parts, start=1):
        df = pd.read_parquet(pf)
        df = df.loc[df["chembl_id"].isin(kept_ids)].copy()
        if len(df):
            df["murcko_scaffold"] = df["chembl_id"].map(smap)
            df.to_parquet(FINAL_DIR / pf.name, index=False)
            n_out += len(df)
    print(f"저장 완료: {n_out:,}개 -> {FINAL_DIR}")

    hist = sizes.value_counts().sort_index()
    pd.DataFrame({"group_size": hist.index, "n_scaffolds": hist.values}).to_csv(
        OUT_DIR / "scaffold_group_sizes.csv", index=False, encoding="utf-8-sig")

    sel.head(1000).to_csv(OUT_DIR / "sample_selected_step3b.csv",
                          index=False, encoding="utf-8-sig")

    rows = [
        ("07_필터통과", n_in, "step3 결과"),
        ("08_RDKit파싱실패_제외", -n_fail, ""),
        ("09_고리없는분자_유지", n_acyclic, "골격 중복제거 대상 아님"),
        ("10_고리형_골격종수", n_scaf, f"단일 골격 {n_single:,}종"),
        ("11_골격당최대{}개_선택".format(N_PER_SCAFFOLD), len(sel), "QED 내림차순, 동점은 ID순"),
        ("12_최종라이브러리", n_out, "4단계 입력"),
    ]
    pd.DataFrame(rows, columns=["stage", "count", "note"]).to_csv(
        OUT_DIR / "counts_step3b.csv", index=False, encoding="utf-8-sig")

    (OUT_DIR / "run_metadata_step3b.json").write_text(json.dumps({
        "n_per_scaffold": N_PER_SCAFFOLD,
        "selection_rule": "QED desc, tie-break chembl_id asc (mergesort, 결정적)",
        "acyclic_policy": "keep_all",
        "workers": workers, "batch": BATCH,
        "elapsed_min": round((time.time()-t0)/60, 2),
        "rdkit": Chem.rdBase.rdkitVersion, "pandas": pd.__version__,
        "input_parts": str(PARTS_DIR), "output_parts": str(FINAL_DIR),
        "n_in": n_in, "n_out": n_out,
    }, ensure_ascii=False, indent=2), encoding="utf-8")

    print()
    print("=== 요약 ===")
    for s, c, n in rows:
        print(f"{s:30s} {c:>12,}  {n}")
    print(f"\n경과 {(time.time()-t0)/60:.1f}분")

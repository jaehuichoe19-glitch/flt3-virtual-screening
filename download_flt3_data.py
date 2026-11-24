"""Download and prepare ChEMBL FLT3 activity data.

This script deliberately performs only a target-level server query.  All
scientific filters are applied locally so a transient ChEMBL API error does
not result from an overly complex request.
"""

import time
from pathlib import Path

import pandas as pd
from chembl_webresource_client.new_client import new_client
from rdkit import Chem


TARGET = "CHEMBL1974"
BATCH_SIZE = 1000
MAX_RETRIES = 5
RETRY_DELAY_SECONDS = 10
RAW_PATH = Path("data/raw/flt3_chembl_raw.csv")
LABELED_PATH = Path("data/flt3_labeled.csv")
FIELDS = [
    "molecule_chembl_id",
    "canonical_smiles",
    "standard_type",
    "standard_relation",
    "standard_value",
    "standard_units",
    "pchembl_value",
    "assay_type",
    "assay_chembl_id",
    "target_organism",
]


def append_raw(rows: list[dict], write_header: bool) -> None:
    RAW_PATH.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=FIELDS).to_csv(
        RAW_PATH,
        mode="w" if write_header else "a",
        header=write_header,
        index=False,
    )


def fetch_in_batches() -> int:
    """Fetch target activities in resumable batches and return row count."""
    RAW_PATH.unlink(missing_ok=True)
    activities = new_client.activity.filter(target_chembl_id=TARGET).only(FIELDS)
    offset = 0
    total = 0
    first_batch = True

    while True:
        batch = None
        last_error = None
        for attempt in range(1, MAX_RETRIES + 1):
            try:
                batch = [dict(row) for row in activities[offset : offset + BATCH_SIZE]]
                break
            except Exception as error:  # network/API errors are retried
                last_error = error
                if attempt < MAX_RETRIES:
                    print(
                        f"API 오류: {offset:,}~{offset + BATCH_SIZE - 1:,}행, "
                        f"{attempt}/{MAX_RETRIES} 재시도 ({RETRY_DELAY_SECONDS}초 대기)"
                    )
                    time.sleep(RETRY_DELAY_SECONDS)

        if batch is None:
            print(f"재시도 실패. {offset:,}행에서 중단: {last_error}")
            print(f"현재까지 받은 {total:,}행은 {RAW_PATH}에 저장되어 있습니다.")
            break
        if not batch:
            print(f"수신 완료: 총 {total:,}행")
            break

        append_raw(batch, write_header=first_batch)
        first_batch = False
        total += len(batch)
        offset += len(batch)
        print(f"원본 저장: {total:,}행")
        if len(batch) < BATCH_SIZE:
            print(f"수신 완료: 총 {total:,}행")
            break

    return total


def filter_locally() -> pd.DataFrame:
    df = pd.read_csv(RAW_PATH, dtype=str, keep_default_na=False)
    print(f"필터링 전: {len(df):,}행")

    filters = [
        ("standard_type (IC50/Ki)", df["standard_type"].isin(["IC50", "Ki"])),
        ("standard_relation (=)", df["standard_relation"].eq("=")),
        ("standard_units (nM)", df["standard_units"].eq("nM")),
        ("assay_type (B/F)", df["assay_type"].isin(["B", "F"])),
        ("pchembl_value 존재", df["pchembl_value"].ne("")),
    ]
    for name, mask in filters:
        df = df.loc[mask].copy()
        print(f"{name} 적용 후: {len(df):,}행")
    df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")
    df = df.dropna(subset=["pchembl_value"])
    print(f"pchembl_value 숫자 변환 후: {len(df):,}행")
    return df


def prepare(df: pd.DataFrame) -> tuple[pd.DataFrame, int, int]:
    grouped: dict[str, list[float]] = {}
    invalid_smiles = 0
    valid_rows = 0
    for smiles, value in zip(df["canonical_smiles"], df["pchembl_value"]):
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            invalid_smiles += 1
            continue
        canonical = Chem.MolToSmiles(molecule, canonical=True)
        grouped.setdefault(canonical, []).append(float(value))
        valid_rows += 1

    duplicate_rows = valid_rows - len(grouped)
    labeled = pd.DataFrame(
        [
            {
                "canonical_smiles": smiles,
                "pchembl_value": pd.Series(values).median(),
                "label": int(pd.Series(values).median() >= 7),
            }
            for smiles, values in sorted(grouped.items())
        ]
    )
    return labeled, invalid_smiles, duplicate_rows


def main() -> None:
    fetch_in_batches()
    if not RAW_PATH.exists():
        print("저장된 원본 데이터가 없어 종료합니다.")
        return
    filtered = filter_locally()
    labeled, invalid, duplicates = prepare(filtered)
    print(f"invalid SMILES: {invalid:,}개")
    print(f"중복 행: {duplicates:,}개")
    print(f"중앙값 통합 후: {len(labeled):,}행")
    print(f"active(1): {int(labeled['label'].sum()) if len(labeled) else 0:,}개")
    print(f"inactive(0): {len(labeled) - int(labeled['label'].sum()) if len(labeled) else 0:,}개")
    LABELED_PATH.parent.mkdir(parents=True, exist_ok=True)
    labeled.to_csv(LABELED_PATH, index=False)
    print(f"저장 완료: {LABELED_PATH}")


if __name__ == "__main__":
    main()

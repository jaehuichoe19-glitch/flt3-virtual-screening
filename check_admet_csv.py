"""Memory-safe inspection of the distributed ADMET prediction CSV."""

from pathlib import Path

import pandas as pd


CSV_PATH = Path(r"C:\Users\DS\딥러닝\chembl_37_admet_ai_predictions.csv")
OUTPUT_PATH = Path("experiment/admet_csv_check.txt")
CHUNK_SIZE = 200_000


def find_column(columns, *names):
    by_lower = {str(column).strip().lower(): column for column in columns}
    for name in names:
        if name.lower() in by_lower:
            return by_lower[name.lower()]
    return None


def main():
    header = pd.read_csv(CSV_PATH, nrows=0)
    columns = list(header.columns)
    print("CSV 헤더:")
    print(", ".join(map(str, columns)))

    mw_col = find_column(columns, "molecular_weight", "MW", "mw")
    logp_col = find_column(columns, "logP", "logp", "cLogP", "clogp")
    hba_col = find_column(columns, "hydrogen_bond_acceptors")
    hbd_col = find_column(columns, "hydrogen_bond_donors")
    lipinski_col = find_column(columns, "Lipinski", "lipinski")
    metric_names = ["hERG", "AMES", "DILI", "Solubility_AqSolDB"]
    metric_cols = {name: find_column(columns, name) for name in metric_names}

    required = {
        "molecular_weight": mw_col,
        "logP": logp_col,
        "HBA": hba_col,
        "HBD": hbd_col,
        "Lipinski": lipinski_col,
        **metric_cols,
    }
    missing_required = [name for name, column in required.items() if column is None]
    if missing_required:
        raise RuntimeError(
            "필요한 열을 찾지 못했습니다. 실제 헤더를 확인하세요: "
            + ", ".join(missing_required)
        )
    print("필요한 열 확인 완료")

    # usecols callable keeps the read bounded to one chunk while still allowing
    # missing-value counts for every column in the file.
    total_rows = 0
    missing_counts = pd.Series(0, index=columns, dtype="int64")
    metric_values = {name: [] for name in metric_names}
    heavy_examples = []

    for chunk in pd.read_csv(
        CSV_PATH,
        usecols=lambda column: True,
        chunksize=CHUNK_SIZE,
        low_memory=True,
    ):
        total_rows += len(chunk)
        missing_counts = missing_counts.add(chunk.isna().sum(), fill_value=0)

        mw = pd.to_numeric(chunk[mw_col], errors="coerce")
        heavy = chunk.loc[mw > 500, [mw_col, logp_col, hba_col, hbd_col, lipinski_col]]
        if len(heavy_examples) < 10:
            heavy_examples.extend(heavy.to_dict("records")[: 10 - len(heavy_examples)])

        for name, column in metric_cols.items():
            metric_values[name].extend(
                pd.to_numeric(chunk[column], errors="coerce").dropna().tolist()
            )

    lines = [
        f"파일: {CSV_PATH}",
        "CSV 헤더: " + ", ".join(map(str, columns)),
        f"전체 행 수: {total_rows:,}",
        "",
        "[분자량 500 초과 샘플 10개]",
    ]
    for row in heavy_examples:
        lines.append(
            "MW={molecular_weight}, logP={logp}, HBA={hba}, HBD={hbd}, "
            "Lipinski={lipinski}".format(
                molecular_weight=row[mw_col],
                logp=row[logp_col],
                hba=row[hba_col],
                hbd=row[hbd_col],
                lipinski=row[lipinski_col],
            )
        )
    if heavy_examples:
        lipinski_numbers = pd.Series(
            pd.to_numeric(
                [row[lipinski_col] for row in heavy_examples], errors="coerce"
            )
        ).dropna()
        if len(lipinski_numbers) and lipinski_numbers.mean() > 2:
            interpretation = "위반 수로 해석하는 것이 타당합니다."
        else:
            interpretation = "충족 수로 해석하는 것이 타당합니다."
        lines.append(f"Lipinski 판별: {interpretation}")

    lines.append("")
    lines.append("[예측값 통계: 최소 / 최대 / 평균]")
    for name in metric_names:
        values = pd.Series(metric_values[name], dtype="float64")
        if values.empty:
            lines.append(f"{name}: 유효한 숫자값 없음")
        else:
            lines.append(
                f"{name}: {values.min():.6g} / {values.max():.6g} / "
                f"{values.mean():.6g}"
            )

    lines.append("")
    lines.append("[결측치가 있는 열]")
    for column, count in missing_counts[missing_counts > 0].items():
        lines.append(f"{column}: {int(count):,}")
    if not (missing_counts > 0).any():
        lines.append("없음")

    result = "\n".join(lines) + "\n"
    print(result, end="")
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT_PATH.write_text(result, encoding="utf-8")


if __name__ == "__main__":
    main()

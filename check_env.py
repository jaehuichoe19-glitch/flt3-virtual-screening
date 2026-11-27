from importlib.metadata import version, PackageNotFoundError
from pathlib import Path
import os

def sz(n):
    return f"{n/1e9:.2f} GB" if n >= 1e9 else f"{n/1e6:.1f} MB"

print("=== 패키지 ===")
for n in ["transformers","chemprop","torch","rdkit","scikit-learn","admet-ai","pandas"]:
    try:
        print(f"{n:15s} {version(n)}")
    except PackageNotFoundError:
        print(f"{n:15s} 없음")

print()
print("=== GPU ===")
try:
    import torch
    print("cuda 사용 가능:", torch.cuda.is_available())
    if torch.cuda.is_available():
        print("장치:", torch.cuda.get_device_name(0))
except Exception as e:
    print("torch 확인 실패:", e)

print()
print("=== ChemBERTa 캐시 ===")
roots = []
if os.environ.get("HF_HOME"):
    roots.append(Path(os.environ["HF_HOME"]) / "hub")
roots.append(Path.home() / ".cache" / "huggingface" / "hub")

found = False
for root in roots:
    if not root.exists():
        continue
    for d in root.glob("models--*hemBERTa*"):
        total = sum(f.stat().st_size for f in d.rglob("*") if f.is_file())
        print(f"있음: {d.name}  ({sz(total)})")
        print(f"  경로: {d}")
        found = True
if not found:
    print("없음 -> 2단계에서 받아야 함")
    for r in roots:
        print("  확인한 위치:", r)

print()
print("=== 데이터 파일 ===")
files = {
    "ADMET CSV":  Path(r"C:\Users\DS\딥러닝\chembl_37_admet_ai_predictions.csv"),
    "SMILES txt": Path(r"C:\Users\DS\딥러닝\01_데이터셋\chembl_37_id_smiles\chembl_37_id_smiles.txt"),
    "split csv":  Path("experiment/01_chembl/flt3_split.csv"),
}
for name, p in files.items():
    if p.exists():
        print(f"{name:11s} 있음  ({sz(p.stat().st_size)})")
    else:
        print(f"{name:11s} 없음  -> {p}")

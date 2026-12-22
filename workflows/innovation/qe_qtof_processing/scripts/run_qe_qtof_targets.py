# QE/QTOF batch extraction script: read the targets CSV, run process_spectra for each target, and write a summary JSON
import argparse
import json
import sys
from pathlib import Path

import pandas as pd
from pyteomics import mass


def to_bool(val: str) -> bool:
    return str(val).strip().lower() in {"1", "true", "yes", "y"}


def main() -> None:
    parser = argparse.ArgumentParser(description="Run QE/QTOF extraction for a targets table")
    parser.add_argument("--targets", required=True, help="CSV with file_name,name,formula,accession")
    parser.add_argument("--input-dir", required=True, help="Directory containing mzXML files")
    parser.add_argument("--output-dir", required=True, help="Directory for per-target outputs")
    parser.add_argument("--mode", required=True, choices=["negative", "positive"])
    parser.add_argument("--ppm-threshold", type=float, default=20.0)
    parser.add_argument("--similarity-threshold", type=float, default=0.95)
    parser.add_argument("--remove-noise", default="false")
    parser.add_argument("--is-ms1", default="true")
    parser.add_argument("--is-ms2", default="true")
    parser.add_argument("--summary", required=True, help="Summary JSON output path")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parents[4]
    sys.path.insert(0, str(repo_root))
    from data_processing.qe_qtof.process_data_qe import process_spectra

    targets = pd.read_csv(args.targets, dtype=str)
    columns = ["file_name", "name", "formula", "accession"]
    if targets.empty or targets[columns].isna().any().any():
        raise ValueError("Each target needs a file name, name, formula and accession.")
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_path = Path(args.summary)
    summary_path.parent.mkdir(parents=True, exist_ok=True)

    charge = -1 if args.mode == "negative" else 1
    status = "neg" if args.mode == "negative" else "pos"
    remove_noise = to_bool(args.remove_noise)
    is_ms1 = to_bool(args.is_ms1)
    is_ms2 = to_bool(args.is_ms2)
    if not (is_ms1 or is_ms2):
        raise ValueError("Enable at least one of is_ms1 and is_ms2.")

    results = []
    for _, row in targets.iterrows():
        file_name = str(row["file_name"])
        formula = str(row["formula"])
        target_mz = float(mass.calculate_mass(formula=formula, charge=charge))
        file_path = input_dir / file_name

        result = process_spectra(
            file_path=str(file_path),
            target_mz=target_mz,
            name=str(row["name"]),
            accession=str(row["accession"]),
            save_path=str(output_dir),
            remove_noise=remove_noise,
            ppm_threshold=args.ppm_threshold,
            similarity_threshold=args.similarity_threshold,
            status=status,
            is_ms1=is_ms1,
            is_ms2=is_ms2,
        )

        if is_ms1 and is_ms2:
            mz1, intensity1, mz2, intensity2, rt = result
        elif is_ms1:
            mz1, intensity1, rt = result
            mz2, intensity2 = [], []
        else:
            mz2, intensity2, rt = result
            mz1, intensity1 = [], []

        results.append(
            {
                "name": str(row["name"]),
                "accession": str(row["accession"]),
                "file_name": file_name,
                "formula": formula,
                "mode": args.mode,
                "target_mz": target_mz,
                "rt": float(rt) if pd.api.types.is_scalar(rt) else None,
                "ms1_scan": [(float(m), float(i)) for m, i in zip(mz1, intensity1, strict=True)],
                "ms2_scan": [(float(m), float(i)) for m, i in zip(mz2, intensity2, strict=True)],
            }
        )

    with summary_path.open("w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()

"""
Build the GOLDEN DB fragment collection from curated QE/QTOF scan exports.
"""

import json
import json_tricks
import os
from collections import defaultdict


def process(hmdb_info_path, endogenous_ids_path, mzcloud_path, qe_path, qtof_path, save_path):
    """
    Aggregate fragment m/z values from multiple curated sources.
    """
    with open(hmdb_info_path, "r", encoding="utf-8") as file:
        hmdb_info = json.load(file)

    endogenous = []
    if os.path.exists(endogenous_ids_path):
        with open(endogenous_ids_path, "r", encoding="utf-8") as file:
            for line in file:
                endogenous.append(line.strip().replace("\t", ""))

    ms2_data = defaultdict(list)

    def extend_from_scan_info(scan_dir):
        if not os.path.exists(scan_dir):
            return

        for filename in os.listdir(scan_dir):
            accession = filename.split("_")[0] if "_" in filename else filename.replace(".json", "")
            matches = [item for item in hmdb_info if accession in item["id"]]
            if len(matches) != 1:
                continue

            accession = matches[0]["id"][0]
            if accession not in endogenous:
                continue

            with open(os.path.join(scan_dir, filename), "r", encoding="utf-8") as file:
                data = json.load(file)
            mzs = [item[0] for item in data.get("ms1 scan", [])]
            mzs.extend(item[0] for item in data.get("ms2 scan", []))
            ms2_data[accession].extend(mzs)

    # mzcloud integration is intentionally left inactive here; this script
    # currently builds GOLDEN DB from the curated local QE/QTOF exports.
    _ = mzcloud_path
    extend_from_scan_info(qe_path)
    extend_from_scan_info(qtof_path)

    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    with open(save_path, "w", encoding="utf-8") as file:
        json_tricks.dump(ms2_data, file, indent=2)
    print(f"GOLDEN DB export completed. Output saved to {save_path}")


def main():
    import argparse
    import yaml

    parser = argparse.ArgumentParser(description="Build the GOLDEN DB fragment collection.")
    parser.add_argument("--config", type=str, help="Path to a YAML config file.")
    args = parser.parse_args()

    if args.config and os.path.exists(args.config):
        with open(args.config, "r", encoding="utf-8") as file:
            cfg = yaml.safe_load(file)
        process(
            hmdb_info_path=cfg.get("hmdb_info_path"),
            endogenous_ids_path=cfg.get("endogenous_ids_path"),
            mzcloud_path=cfg.get("mzcloud_neg_path"),
            qe_path=cfg.get("qe_scan_info_path"),
            qtof_path=cfg.get("qtof_scan_info_path"),
            save_path=os.path.join(cfg.get("save_path"), "golden_negative_ms2data.json"),
        )
    else:
        print("Please provide a valid --config argument.")


if __name__ == "__main__":
    main()

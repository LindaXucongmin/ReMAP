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

    with open(endogenous_ids_path, encoding="utf-8") as stream:
        endogenous = {line.strip().replace("\t", "") for line in stream}

    aliases = defaultdict(list)
    for entry in hmdb_info:
        for key in entry["id"]:
            aliases[key].append(entry["id"][0])

    ms2_data = defaultdict(list)

    def scans(path):
        if os.path.isdir(path):
            # Historical per-target exports have no mode field; check the archive path.
            if any(part.lower() in {"pos", "positive"} for part in os.path.normpath(path).split(os.sep)):
                raise ValueError(f"Expected a negative-mode scan directory, got {path}")
            for filename in sorted(os.listdir(path)):
                if filename.endswith(".json"):
                    with open(os.path.join(path, filename), encoding="utf-8") as stream:
                        yield filename[:-5], json.load(stream)
        else:
            with open(path, encoding="utf-8") as stream:
                for entry in json.load(stream):
                    if not entry.get("mode"):
                        raise ValueError(f"Missing mode in {path}; regenerate the QE/QTOF summary with mode=negative")
                    yield entry.get("accession") or entry["Accession"], entry

    # As in the original directory importer, either scan can provide peaks.
    for source in (qe_path, qtof_path):
        if not source:
            continue
        for key, entry in scans(source):
            if entry.get("mode", "negative") not in ("neg", "negative"):
                raise ValueError(f"GOLDEN requires negative-mode spectra: {source}, {key}, mode={entry['mode']}")
            matches = aliases.get(key.split("_")[0], [])
            if len(matches) != 1 or matches[0] not in endogenous:
                continue
            ms1 = entry.get("ms1 scan", entry.get("ms1_scan")) or []
            ms2 = entry.get("ms2 scan", entry.get("ms2_scan")) or []
            if ms1 or ms2:
                ms2_data[matches[0]].extend(float(pair[0]) for pair in ms1 + ms2)

    if not ms2_data:
        raise ValueError("No nonempty scans matched the supplied metadata and ID list.")
    os.makedirs(os.path.dirname(save_path) or ".", exist_ok=True)
    with open(save_path, "w", encoding="utf-8") as file:
        json_tricks.dump(ms2_data, file, indent=2)
    print(f"GOLDEN DB export completed. Output saved to {save_path}")


def main():
    import argparse
    import yaml

    parser = argparse.ArgumentParser(description="Build the GOLDEN DB fragment collection.")
    parser.add_argument("--config", required=True, type=str, help="Path to a YAML config file.")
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
        parser.error(f"Configuration file not found: {args.config}")


if __name__ == "__main__":
    main()

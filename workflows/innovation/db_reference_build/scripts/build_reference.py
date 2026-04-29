# Reference-network build script: read workflow config.yaml, then call DbMiner to integrate databases and build the reference network
import argparse
import sys
from pathlib import Path

import yaml


def build_config(cfg: dict, category: str) -> dict:
    db_names = list(cfg["db_names"])
    all_paths = [cfg["path_templates"][name].format(category=category) for name in db_names]

    if category in cfg.get("golden_categories", []):
        if "GOLDEN" not in db_names:
            db_names.append("GOLDEN")
            all_paths.append(cfg["path_templates"]["GOLDEN"].format(category=category))

    return {
        "ppm_threshold": cfg["ppm_threshold"],
        "min_db_num": cfg["min_db_num"],
        "integrate_db": True,
        "ionization_mode": cfg["ionization_mode"],
        "peak_pick_params": cfg["peak_pick_params"],
        "all_paths": all_paths,
        "db_names": db_names,
        "golden_db": cfg.get("golden_db", []),
        "common_db": cfg.get("common_db", []),
        "hmdb_data_path": cfg["hmdb_data_path"],
        "save_path": cfg["save_path"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Build reference network with DbMiner")
    parser.add_argument("--config", required=True, help="Path to workflow config.yaml")
    parser.add_argument("--category", required=True, help="Category name to process")
    args = parser.parse_args()

    cfg_path = Path(args.config).resolve()
    with cfg_path.open("r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    repo_root = Path(__file__).resolve().parents[4]
    if str(repo_root) not in sys.path:
        sys.path.insert(0, str(repo_root))

    from metabolite_db.datasource_integration.DBIntegrateProcess import DbMiner

    dbminer_cfg = build_config(cfg, args.category)
    Path(dbminer_cfg["save_path"]).mkdir(parents=True, exist_ok=True)
    miner = DbMiner(config=dbminer_cfg, category=args.category)
    miner.process()


if __name__ == "__main__":
    main()

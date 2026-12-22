"""
Extract HMDB metadata into lightweight JSON files used by the project.
"""

import json_tricks
import os
import re
from tqdm import tqdm


def process(hmdb_xml_path, endogenous_ids_path, save_dir):
    """
    Parse HMDB XML metadata and save full/endogenous/non-endogenous subsets.
    """
    endogenous = set()
    if endogenous_ids_path and os.path.exists(endogenous_ids_path):
        with open(endogenous_ids_path, "r", encoding="utf-8") as file:
            for line in file:
                endogenous.add(line.strip().replace("\t", "")[:11])
    else:
        print("Warning: endogenous ID list was not found.")

    all_data = []
    endogenous_data = []
    nonendogenous_data = []

    if not os.path.exists(hmdb_xml_path):
        raise FileNotFoundError(hmdb_xml_path)

    with open(hmdb_xml_path, "r", encoding="utf-8") as file:
        inside_metabolite = False
        metabolite_data = []

        for line in tqdm(file):
            line_strip = line.strip()
            if re.match(r"<metabolite(?:\s|>)", line_strip):
                inside_metabolite = True
                metabolite_data = [line]
                continue

            if line_strip.startswith("</metabolite>"):
                inside_metabolite = False
                metabolite_data.append(line)
                metabolite_block = "".join(metabolite_data)

                name = None
                if "<name>" in metabolite_block:
                    name_start = metabolite_block.find("<name>") + len("<name>")
                    name_end = metabolite_block.find("</name>", name_start)
                    name = metabolite_block[name_start:name_end]

                formula = None
                if "<chemical_formula>" in metabolite_block:
                    formula_start = metabolite_block.find("<chemical_formula>") + len("<chemical_formula>")
                    formula_end = metabolite_block.find("</chemical_formula>", formula_start)
                    formula = metabolite_block[formula_start:formula_end].strip()

                inchi_value = None
                if "<inchi>" in metabolite_block:
                    inchi_start = metabolite_block.find("<inchi>") + len("<inchi>")
                    inchi_end = metabolite_block.find("</inchi>", inchi_start)
                    inchi_value = metabolite_block[inchi_start:inchi_end].strip()

                inchikey_value = None
                if "<inchikey>" in metabolite_block:
                    inchikey_start = metabolite_block.find("<inchikey>") + len("<inchikey>")
                    inchikey_end = metabolite_block.find("</inchikey>", inchikey_start)
                    inchikey_value = metabolite_block[inchikey_start:inchikey_end].strip()

                iupac_name = None
                if "<iupac_name>" in metabolite_block:
                    iupac_start = metabolite_block.find("<iupac_name>") + len("<iupac_name>")
                    iupac_end = metabolite_block.find("</iupac_name>", iupac_start)
                    iupac_name = metabolite_block[iupac_start:iupac_end].strip()

                traditional_iupac = None
                if "<traditional_iupac>" in metabolite_block:
                    traditional_start = metabolite_block.find("<traditional_iupac>") + len("<traditional_iupac>")
                    traditional_end = metabolite_block.find("</traditional_iupac>", traditional_start)
                    traditional_iupac = metabolite_block[traditional_start:traditional_end].strip()

                synonyms_list = []
                if "<synonyms>" in metabolite_block:
                    synonym_block = re.search(r"<synonyms>(.*?)</synonyms>", metabolite_block, re.S)
                    if synonym_block:
                        synonyms_list = re.findall(r"<synonym>(.*?)</synonym>", synonym_block.group(1))

                possible_ids = re.findall(r"<accession>(.*?)</accession>", metabolite_block)
                possible_ids = [item.strip()[:11] for item in possible_ids if len(item.strip()) >= 11]

                if formula and "[" not in formula and "(" not in formula:
                    all_names = list(dict.fromkeys([name, iupac_name, traditional_iupac] + synonyms_list))
                    all_names = [item for item in all_names if item]

                    entry = {
                        "id": possible_ids,
                        "name": all_names,
                        "formula": formula,
                        "inchi": inchi_value,
                        "inchikey": inchikey_value,
                    }

                    is_endo = any(item in endogenous for item in possible_ids)
                    is_non_endo = any(item not in endogenous for item in possible_ids)

                    if is_endo:
                        endogenous_data.append(entry)
                    if is_non_endo:
                        nonendogenous_data.append(entry)
                    all_data.append(entry)
                continue

            if inside_metabolite:
                metabolite_data.append(line)

    os.makedirs(save_dir, exist_ok=True)
    with open(os.path.join(save_dir, "hmdb_all_info.json"), "w", encoding="utf-8") as file:
        json_tricks.dump(all_data, file, ensure_ascii=False, indent=2)
    with open(os.path.join(save_dir, "endogenous_hmdb_all_info.json"), "w", encoding="utf-8") as file:
        json_tricks.dump(endogenous_data, file, ensure_ascii=False, indent=2)
    with open(os.path.join(save_dir, "nonendogenous_hmdb_all_info.json"), "w", encoding="utf-8") as file:
        json_tricks.dump(nonendogenous_data, file, ensure_ascii=False, indent=2)
    print(f"Metadata extraction completed. Outputs saved to {save_dir}")


def main():
    import argparse
    import yaml

    parser = argparse.ArgumentParser(description="Extract HMDB metadata into JSON files.")
    parser.add_argument("--config", required=True, type=str, help="Path to a YAML config file.")
    args = parser.parse_args()

    if args.config and os.path.exists(args.config):
        with open(args.config, "r", encoding="utf-8") as file:
            cfg = yaml.safe_load(file)
        process(
            hmdb_xml_path=cfg.get("hmdb_xml_path"),
            endogenous_ids_path=cfg.get("endogenous_ids_path"),
            save_dir=cfg.get("save_path"),
        )
    else:
        parser.error(f"Configuration file not found: {args.config}")


if __name__ == "__main__":
    main()

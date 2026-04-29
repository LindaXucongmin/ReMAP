'''
Collect HMDB MS2 spectra and map them to HMDB metabolite IDs.
'''


import numpy as np
import os
import json
import json_tricks
from pyteomics import mass
from tqdm import tqdm


def process(
        hmdb_data_path,
        category,
        category_name,
        raw_data_path,
        save_path,
        ppm_threshold=20,
        min_num_after_point=3,
        filter_category=True,
        
):
  
    with open(hmdb_data_path, 'r', encoding="utf-8") as file:
        hmdb_data = json.load(file)

    path = raw_data_path
    all_data = []
    negative_data, positive_data = {}, {}
    nega_num, pos_num = 0, 0

    all_accessions = []
    accession_num = 0
    positive_num, negative_num = 0, 0  # Track how many metabolites pass filtering in positive and negative ion mode
    for file in tqdm(os.listdir(path)):
        status = None
        hmdb_id = None
        mzs = []
        intensities = []
        with open(os.path.join(path, file), 'r', encoding='utf-8') as f:
            for line in f:
                line = line.strip()
                if line.startswith("<ionization-mode>"):
                    status = line.replace("<ionization-mode>", "").replace("</ionization-mode>", "").lower()

                elif line.startswith("<database-id>"):
                    accession = line.replace("<database-id>", "").replace("</database-id>", "")
                    if len(accession) == 11:
                        hmdb_id = accession

                elif line.startswith("<mass-charge>"):
                    mz = float(line.replace("<mass-charge>", "").replace("</mass-charge>", ""))

                elif line.startswith("<intensity>"):
                    intensity = float(line.replace("<intensity>", "").replace("</intensity>", ""))

                elif "</ms-ms-peak>" in line:
                    if "." in str(mz) and len(str(mz).split(".")[1]) >= min_num_after_point and not str(mz).split(".")[1].endswith("0"):
                        mzs.append(mz)
                        intensities.append(intensity)

        if intensities and status in ["positive", "negative"]:
            # Compute precursor_mz
            matchs = [d for d in hmdb_data if hmdb_id in d["id"]]
            if matchs:
                accessions = matchs[0]["id"]
                go_on_process = True
                if filter_category:
                    is_category = [a for a in accessions if a in category]  # Keep only metabolites in the requested category
                    if not is_category: go_on_process = False
                accession = accessions[0]
                formula = matchs[0]["formula"]
                if "(" not in formula and "[" not in formula:
                    if status == "negative":
                        precursor_mz = mass.calculate_mass(formula, charge=-1)
                    else:
                        precursor_mz = mass.calculate_mass(formula, charge=1)
                else:
                    precursor_mz = None

                if precursor_mz and go_on_process:
                    mzs = np.array(mzs)
                    intensities = np.array(intensities)
                    
                    # ppm = |measured - reference| / reference * 1e6
                    ppm_mask = (np.abs(mzs - precursor_mz) / precursor_mz * 1e6 > ppm_threshold) & (mzs <= precursor_mz)
                    if np.any(ppm_mask > 0):
                        mzs, intensities = mzs[ppm_mask], intensities[ppm_mask]
                        intensities = (intensities / np.max(intensities)) * 100

                        if mzs.size > 0:
                            all_data.append({
                                'accession': accession,  # Keep only the first ID
                                'status': status,
                                'spectrum': [list(mzs), list(intensities)]})
                            
                            if "neg" in status:
                                if accession not in negative_data:
                                    nega_num = 1
                                    negative_data[accession] = [list(mzs), list(intensities)]
                                else:
                                    nega_num = nega_num + 1
                                    negative_data[accession+f'_{nega_num}'] = [list(mzs), list(intensities)]
                            else:
                                if accession not in positive_data:
                                    pos_num = 1
                                    positive_data[accession] = [list(mzs), list(intensities)]
                                else:
                                    pos_num = pos_num + 1
                                    positive_data[accession+f"_{pos_num}"] = [list(mzs), list(intensities)]

                            
                            if accession not in all_accessions:
                                all_accessions.append(accession)
                                if status == "positive":
                                    positive_num += 1
                                if status == "negative":
                                    negative_num += 1
                                accession_num += 1

    print(f"Filtered HMDB data yielded MS2 spectra for {accession_num} metabolites in total.")
    print(f"Among them, {positive_num} metabolites are in positive mode and {negative_num} metabolites are in negative mode.")

    with open(f'{save_path}/hmdb_{category_name}_ms2_data.json', 'w') as file:
        json_tricks.dump(all_data, file, indent=4)

    with open(f'{save_path}/hmdb_{category_name}_negative_ms2_data.json', 'w') as file:
        json_tricks.dump(negative_data, file, indent=4)

    with open(f'{save_path}/hmdb_{category_name}_positive_ms2_data.json', 'w') as file:
        json_tricks.dump(positive_data, file, indent=4)


def main():
    """Configuration-based entry point."""
    import argparse
    import yaml

    parser = argparse.ArgumentParser(description="HMDB MS2 data processing utility")
    parser.add_argument("--config", type=str, help="Path to the YAML configuration file")
    args = parser.parse_args()

    if args.config and os.path.exists(args.config):
        with open(args.config, "r", encoding="utf-8") as f:
            cfg = yaml.safe_load(f)

        # Load the category mapping
        category_map_path = cfg.get("category_map_path")
        if category_map_path and os.path.exists(category_map_path):
            with open(category_map_path, "r", encoding="utf-8") as f:
                data_dict = json.load(f)
        else:
            print("Warning: category mapping file was not found, so category filtering cannot proceed.")
            return

        for category_name, category_ids in data_dict.items():
            print(f"Now processing HMDB MS2 fragments for category: {category_name}")
            process(
                hmdb_data_path=cfg.get("hmdb_info_path"),
                category=category_ids,
                category_name=category_name,
                raw_data_path=cfg.get("raw_spectra_path"),
                save_path=cfg.get("save_path"),
                ppm_threshold=cfg.get("ppm_threshold", 20),
                min_num_after_point=cfg.get("min_num_after_point", 3),
                filter_category=cfg.get("filter_category", True),
            )
    else:
        print("Please provide a valid --config argument.")


if __name__ == "__main__":
    main()

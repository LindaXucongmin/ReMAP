'''
Collect GNPS MS2 spectra and map them to HMDB metabolite IDs.
'''

from pyteomics import mass
import numpy as np
import json_tricks
from collections import Counter
import json
import os

from tqdm import tqdm


# Preprocess a peak list against the precursor m/z
def process_peak_data(mzs, 
                      intensities, 
                      precursor_mz, 
                      ppm_threshold=20):
    # ppm = |measured - reference| / reference * 1e6
    ppm_mask = (np.abs(mzs - precursor_mz) / precursor_mz * 1e6 > ppm_threshold) & (mzs <= precursor_mz)
    if ppm_mask.any():
        mzs, intensities = mzs[ppm_mask], intensities[ppm_mask]
        intensities = (intensities / np.max(intensities)) * 100
    return mzs, intensities


def process(
        hmdb_data_path,
        category_name,
        category,
        raw_data_path,
        save_path, 
        
        smile_to_inchikey_path, 
        ppm_threshold=20,
        min_num_after_point=3,
        filter_category=True,
):
    # Load the SMILES-to-InChIKey mapping
    with open(smile_to_inchikey_path, 'r') as file:
        smiles_to_inchikey = json.load(file)

    with open(hmdb_data_path, "r", encoding="utf-8") as file:
        hmdb_data = json.load(file)

    # Precompute lookup structures to avoid repeated work
    hmdb_index = {}
    for x in hmdb_data:
        for key in (x.get("inchi"), x.get("inchikey")):
            if key:
                hmdb_index.setdefault(key.lower(), x)

    category_set = set(category)
    mass_cache = {}  # Cache mass-calculation results

    # Initialize containers
    all_data = []
    negative_data, positive_data = {}, {}
    scan_counts = Counter()

    all_accessions = set()
    accession_num = 0
    positive_num, negative_num = 0, 0  # Track how many metabolites pass filtering in positive and negative ion mode

    positive_addcut_list = ['M+H', '[M+H]', '[M+H]+', 'M+H]']
    negative_addcut_list = ['M-H', 'M-H-', '[M-H]', '[M-H]-', 'M-H1']

    status = adduct = inchi = smiles = None
    mzs, intensities = [], []
    with open(raw_data_path, encoding="utf-8") as f:
        for line in tqdm(f):
            line = line.strip()
            if not line:
                continue
            if line == "BEGIN IONS":
                status = adduct = inchi = smiles = None
                mzs, intensities = [], []
            elif line.startswith("IONMODE="):
                status = line.split("=", 1)[1].lower()
            elif line.startswith("NAME="):
                adduct = line.split()[-1].split("=")[-1]
            elif line.startswith("INCHI="):
                inchi = line.split("=", 1)[1]
            elif line.startswith("SMILES="):
                smiles = line.split("=", 1)[1]
            elif line[0].isdigit():
                parts = line.split()
                mzs.append(float(parts[0]))
                intensities.append(float(parts[1]))
            elif line == "END IONS":
                allowed = {"negative": negative_addcut_list, "positive": positive_addcut_list}
                if adduct not in allowed.get(status, []):
                    continue
                nums = np.array([len(str(mz).split(".")[1]) for mz in mzs if "." in str(mz)])

                # Skip the record if no valid InChI is available or the value is 'N/A'
                if inchi and "N/A" not in inchi:
                    match = hmdb_index.get(inchi.lower())
                else:
                    match = None
                    if smiles in smiles_to_inchikey.keys():
                        inchikey = smiles_to_inchikey[smiles]
                        match = hmdb_index.get(inchikey.lower())
                        # if match:print(smiles)

                if match:
                    formula = match["formula"]
                    accessions = match["id"]
                    go_on_process = True
                    if filter_category:
                        is_category = [a for a in accessions if a in category_set]
                        if not is_category: go_on_process = False

                    # Reuse cached precursor calculations when possible
                    precursor_mz = None
                    if go_on_process and "]" not in formula and "(" not in formula:
                        key = (formula, -1 if status == "negative" else 1)
                        if key not in mass_cache:
                            mass_cache[key] = mass.calculate_mass(formula, charge=key[1])
                        precursor_mz = mass_cache[key]

                    if precursor_mz and np.any(nums >= min_num_after_point):
                        accession = accessions[0]  # Keep only the first ID
                        mzs, intensities = process_peak_data(np.array(mzs), np.array(intensities), precursor_mz, ppm_threshold=ppm_threshold)

                        # Save the processed data
                        if mzs.size > 0:
                            all_data.append({
                                'accession': accessions[0],  # Keep only the first ID
                                'status': status,
                                'spectrum': [list(mzs), list(intensities)]})
                            
                            spectra = negative_data if status == "negative" else positive_data
                            scan_counts[status, accession] += 1
                            number = scan_counts[status, accession]
                            key = accession if number == 1 else f"{accession}_{number}"
                            spectra[key] = [list(mzs), list(intensities)]
                            

                            # Track unique accessions
                            if accession not in all_accessions:
                                all_accessions.add(accession)
                                if status == "positive":
                                    positive_num += 1
                                if status == "negative":
                                    negative_num += 1
                                accession_num += 1

    
    print(f"Filtered GNPS data yielded MS2 spectra for {accession_num} metabolites in total.")
    print(f"Among them, {positive_num} metabolites are in positive mode and {negative_num} metabolites are in negative mode.")

    with open(f'{save_path}/gnps_{category_name}_ms2_data.json', 'w') as file:
        json_tricks.dump(all_data, file, indent=4)

    with open(f'{save_path}/gnps_{category_name}_negative_ms2_data.json', 'w') as file:
        json_tricks.dump(negative_data, file, indent=4)

    with open(f'{save_path}/gnps_{category_name}_positive_ms2_data.json', 'w') as file:
        json_tricks.dump(positive_data, file, indent=4)



def main():
    """Configuration-based entry point."""
    import argparse
    import yaml

    parser = argparse.ArgumentParser(description="GNPS MS2 data processing utility")
    parser.add_argument("--config", required=True, type=str, help="Path to the YAML configuration file")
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
            raise FileNotFoundError(f"Category mapping missing: {category_map_path}")

        os.makedirs(cfg["save_path"], exist_ok=True)
        for category_name, category_ids in data_dict.items():
            print(f"Now processing GNPS MS2 fragments for category: {category_name}")
            process(
                hmdb_data_path=cfg.get("hmdb_info_path"),
                category=category_ids,
                category_name=category_name,
                smile_to_inchikey_path=cfg.get("gnps_smiles_to_inchikey_path"),
                raw_data_path=cfg.get("gnps_raw_mgf_path"),
                save_path=cfg.get("save_path"),
                ppm_threshold=cfg.get("ppm_threshold", 20),
                min_num_after_point=cfg.get("min_num_after_point", 3),
                filter_category=cfg.get("filter_category", True),
            )
    else:
        parser.error(f"Configuration file not found: {args.config}")


if __name__ == "__main__":
    main()

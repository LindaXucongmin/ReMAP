'''
Collect MONA MS2 spectra and map them to HMDB metabolite IDs.
'''

import json
import json_tricks
import os
import numpy as np
from pyteomics import mass

from tqdm import tqdm


# Decode the spectrum string into m/z and intensity arrays
def decode_spectrum(spectrum, precursor_mz, ppm_threshold=20):
    spectrum = spectrum.split()
    mzs = [float(s.split(":")[0]) for s in spectrum]
    intensities = [float(s.split(":")[1]) for s in spectrum]
    mzs, intensities = np.array(mzs), np.array(intensities)
    # ppm = |measured - reference| / reference * 1e6
    ppm_mask = (np.abs(mzs - precursor_mz) / precursor_mz * 1e6 > ppm_threshold) & (mzs <= precursor_mz)
    intensities = intensities[ppm_mask]
    mzs = mzs[ppm_mask]
    if mzs.size > 0:
        intensities = (intensities / np.max(intensities)) * 100
    return mzs, intensities


def process(
            hmdb_data_path,   # Path to the file storing all HMDB metabolite metadata
            # category_path,   # Path to the list of metabolite IDs to keep for a given category
            category,
            category_name,
            raw_data_path,   # Path to the MONA raw data
            save_path,   # Output path for MS2 data
            ppm_threshold=20,  # PPM threshold
            min_num_after_point=3,
            filter_category=True,  # Whether to filter for a specific metabolite category (for example endogenous, exogenous, drug, bacterial, etc.)
            ):
    with open(hmdb_data_path, 'r', encoding='utf-8') as file:
        hmdb_data = json.load(file)

    path = raw_data_path

    all_data = []  # Store each spectrum that passes filtering
    negative_data = {}
    positive_data = {}
    nega_num, pos_num = 0, 0

    all_accessions = []  # Store metabolite IDs that pass filtering
    accession_num = 0  # Count how many metabolite IDs pass filtering
    positive_num, negative_num = 0, 0  # Track how many metabolites pass filtering in positive and negative ion mode

    # Criterion 1: at least one m/z value has three digits after the decimal point
    # Criterion 2: if the spectrum contains many m/z values, retain the filtered peaks as MS2 fragments
    # Criterion 3: the metabolite has an InChIKey that can be matched in HMDB
    # Criterion 4: ionization mode is present and can be classified as positive or negative
    # Criterion 5: precursor type must be "[M-H]-" or "[M+H]+"
    # Criterion 6: optionally restrict to the requested metabolite category
    positive_precursor_types = ["[M+H]+", 'M+H', '[M+H]', '(M+H)+']
    negative_precursor_types = ["M-H", "[M-H]-", '[M-H]1-', '[M-H]']

    for file in tqdm(os.listdir(path)):
        inchi = ''  # InChIKey is a unique structural identifier used to determine whether two entries refer to the same metabolite
        skip_file = False  

        with open(os.path.join(path, file), 'r') as f:
            content = f.read()
            if not content.strip():
                continue

            data = json.loads(content)
            meta_data = data['metaData']
            for meta in meta_data:
                if meta["name"] == "ionization mode":
                    status = meta["value"].lower()
                    if status.lower() not in ["positive", "negative"]:
                        skip_file = True
                        break
                if meta["name"] == "precursor type":
                    if status.lower() == "negative":
                        if meta["value"] not in negative_precursor_types:
                            skip_file = True
                            break
                    if status.lower() == "positive":
                        if meta["value"] not in positive_precursor_types:
                            skip_file = True
                            break
            if skip_file:
                continue

            spectrum = data['spectrum']  # Read the spectrum payload
            if "inchiKey" in data["compound"][0].keys():
                inchi = data["compound"][0]["inchiKey"]
                inchi = inchi.strip()
            else:
                for meta in data["compound"][0]["metaData"]:
                    if meta["name"] == "InChIKey":
                        inchi = meta["value"]
                        inchi = inchi.strip()

            if not inchi or inchi == '':  # Skip this entry if no InChIKey is available
                continue

            mzs = []  # Store all m/z values in the spectrum
            for string in spectrum.split():
                mzs.append(string.split(":")[0])
            # Count the number of decimal places in each m/z value (values like 1.300 do not count)
            nums = np.array([len(s.split(".")[1]) for s in mzs if "." in s and not s.split(".")[1].endswith("0")])
            if not np.any(nums >= min_num_after_point):  # At least one m/z value must satisfy the decimal-place requirement
                continue
            
            # Check whether this compound can be matched in HMDB
            matches = [d for d in hmdb_data if inchi.lower() == d["inchikey"].lower()]
            if not matches:  
                continue

            # If the InChIKey matches a metabolite entry in HMDB
            accessions = matches[0]["id"]
            accessions = [accession.strip().replace("\n", "")[:11] for accession in accessions]

            go_on_process = True
            if filter_category:  # Apply category filtering if requested
                is_category = [a for a in accessions if a in category]  
                if not is_category:
                    go_on_process = False
            if not go_on_process:
                continue

            formula = matches[0]["formula"]
            if "(" in formula or "[" in formula: continue  # Skip invalid formulas

            annotation = data["annotations"]   # Annotation payload from the data source
            if status == "negative":
                precursor_mz = mass.calculate_mass(formula, charge=-1)
            else:
                precursor_mz = mass.calculate_mass(formula, charge=1)
            
            mzs, intensities = decode_spectrum(spectrum, precursor_mz, ppm_threshold=ppm_threshold)
            order = np.argsort(mzs)  # Sort m/z values in ascending order
            mzs, intensities = mzs[order], intensities[order]
            if mzs.size <= 0: continue

            all_data.append({
                'accession': accessions[0],  # One metabolite may map to multiple IDs; keep only the first
                'inchikey': inchi,  # InChIKey metadata
                'status': status,  # Positive or negative ion mode
                'spectrum': [list(mzs), list(intensities)],  # Spectrum payload (m/z and intensity only)
                'annotation': annotation  # Keep source annotations when fragment-level notes are available
                })
            
            if "neg" in status:
                if accessions[0] not in negative_data:
                    nega_num = 1
                    negative_data[accessions[0]] = [list(mzs), list(intensities)]
                else:
                    nega_num = nega_num + 1
                    negative_data[accessions[0]+f"_{nega_num}"] = [list(mzs), list(intensities)]
            else:
                if accessions[0] not in positive_data:
                    pos_num = 1
                    positive_data[accessions[0]] = [list(mzs), list(intensities)]
                else:
                    pos_num = pos_num + 1
                    positive_data[accessions[0]+f"_{pos_num}"] = [list(mzs), list(intensities)]

                
            if accessions[0] not in all_accessions:  # Count how many unique metabolites were found
                all_accessions.append(accessions[0])
                if status == "positive":
                    positive_num += 1
                if status == "negative":
                    negative_num += 1
                accession_num = accession_num + 1


    print(f"Filtered MONA data yielded MS2 spectra for {accession_num} metabolites in total.")
    print(f"Among them, {positive_num} metabolites are in positive mode and {negative_num} metabolites are in negative mode.")
                                    
    # Save the MS2 data
    with open(f'{save_path}/mona_{category_name}_ms2_data.json', 'w') as file:
        json_tricks.dump(all_data, file, indent=4)

    with open(f'{save_path}/mona_{category_name}_negative_ms2_data.json', 'w') as file:
        json_tricks.dump(negative_data, file, indent=4)

    with open(f'{save_path}/mona_{category_name}_positive_ms2_data.json', 'w') as file:
        json_tricks.dump(positive_data, file, indent=4)


def main():
    """Configuration-based entry point."""
    import argparse
    import yaml

    parser = argparse.ArgumentParser(description="MONA MS2 data processing utility")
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
            print(f"Now processing MONA MS2 fragments for category: {category_name}")
            process(
                hmdb_data_path=cfg.get("hmdb_info_path"),
                category=category_ids,
                category_name=category_name,
                raw_data_path=cfg.get("mona_raw_path"),
                save_path=cfg.get("save_path"),
                ppm_threshold=cfg.get("ppm_threshold", 20),
                min_num_after_point=cfg.get("min_num_after_point", 3),
                filter_category=cfg.get("filter_category", True),
            )
    else:
        print("Please provide a valid --config argument.")


if __name__ == "__main__":
    main()

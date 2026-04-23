# Batch validation script for QE standards: load the standards table, run process_spectra for each standard, and compare MS1/MS2 spectra.
import os
import pandas as pd
from pyteomics import mass
import json_tricks
from matchms import Spectrum
from matchms.similarity import CosineHungarian
from process_data_qe import process_spectra
import numpy as np


target_ids = ['A']
found_ids = []

status = "neg"
data = pd.read_excel("./qe_info.xlsx")
files = data['group'].tolist()
names = data['name'].tolist()
formulas = data['formula'].tolist()
ids = data['accession'].tolist()

print('go')

all_data = []  # Standards with both MS1 and MS2 fragments extracted successfully
no_full_scan = []  # Standards with no MS1 fragments detected in the full scan
no_ms2_scan = []  # Standards with no MS2 fragments
for i in range(len(files)):
    file = files[i]
    name = names[i]
    formula = formulas[i]
    accession = ids[i]
    file_name = file.replace("_", "").upper() + f"_{status}.mzXML"
    file_path = os.path.join(fr"./datasets/qe_std/{status}", file_name)
    if status == "neg":
        mz = mass.calculate_mass(formula, charge=-1)
    else:
        mz = mass.calculate_mass(formula, charge=1)
   
    if accession not in target_ids:
        if accession not in found_ids:
            accession = accession
            found_ids.append(accession)
        else:
            accession = accession + "_2"
        result = process_spectra(
            file_path,
            mz,
            name,
            accession,
            save_path='last_qe_result',
            ppm_threshold=20,
            remove_noise=False,
            similarity_threshold=0.95,
            is_ms1=True,
            is_ms2=True)
        print(accession)

        # process_spectra returns: (MS1 fragment m/z, MS1 fragment intensity, MS2 fragment m/z, MS2 fragment intensity, chromatographic apex RT)
        mz1, intensity1, mz2, intensity2, rt = result
        mz_intensity1 = [(mz1[i], intensity1[i]) for i in range(len(mz1))]
        mz_intensity2 = [(mz2[i], intensity2[i]) for i in range(len(mz2))]
        path = fr"./last_qe_result/{status}/ms1/compare_scan_png"
        os.makedirs(path, exist_ok=True)

        if len(mz1) == 0:
            no_full_scan.append({
                "Name": name,
                "Accession": accession,
                "precursor mz": mz,
                "rt": rt,
                "ms1 scan": mz_intensity1,
                "ms2 scan": mz_intensity2
            })

        if len(mz2) == 0:
            no_ms2_scan.append({
                "Name": name,
                "Accession": accession,
                "precursor mz": mz,
                "rt": rt,
                "ms1 scan": mz_intensity1,
                "ms2 scan": mz_intensity2
            })

        # When both MS1 and MS2 fragments exist, compute their CosineHungarian similarity
        if len(mz1) != 0 and len(mz2) != 0:
            mz1, mz2, intensity1, intensity2 = np.array(mz1), np.array(mz2), \
                np.array(intensity1), np.array(intensity2)
            sorted_indices = np.argsort(mz1)
            mz1 = list(mz1[sorted_indices])
            intensity1 = list(intensity1[sorted_indices])

            sorted_indices = np.argsort(mz2)
            mz2 = list(mz2[sorted_indices])
            intensity2 = list(intensity2[sorted_indices])

            # Compute similarity
            ms1_spectrum = Spectrum(
                mz=np.array(mz1[:-1]),
                intensities=np.array(intensity1[:-1])
            )
            ms2_spectrum = Spectrum(
                mz=np.array(mz2[:-1]),
                intensities=np.array(intensity2[:-1])
            )

            cosine_h = CosineHungarian()  # Cosine similarity
            score1 = cosine_h.pair(ms1_spectrum, ms2_spectrum)  # MatchMS similarity with intensity weighting
            similarity = score1.item()[0]

            info_dict = {
                "Name": name,
                "Accession": accession,
                "precursor mz": mz,
                "rt": rt,
                "similarity": similarity,
                "ms1 scan": mz_intensity1,
                "ms2 scan": mz_intensity2
            }
            all_data.append(info_dict)
            info_path = fr"./last_qe_result/{status}/ms1/scan_info"
            os.makedirs(info_path, exist_ok=True)
            with open(os.path.join(info_path, f'{accession}.json'), "w") as outfiles:
                json_tricks.dump(info_dict, outfiles, indent=4)
            print(f'{accession}')


with open(f"./last_qe_result/{status}/no_full_scan.json", "w") as file:
    json_tricks.dump(no_full_scan, file, indent=4)

with open(f"./last_qe_result/{status}/no_ms2_scan.json", "w") as file:
    json_tricks.dump(no_ms2_scan, file, indent=4)

with open(f"./last_qe_result/{status}/qe_ms1_info.json", "w") as outfiles:
    json_tricks.dump(all_data, outfiles, indent=4)

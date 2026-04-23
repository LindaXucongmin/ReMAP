# Batch validation script for QTOF standards: same purpose as demo_qe.py, but for QTOF data and its matching standards table.
import os
import pandas as pd
from pyteomics import mass
import json_tricks
from matchms import Spectrum
from matchms.similarity import CosineHungarian
from process_data_qe import process_spectra
import numpy as np



status = "neg"
data = pd.read_excel("./qtof_std_info.xlsx")  # Standards metadata table
file_names = data["file_name"].tolist()
sample_names = data["sample_name"].tolist()
ids = data["accession"].tolist()
if status == "neg":
    rts = data["Hilicon_n_rt"].tolist()  # Negative ion mode
elif status == "pos":
    rts = data["Hilicon_p_rt"].tolist()  # Positive ion mode
formulas = data["formula"].tolist()
smiles = data["SMILES"].tolist()
names = data["name"].tolist()

all_data = []  # Standards with both MS1 and MS2 fragments extracted successfully
no_full_scan = []  # Standards with no MS1 fragments
no_ms2_scan = []  # Standards with no MS2 fragments

for i in range(len(file_names)):
    file_name = str(file_names[i])
    sample_name = str(sample_names[i])
    accession = str(ids[i])
    rt = str(rts[i])
    formula = str(formulas[i])
    name = str(names[i])

    if not "[" in formula:
        if status == "neg":
            mz = mass.calculate_mass(formula, charge=-1)  # Convert the standard m/z into the negative-ion-mode precursor m/z
        else:
            mz = mass.calculate_mass(formula, charge=1)
    else:
        continue

    if file_name != "no_std" and sample_name != "nan" and accession in ids:
        if status == "neg":
            path = os.path.join(f"./datasets/qtof_std/{file_name}/{status}/", f"n_{sample_name}.mzXML")
        else:
            path = os.path.join(f"./datasets/qtof_std/{file_name}/{status}/", f"p_{sample_name}.mzXML")

    
        if os.path.isfile(path) and mass != "nan":
            result = process_spectra(
                path, mz, name, accession,
                save_path='./last_qtof_result', ppm_threshold=20, status=status,
                remove_noise=False,
                similarity_threshold=0.95,
                is_ms1=True, is_ms2=True,
            )
            print(accession)

            # process_spectra returns: (MS1 fragment m/z, MS1 fragment intensity, MS2 fragment m/z, MS2 fragment intensity, chromatographic apex RT)
            mz1, intensity1, mz2, intensity2, rt = result
            mz_intensity1 = [(mz1[i], intensity1[i]) for i in range(len(mz1))]
            mz_intensity2 = [(mz2[i], intensity2[i]) for i in range(len(mz2))]

            path = fr"./last_qtof_result/{status}/ms1/compare_scan_png"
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

                cosine_h = CosineHungarian(tolerance=0.2, intensity_power=0)  # Cosine similarity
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
                info_path = fr"./last_qtof_result/{status}/ms1/scan_info"
                os.makedirs(info_path, exist_ok=True)
                with open(os.path.join(info_path, f'{accession}.json'), "w") as outfiles:
                    json_tricks.dump(info_dict, outfiles, indent=4)
                print(f'{accession}')


with open(f"./last_qtof_result/{status}/no_full_scan.json", "w") as file:
    json_tricks.dump(no_full_scan, file, indent=4)

with open(f"./last_qtof_result/{status}/no_ms2_scan.json", "w") as file:
    json_tricks.dump(no_ms2_scan, file, indent=4)

with open(f"./last_qtof_result/{status}/qtof_ms1_info2.json", "w") as outfiles:
    json_tricks.dump(all_data, outfiles, indent=4)

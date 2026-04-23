# General LC-MS processing logic (used for QTOF and similar instruments)
from pyteomics import mzxml
from tqdm import tqdm
import matplotlib.pyplot as plt
import numpy as np
import os
from calculate_peak import intensity_rt_fig, noise_definition
from remove_noise import check_peak_shape_near_rt1, check_peak_shape_near_rt2, find_consecutive_region

# Set plotting fonts so PDF/PS exports remain compatible
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["pdf.fonttype"] = 42


def process_spectra(
    file_path,
    target_mz,
    name,
    accession,
    save_path,
    ppm_threshold=5,
    similarity_threshold=0.9,
    status="neg",
    is_ms1=True,
    is_ms2=False,
):
    """
    Process QTOF or other LC-MS mzXML data and extract precursor-centered evidence.

    Args:
        file_path: Path to the input mzXML file.
        target_mz: Target metabolite m/z after charge adjustment.
        name: Metabolite name.
        accession: Metabolite identifier, such as an HMDB ID.
        save_path: Base directory used for outputs.
        ppm_threshold: m/z matching tolerance in ppm.
        similarity_threshold: Peak-shape similarity threshold.
        status: Ionization mode label ("neg" or "pos").
        is_ms1: Whether MS1 fragments should be extracted.
        is_ms2: Whether MS2 fragments should be extracted.
    """
    # Store MS1-related data
    ms1_mzs, ms1_intensities, rt1, ms1_precursor_intensities = (
        [], [], [], [],
    )

    # Store MS2-related data
    ms2_mzs, ms2_intensities, rt2 = [], [], []

    # ==================== Read and iterate through the mzXML file ====================
    with mzxml.read(file_path) as reader:
        for spectrum in tqdm(reader, desc="Processing Spectra", unit="spectrum"):
            mz_array = spectrum.get("m/z array", [])
            intensity_array = spectrum.get("intensity array", [])
            ms_level = int(spectrum.get("msLevel", 1))
            rt = float(spectrum.get("retentionTime"))

            if ms_level == 1:
                rt1.append(rt)
                ms1_mzs.append(mz_array)
                ms1_intensities.append(intensity_array)
                if mz_array.all():
                    ppm = np.abs(mz_array - target_mz) / mz_array * 10 ** 6
                    if np.min(ppm) > ppm_threshold:
                        ms1_precursor_intensities.append(0)
                        continue
                    if np.any(intensity_array[ppm <= ppm_threshold] > 0):
                        ms1_precursor_intensities.append(np.max(intensity_array[ppm <= ppm_threshold]))
                    else:
                        ms1_precursor_intensities.append(0)
                else:
                    ms1_precursor_intensities.append(0)

            elif ms_level == 2:
                precursor_mz_data = spectrum.get("precursorMz", [{}])[0]
                precursor_mz = float(precursor_mz_data.get("precursorMz", 0))

                # Option 1: search for target_mz directly in the MS2 m/z array
                if mz_array.all():
                    ppm = np.abs(mz_array - target_mz) / target_mz * 10 ** 6
                    if np.min(ppm) <= ppm_threshold and np.any(intensity_array[ppm <= ppm_threshold] > 0):
                        pass

                # Option 2: match target_mz through the precursor m/z
                if precursor_mz:
                    ppm = (abs(precursor_mz - float(target_mz)) / precursor_mz * 10 ** 6)
                    if ppm <= ppm_threshold:
                        ppm = np.abs(mz_array - precursor_mz) / precursor_mz * 10 ** 6
                        if np.min(ppm) <= ppm_threshold and np.any(intensity_array[ppm <= ppm_threshold] > 0):
                            pass

                        rt2.append(rt)
                        ms2_mzs.append(mz_array)
                        ms2_intensities.append(intensity_array)

    # ==================== Scan traversal finished; process the precursor chromatogram ====================
    if not any(x > 0 for x in ms1_precursor_intensities):
        return  # The precursor signal is zero everywhere

    ms1_precursor_intensities = np.array(ms1_precursor_intensities)
    rt1 = np.array(rt1)
    target_rt1 = rt1[ms1_precursor_intensities == np.max(ms1_precursor_intensities)][0]

    # Plot the precursor chromatogram and the before/after denoising comparison
    path = fr'./{save_path}/{status}/ms1_precursor_sn_info'
    os.makedirs(path, exist_ok=True)
    _, ax = plt.subplots(1, 2, figsize=(10, 5))
    ax[0].vlines(rt1, 0, ms1_precursor_intensities, colors="blue")
    rt_demo, intensities_demo = rt1, ms1_precursor_intensities

    target_rt_region = find_consecutive_region(rt1, ms1_precursor_intensities, target_rt1)
    noise_idx, mean_noise, rt1, ms1_precursor_intensities = noise_definition(
        rt1, ms1_precursor_intensities, accession, path)

    ms1_precursor_intensities = np.array(ms1_precursor_intensities)
    rt1 = np.array(rt1)
    if mean_noise != 0:
        mean_sn = np.mean(ms1_precursor_intensities[ms1_precursor_intensities != 0] / float(mean_noise))
    else:
        mean_sn = "unknown  mean noise = 0"

    ax[0].plot(rt_demo[noise_idx], intensities_demo[noise_idx], 'o', color="red", markersize=1)
    ax[1].vlines(rt1, 0, ms1_precursor_intensities, colors="blue")
    ax[0].set_title(f"before removing noise sn:{mean_sn}")
    ax[1].set_title("after removing noise")
    plt.savefig(os.path.join(path, f'{accession}.png'))
    plt.close()

    # ==================== Peak-shape detection ====================
    norm_precursor_intensities = ms1_precursor_intensities / np.max(ms1_precursor_intensities)

    if mean_noise != 0:
        mean_sn = np.mean(ms1_precursor_intensities[ms1_precursor_intensities != 0] / float(mean_noise))
        if float(mean_sn) >= 3:
            is_peak_shape1 = check_peak_shape_near_rt1(
                rt1, norm_precursor_intensities, target_rt1, window_size=0.5)
            if not is_peak_shape1:
                is_peak_shape1 = check_peak_shape_near_rt2(
                    rt1, norm_precursor_intensities, target_rt1, target_rt_region)
                if len(is_peak_shape1) == 2:
                    scan1 = is_peak_shape1[0]
                    title = f'{name}: scan_num = {scan1}'
                    path = f'./{save_path}/{status}/ms1/no_peak_shape_precursors'
                    intensity_rt_fig(rt1, ms1_precursor_intensities, target_rt1, target_rt1, target_mz,
                                     title, accession, path, is_peak_shape1=is_peak_shape1[1], is_compare=False)
                    is_peak_shape1 = False
                else:
                    is_peak_shape1 = is_peak_shape1[0]
                    if not is_peak_shape1:
                        path = f'./{save_path}/{status}/ms1/no_peak_shape_precursors'
                        intensity_rt_fig(rt1, ms1_precursor_intensities, target_rt1, target_rt1, target_mz,
                                         name, accession, path, is_peak_shape1=is_peak_shape1, is_compare=False)
            if len(target_rt_region) == 0:
                is_peak_shape1 = False
                path = f'./{save_path}/{status}/ms1/no_peak_shape_precursors'
                title = name + ": not consecutive"
                intensity_rt_fig(rt1, ms1_precursor_intensities, target_rt1, target_rt1, target_mz,
                                 title, accession, path, is_peak_shape1=is_peak_shape1, is_compare=False)

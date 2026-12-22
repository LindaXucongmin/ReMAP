"""Targeted LC-MS extraction functions used for both QE and QTOF."""
if __name__ == "__main__":
    raise SystemExit("For QE/QTOF extraction run: "
                     "snakemake -s workflows/innovation/qe_qtof_processing/Snakefile -c 3 "
                     "--configfile data_processing/qe_qtof/config.template.yaml")

from pyteomics import mzxml
from tqdm import tqdm
import matplotlib.pyplot as plt
import numpy as np
import os

if __package__:
    from .calculate_peak import (
        merge_target_mz,
        ms1_peak_shape_similarity,
        ms2_merge_mz,
        ms2_peak_shape_similarity,
        noise_definition,
    )
    from .remove_noise import (
        calculate_peak_width,
        check_peak_shape_near_rt1,
        check_peak_shape_near_rt2,
        find_consecutive_region,
    )
else:
    from calculate_peak import (
        merge_target_mz,
        ms1_peak_shape_similarity,
        ms2_merge_mz,
        ms2_peak_shape_similarity,
        noise_definition,
    )
    from remove_noise import (
        calculate_peak_width,
        check_peak_shape_near_rt1,
        check_peak_shape_near_rt2,
        find_consecutive_region,
    )


plt.rcParams["ps.fonttype"] = 42
plt.rcParams["pdf.fonttype"] = 42


def process_spectra(
    file_path,
    target_mz,
    name,
    accession,
    save_path,
    remove_noise=False,
    ppm_threshold=5,
    similarity_threshold=0.9,
    status="neg",
    is_ms1=True,
    is_ms2=False,
):
    """
    Process a QE mzXML file and extract target-related MS1/MS2 fragments.

    The input signature and return shapes are preserved for existing callers.
    """

    ms1_mzs, ms1_intensities, rt1, ms1_precursor_intensities = ([], [], [], [])
    ms2_mzs, ms2_intensities, rt2 = [], [], []
    ms2_precursor_intensities, ms2_precursor_intensities_demo = [], []

    def has_peak_shape(rt_values, normalized_precursors, target_rt, target_rt_region):
        peak_shape = check_peak_shape_near_rt1(
            rt_values, normalized_precursors, target_rt, window_size=0.5
        )
        if not peak_shape:
            peak_shape = check_peak_shape_near_rt2(
                rt_values, normalized_precursors, target_rt, target_rt_region
            )
            if len(peak_shape) == 2:
                return False
            peak_shape = peak_shape[0]
        return bool(peak_shape) and len(target_rt_region) != 0

    def extract_targets_with_peak(
        rt_values,
        precursor_intensities,
        ms1_mz_arrays,
        ms1_intensity_arrays,
        target_rt,
        target_rt_region,
        ms2_precursor_intensity,
    ):
        target_mzs1, target_intensities1 = [], []
        target_mzs2, target_intensities2 = [], []

        rt_demo = rt_values.copy()
        precursor_demo = precursor_intensities.copy()
        rt_values, precursor_intensities, ms1_mz_arrays, ms1_intensity_arrays = calculate_peak_width(
            rt_values,
            precursor_intensities,
            ms1_mz_arrays,
            ms1_intensity_arrays,
            target_rt,
            target_rt_region,
        )

        norm_precursor_intensities = precursor_intensities / np.max(precursor_intensities)
        idx = np.argmax(precursor_intensities)
        target_mzs1 = ms1_mz_arrays[idx]
        target_intensities1 = ms1_intensity_arrays[idx]
        ms1_precursor_intensity = precursor_intensities[idx]

        if remove_noise:
            noise_path = fr"{save_path}/{status}/ms1/noise_level"
            _, mean_noise, target_mzs1, target_intensities1 = noise_definition(
                target_mzs1,
                target_intensities1,
                accession,
                noise_path,
                is_plot=True,
            )
            target_mzs1 = np.array(target_mzs1)
            target_intensities1 = np.array(target_intensities1)
            target_mzs1 = target_mzs1[target_intensities1 / mean_noise >= 3]
            target_intensities1 = target_intensities1[target_intensities1 / mean_noise >= 3]

        position = np.array(target_mzs1) < target_mz
        target_mzs1 = np.array(target_mzs1)[position]
        target_intensities1 = np.array(target_intensities1)[position]

        if is_ms1:
            path1 = fr"{save_path}/{status}/ms1/intensity_rt_fig/{accession}"
            path2 = fr"{save_path}/{status}/ms1/intensity_rt_fig_demo/{accession}"
            os.makedirs(path1, exist_ok=True)
            os.makedirs(path2, exist_ok=True)

            remain_idxs = ms1_peak_shape_similarity(
                target_mzs1,
                ms1_mz_arrays,
                ms1_intensity_arrays,
                rt_values,
                target_rt,
                target_mz,
                norm_precursor_intensities,
                path1=path1,
                path2=path2,
                save_info=False,
                is_plot=True,
                similarity_threshold=similarity_threshold,
                ppm_threshold=ppm_threshold,
            )

            if len(remain_idxs) > 0:
                target_mzs1 = target_mzs1[remain_idxs]
                target_intensities1 = target_intensities1[remain_idxs]
                target_mzs1 = list(target_mzs1)
                target_intensities1 = list(target_intensities1)
                target_mzs1, target_intensities1 = merge_target_mz(
                    target_mzs1, target_intensities1, target_mz
                )
                if len(target_intensities1) != 0:
                    target_mzs1.append(target_mz)
                    target_intensities1.append(ms1_precursor_intensity)
            else:
                target_mzs1 = []
                target_intensities1 = []

        if is_ms2 and len(rt2) != 0:
            indices = [i for i in range(len(rt2)) if min(rt_demo) <= rt2[i] <= max(rt_demo)]
            rt2_filtered = [rt2[idx] for idx in indices]
            ms2_mzs_filtered = [ms2_mzs[idx] for idx in indices]
            ms2_intensities_filtered = [ms2_intensities[idx] for idx in indices]

            path = os.path.join(".", f"{save_path}", status, "ms2", "rt_info", accession)
            os.makedirs(path, exist_ok=True)

            path = f"{save_path}/{status}/ms2/ms2_array_merge"
            ms2_mzs_filtered, ms2_intensities_filtered = ms2_merge_mz(
                rt2_filtered,
                ms2_mzs_filtered,
                ms2_intensities_filtered,
                target_mz,
                target_rt,
                min(rt_demo),
                max(rt_demo),
                name,
                accession,
                path,
                is_plot=True,
            )

            path = f"{save_path}/{status}/ms2/ms2_peak_shape/{accession}"
            os.makedirs(path, exist_ok=True)
            target_mzs2, target_intensities2 = ms2_peak_shape_similarity(
                rt2_filtered,
                ms2_mzs_filtered,
                ms2_intensities_filtered,
                rt_demo,
                precursor_demo,
                target_mz,
                name,
                path,
                save_info=False,
            )
            target_mzs2, target_intensities2 = merge_target_mz(
                target_mzs2, target_intensities2, target_mz
            )
            if len(target_intensities2) != 0:
                target_mzs2.append(target_mz)
                target_intensities2.append(ms2_precursor_intensity)
                target_intensities2 = np.array(target_intensities2)

        return target_mzs1, target_intensities1, target_mzs2, target_intensities2

    with mzxml.read(file_path) as reader:
        for spectrum in tqdm(reader, desc="Processing Spectra", unit="spectrum"):
            mz_array = np.asarray(spectrum.get("m/z array", []))
            intensity_array = np.asarray(spectrum.get("intensity array", []))
            ms_level = int(spectrum.get("msLevel", 1))
            rt = float(spectrum.get("retentionTime"))

            if ms_level == 1:
                rt1.append(rt)
                ms1_mzs.append(mz_array)
                ms1_intensities.append(intensity_array)
                if mz_array.size and mz_array.all():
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
                precursor_mz_data = (spectrum.get("precursorMz") or [{}])[0]
                precursor_mz = float(precursor_mz_data.get("precursorMz", 0))

                if mz_array.shape[0] > 0:
                    ppm = np.abs(mz_array - target_mz) / mz_array * 10 ** 6
                    if np.min(ppm) <= ppm_threshold and np.any(intensity_array[ppm <= ppm_threshold] > 0):
                        ms2_precursor_intensities.append(np.max(intensity_array[ppm <= ppm_threshold]))

                if precursor_mz:
                    ppm = abs(precursor_mz - float(target_mz)) / precursor_mz * 10 ** 6
                    if ppm <= ppm_threshold:
                        ppm = np.abs(mz_array - precursor_mz) / precursor_mz * 10 ** 6
                        if ppm.size > 0 and np.min(ppm) <= ppm_threshold:
                            intensity_array_demo = intensity_array[ppm <= ppm_threshold]
                            if np.any(intensity_array_demo > 0):
                                ms2_precursor_intensities_demo.append(np.max(intensity_array_demo))

                        rt2.append(rt)
                        ms2_mzs.append(mz_array)
                        ms2_intensities.append(intensity_array)

    target_mzs1, target_intensities1 = [], []
    target_mzs2, target_intensities2 = [], []
    target_rt1 = []

    if any(x > 0 for x in ms1_precursor_intensities):
        ms1_precursor_intensities = np.array(ms1_precursor_intensities)
        rt1 = np.array(rt1)
        target_rt1 = rt1[ms1_precursor_intensities == np.max(ms1_precursor_intensities)][0]

        if len(ms2_precursor_intensities_demo) != 0:
            ms2_precursor_intensity = float(max(ms2_precursor_intensities_demo))
        elif len(ms2_precursor_intensities) > 0:
            ms2_precursor_intensity = max(ms2_precursor_intensities)
        else:
            ms2_precursor_intensity = 0

        path = fr"{save_path}/{status}/ms1/precursor_sn_info"
        target_rt_region = find_consecutive_region(rt1, ms1_precursor_intensities, target_rt1)
        _, mean_noise, rt1, ms1_precursor_intensities = noise_definition(
            rt1, ms1_precursor_intensities, accession, path
        )

        ms1_precursor_intensities = np.array(ms1_precursor_intensities)
        rt1 = np.array(rt1)
        norm_precursor_intensities = ms1_precursor_intensities / np.max(ms1_precursor_intensities)

        if mean_noise != 0:
            mean_sn = np.mean(ms1_precursor_intensities[ms1_precursor_intensities != 0] / float(mean_noise))
            peak_shape_ready = float(mean_sn) >= 3
        else:
            peak_shape_ready = True

        if peak_shape_ready and has_peak_shape(
            rt1, norm_precursor_intensities, target_rt1, target_rt_region
        ):
            target_mzs1, target_intensities1, target_mzs2, target_intensities2 = (
                extract_targets_with_peak(
                    rt1,
                    ms1_precursor_intensities,
                    ms1_mzs,
                    ms1_intensities,
                    target_rt1,
                    target_rt_region,
                    ms2_precursor_intensity,
                )
            )

    if is_ms1 and is_ms2:
        return (
            list(target_mzs1),
            list(target_intensities1),
            list(target_mzs2),
            list(target_intensities2),
            target_rt1,
        )
    if is_ms1 and not is_ms2:
        return (list(target_mzs1), list(target_intensities1), target_rt1)
    if not is_ms1 and is_ms2:
        return (list(target_mzs2), list(target_intensities2), target_rt1)

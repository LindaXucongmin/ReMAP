import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pyteomics import mzxml
from matchms import Spectrum
from matchms.similarity import CosineHungarian
from scipy.stats import pearsonr
import math
import logging
logging.getLogger("matchms").setLevel(logging.ERROR)


# Compute the lower and upper bounds of an m/z neighborhood under a ppm threshold
def calculate_ppm_range(mz2, ppm_threhold):
    mz1_big = mz2 / (1 - (ppm_threhold / 10 ** 6))
    mz1_small = mz2 / (1 + (ppm_threhold / 10 ** 6))
    return (mz1_small, mz1_big)


# Remove isotope peaks by computing the isotope m/z range from ppm tolerance
def delete_isotope1(mz_data, intensity_data, ppm_threshold=10):
    isotope_values = [1.0034, 2.0043, 0.9970, 1.9958]  # C, O, N, S
    delete_idxs = []   # Indices to remove
    found_idxs = []   # Indices that have already been checked
    for i, mz in enumerate(mz_data):
        if i not in found_idxs:
            mz_tops = [calculate_ppm_range(mz + value, ppm_threshold) for value in isotope_values]
            for mz_top in mz_tops:
                idx = [j for j in range(len(list(mz_data))) if mz_top[0] <= list(mz_data)[j] <= mz_top[1]]
                if len(idx) > 0:
                    found_idxs.append(i)
                    intensities = [intensity_data[k] for k in idx]
                    if intensity_data[i] > max(intensities):
                        delete_idxs.extend(idx)

    new_mz_data = [mz_data[i] for i in range(len(mz_data)) if i not in delete_idxs]
    new_intensity_data = [intensity_data[i] for i in range(len(intensity_data)) if i not in delete_idxs]
    return new_mz_data, new_intensity_data


# Remove isotope peaks by using a fixed +/- 0.001 window around the isotope offset
def delete_isotope2(mz_data, intensity_data):   # Remove isotope peaks
    isotope_values = [1.0034, 2.0043, 0.9970, 1.9958]  # C, O, N, S
    delete_idxs = []
    found_idxs = []
    for i in range(len(mz_data)):
        mz = mz_data[i]
        if i not in found_idxs:
            mz_tops = [(value - 0.001, value + 0.001) for value in isotope_values]  # isotope value
            for mz_top in mz_tops:
                idx = [j for j in range(len(list(mz_data))) if mz_top[0] <= (list(mz_data)[j]-mz) <= mz_top[1]]
                if len(idx) > 0:
                    found_idxs.append(i)
                    intensities = [intensity_data[k] for k in idx]
                    if intensity_data[i] > max(intensities):
                        delete_idxs.extend(idx)

    new_mz_data = [mz_data[i] for i in range(len(mz_data)) if i not in delete_idxs]
    intensity_data = [intensity_data[i] for i in range(len(intensity_data)) if i not in delete_idxs]
    return new_mz_data, intensity_data


# Plot precursor intensity as a function of rt (chromatogram)
def intensity_rt_fig(rt1, intensities, target_rt1, target_rt, target_mz, name, accession, path, is_peak_shape1=True,
                     is_compare=True, is_save=True):
    """
    Plot the precursor chromatogram around the target retention time.

    Args:
        rt1: Retention-time values to draw.
        intensities: Intensities corresponding to rt1.
        target_rt1: Retention time of the precursor apex.
        target_rt: Reference retention time for the target standard.
        target_mz: Reference m/z for the target standard.
        name: Name of the target standard.
        accession: HMDB ID of the target standard.
        path: Output directory for the figure.
        is_compare: Whether to save the figure as the precursor comparison panel.
        is_save: Whether to save the figure.
    """
    plt.figure(figsize=(10, 6))
    plt.vlines(
        list(rt1),  # Draw the chromatogram
        0,
        list(intensities),
        color="b",
        label="Intensity change",
        zorder=0,
    )
    plt.axvline(x=target_rt1, color="red", linestyle='--', zorder=1)
    plt.axhline(0, color="black", linewidth=1, zorder=1)
    plt.title(f"{is_peak_shape1} - {name}: precursor rt={round(float(target_rt), 2)}, mz={round(target_mz, 4)}")

    if is_save:
        os.makedirs(path, exist_ok=True)  # Create the output directory
        if is_compare:
            plt.savefig(
                os.path.join(path, "precursor.png"),
            )
            plt.close()
        else:
            plt.savefig(
                os.path.join(path, f"{accession}_{is_peak_shape1}.png")
            )
            plt.close()
    plt.close()


# Compare the peak shape of the precursor ion and a fragment ion
def ms1_peak_shape_similarity(
        target_mzs, ms_mzs, ms_intensities, rt, target_rt, target_mz,
        norm_precursor_intensities, path1, path2,
        save_info=False, similarity_threshold=0.9,
        ppm_threshold=5, is_plot=True):
    # print("start")

    # ---------- Preprocessing: convert everything to numpy once ----------
    rt = np.asarray(rt)
    norm_precursor_intensities = np.asarray(norm_precursor_intensities)
    ms_mzs = [np.asarray(x) for x in ms_mzs]
    ms_intensities = [np.asarray(x) for x in ms_intensities]

    # ---------- Build the precursor spectrum only once ----------
    precursor_spectrum = Spectrum(
        mz=rt,
        intensities=norm_precursor_intensities
    )

    cosine_h = CosineHungarian(tolerance=0)

    remain_idxs = []
    ids = []
    similarities = []
    all_mzs = []
    all_intensities = []

    n_scans = len(ms_mzs)

    # ---------- Main loop ----------
    for idx, mz in enumerate(target_mzs):

        mz = float(mz)
        intensity_change = np.zeros(n_scans)

        # ---------- Extract the fragment intensity across scans ----------
        for i in range(n_scans):
            mzs = ms_mzs[i]
            intens = ms_intensities[i]

            if mzs.size == 0:
                continue

            ppm = np.abs(mzs - mz) / mzs * 1e6
            mask = ppm <= ppm_threshold

            if np.any(mask):
                intensity_change[i] = intens[mask].max()

        # ---------- Skip if all intensities are zero ----------
        max_int = intensity_change.max()
        if max_int == 0:
            continue

        intensity_change_demo = intensity_change.copy()
        intensity_change = intensity_change / max_int

        # ---------- Check whether the fragment peak rt is close to the precursor ----------
        mask_peak = intensity_change >= 0.9
        if not np.any(mask_peak):
            continue

        min_sub_peak_rt_diffr = np.min(rt[mask_peak] - target_rt)
        if float(min_sub_peak_rt_diffr) > 0.5:
            continue

        # ---------- Build the fragment spectrum ----------
        sub_spectrum = Spectrum(
            mz=rt,
            intensities=intensity_change
        )

        # ---------- Compute similarity ----------
        similarity = cosine_h.pair(precursor_spectrum, sub_spectrum).item()[0]

        ids.append(idx)
        similarities.append(similarity)
        all_mzs.append(mz)
        all_intensities.append(np.mean(intensity_change_demo[intensity_change_demo != 0]))

        # ---------- Keep peaks that pass the threshold ----------
        if similarity >= similarity_threshold:
            remain_idxs.append(idx)

            if is_plot:
                os.makedirs(path1, exist_ok=True)
                plt.figure(figsize=(10, 6))

                plt.vlines(rt, 0, -norm_precursor_intensities,
                           color="orange", label="Precursor", zorder=-1)

                plt.vlines(rt, 0, intensity_change,
                           color="b", label="Peaks", zorder=0)

                plt.axhline(0, color="black", linewidth=1)
                plt.title(
                    f"similarity={round(similarity,2)} ---- mz={round(mz,4)} ---- "
                    f"precursor_mz={round(target_mz,4)}"
                )

                plt.savefig(os.path.join(path1, f"sub_peak_{idx}.png"))
                plt.close()

        # ---------- save_info ----------
        if save_info:
            os.makedirs(path2, exist_ok=True)
            plt.figure(figsize=(10, 6))

            plt.vlines(rt, 0, -norm_precursor_intensities,
                       color="orange", label="Precursor", zorder=-1)

            plt.vlines(rt, 0, intensity_change,
                       color="b", label="Peaks", zorder=0)

            plt.axhline(0, color="black", linewidth=1)
            plt.title(
                f"similarity={round(similarity,2)} ---- mz={round(mz,4)} ---- "
                f"precursor_mz={round(target_mz,4)}"
            )

            plt.savefig(os.path.join(path2, f"sub_peak_{idx}.png"))
            plt.close()

    # ---------- Save the CSV summary ----------
    if save_info:
        df = pd.DataFrame({
            'idx': ids,
            'mz': all_mzs,
            'similarity': similarities,
            'mean_intensity': all_intensities,
        })
        df.to_csv(os.path.join(path2, f'{path2[-11:]}.csv'), index=False)

    return remain_idxs


# function to definite the noise or baseline in mz-intensity array or EIC
def noise_definition(
        x, y, accession, path, value_threshold=1, ratio_threshold=0.75, min_threshold=0.25, min_len=5, is_plot=False
):
    '''
    :param x: np_array, m/z or rt
    :param y: np_array, intensity
    :param value_threshold: (>= 1) to definite the range of targeted value(<= value_threshold * noise/base_intensity)
    :param ratio_threshold: (0, 1) to determine whether the signal may be the noise/baseline or not
    :param min_threshold: (0, 1) to determine whether to calculate noise or not according to the value of min signal
    :param min_len : to determine whether to calculate noise or not according to the length of intensity array
    :param is_plot: True or False, draw or not
    :return: mean_noise_level; noise idx; x,y(noise/baseline_intensity = 0), type = list
    '''
    sorted_indices = np.argsort(x)
    x = x[sorted_indices]
    y = y[sorted_indices]

    x_not_zero = list(x[y != 0])

    x, y = list(x), list(y)
    x_demo, y_demo = x.copy(), y.copy()

    all_noise_idx = []
    mean_noise_level = 0
    noise_intensity = []

    found_min = []
    times = 1
    while min([intensity for intensity in y if intensity != 0]) < min_threshold * max(y) and \
            len([intensity for intensity in y if intensity != 0]) > min_len:
        if min([intensity for intensity in y if intensity != 0]) not in found_min:  # If the minimum value is below 25% of the maximum value
            noise_idx = []  # Store the noise indices
            found_min.append(min([intensity for intensity in y if intensity != 0]))  # Store the current minimum signal value
            min_ratio = 1.1
            for i, mz in enumerate(x):
                intensity = y[i]
                if intensity != 0:
                    indices = [j for j in range(len(x)) if y[j] >= intensity]
                    if len(indices) >= ratio_threshold * len(x_not_zero):
                        actual_ratio = len(indices) / len(x_not_zero)
                        if actual_ratio < min_ratio:
                            min_ratio = actual_ratio
                            noise_idx = [j for j in range(len(x)) if 0 < y[j] <= value_threshold * intensity]

            if len(noise_idx) != 0:
                noise_idx = sorted(noise_idx)
                noise_intensity.extend([y[idx] for idx in noise_idx])
                all_noise_idx.extend(noise_idx)

                for idx in noise_idx:  # Remove noise
                    y[idx] = 0
                if is_plot:  # Plot diagnostic figures
                    fig, ax = plt.subplots(1, 2)
                    ax[0].vlines(
                        x_demo,
                        0,
                        y_demo,
                        colors="blue"
                    )
                    ax[0].plot(
                        x_demo, [y_demo[idx] for idx in noise_idx], 'o', color="red", markersize=1
                    )
                    ax[0].set_title("before removing noise")
                    ax[1].vlines(
                        x,
                        0,
                        y,
                        colors="blue"
                    )
                    ax[1].set_title("after removing noise")
                    plt.savefig(os.path.join(path, f'{accession}_{times}.png'))
                    plt.close()
                x_demo, y_demo = x.copy(), y.copy()
                times = times + 1
        else:
            break

    if len(noise_intensity) != 0:
        mean_noise_level = np.mean(np.array(noise_intensity))

    return all_noise_idx, mean_noise_level, x, y


# function to merge the intensity of the same mz values in ms2 scan
def ms2_merge_mz(rt2, ms2_mzs, ms2_intensities, target_mz, target_rt, min_rt, max_rt, name, accession, path,
                 ppm_threshold=10, is_plot=True):
    '''
    :param rt2: rt list
    :param ms2_mzs: mz_array list
    :param ms2_intensities: intensity_array list
    :param target_mz: mz of precursor
    :param target_rt: rt of precursor
    :param min_rt: min rt value of the rt range of precursor peak
    :param max_rt: max rt value of the rt range of precursor peak
    :param name: name of this standard/metabolite
    :param accession: HMDB ID of this standard/metabolite
    :param path: path to save the image
    :param ppm_threshold: threshold to determine whether the mz value is the same or not
    :param is_plot: draw or not
    :return: new_ms2_mzs, new_ms2_intensities (type = list)
    '''
    new_ms2_mzs = []
    new_ms2_intensities = []

    for i in range(len(ms2_mzs)):
        mz_array = ms2_mzs[i]
        intensity_array = ms2_intensities[i]

        mz_array = mz_array[intensity_array != 0]   # remove zero intensity
        intensity_array = intensity_array[intensity_array != 0]

        sorted_indices = np.argsort(mz_array)
        mz_array = mz_array[sorted_indices]
        intensity_array = intensity_array[sorted_indices]

        new_mz_array = []
        new_intensity_array = []
        found_ids = []
        for j in range(mz_array.shape[0]):
            if j not in found_ids:
                mz = mz_array[j]
                ppm = np.abs(mz_array - mz) / mz_array * 10 ** 6
                if np.min(ppm) <= ppm_threshold:
                    position = ppm <= ppm_threshold
                    found_ids.extend(np.where(position)[0].tolist())
                    # average_intensity = np.mean(intensity_array[position])
                    average_intensity = np.max(intensity_array[position])  # Use the maximum intensity
                    new_mz_array.append(mz)
                    new_intensity_array.append(average_intensity)
                else:
                    found_ids.append(j)
                    new_mz_array.append(mz)
                    new_intensity_array.append(intensity_array[j])
        new_ms2_mzs.append(np.array(new_mz_array))
        new_ms2_intensities.append(np.array(new_intensity_array))
        if is_plot:
            fig, ax = plt.subplots(1, 2, figsize=(10, 7))
            ax[0].vlines(mz_array, 0, intensity_array, colors="green")
            ax[0].set_title("before merging mz")
            ax[1].vlines(new_mz_array, 0, new_intensity_array, colors="orange")
            ax[1].set_title("after merging mz -- ppm_threshold = 10")
            os.makedirs(os.path.join(path, accession), exist_ok=True)
            fig.suptitle(f"name:{name}, rt:{round(rt2[i], 2)}\n"
                         f"precursor_mz:{round(target_mz, 4)}, precursor_rt:{round(target_rt, 2)}\n "
                         f"precursor_rt_range:{(round(min_rt, 2), round(max_rt, 2))}")
            plt.savefig(os.path.join(os.path.join(path, accession), f'{i}.png'))
            plt.close()

    return new_ms2_mzs, new_ms2_intensities


# function to remove the noise in ms2 mz-intensity array
def ms2_remove_noise(
              rt2, ms2_mzs, ms2_intensities,
              target_mz, target_rt,
              min_rt, max_rt,
              name,
              accession, path,
              sn_threshold=3,
              is_plot=True,
              ):
    '''
        :param rt2: rt list
        :param ms2_mzs: mz array list
        :param ms2_intensities: intensity array list
        :param target_mz: mz of precursor
        :param target_rt: rt of precursor
        :param min_rt and max_rt: rt range of precursor peak
        :param name: name of this standard/metabolite
        :param accession: HMDB ID of this standard/metabolite
        :param path: path to save the image
        :param sn_threshold: threshold of signal/noise(only reserve values >= sn_threshold)
        :return: new_ms2_mzs, new_ms2_intensities (type = list)
    '''
    new_ms2_mzs = []
    new_ms2_intensities = []

    for i in range(len(ms2_mzs)):
        mz_array = ms2_mzs[i]
        intensity_array = ms2_intensities[i]

        mz_array = mz_array[intensity_array != 0]   # remove zero intensity
        intensity_array = intensity_array[intensity_array != 0]

        sorted_indices = np.argsort(mz_array)
        mz_array = mz_array[sorted_indices]
        intensity_array = intensity_array[sorted_indices]

        if intensity_array.shape[0] > 0:
            norm_intensity_array = intensity_array / np.max(intensity_array)  # normalize intensity

            old_mz_array = mz_array.copy()  # mz before removing noise
            old_intensity_array = intensity_array.copy()  # intensity before removing noise

            noise_idx, mean_noise_intensity, mz_array, intensity_array = noise_definition(mz_array, intensity_array)

            noise_idx = list(set(noise_idx))
            noise_idx = sorted(noise_idx)

            noise_mz_array = [old_mz_array[idx] for idx in noise_idx]
            noise_intensity_array = [old_intensity_array[idx] for idx in noise_idx]
            norm_noise_intensity_array = [norm_intensity_array[idx] for idx in noise_idx]

            show_mz_array, show_intensity_array = mz_array.copy(), intensity_array.copy()

            # remove noise
            noise_idx = sorted(noise_idx, reverse=True)
            for idx in noise_idx:
                del intensity_array[idx]
                del mz_array[idx]

            mz_array, intensity_array = np.array(mz_array), np.array(intensity_array)
            sn = intensity_array / mean_noise_intensity  # calculate the value of sn
            mz_array = mz_array[sn >= sn_threshold]
            intensity_array = intensity_array[sn >= sn_threshold]

            new_ms2_mzs.append(np.array(mz_array))
            new_ms2_intensities.append(np.array(intensity_array))

            # plot
            if is_plot:
                fig, ax = plt.subplots(1, 4, figsize=(20, 9))
                ax[0].vlines(old_mz_array, 0, norm_intensity_array, colors="green")
                ax[0].plot(noise_mz_array, norm_noise_intensity_array, 'o', color="red", markersize=1)
                ax[0].set_title("before removing noise - relative intensity")

                ax[1].vlines(old_mz_array, 0, old_intensity_array, colors="green")
                ax[1].plot(noise_mz_array, noise_intensity_array, 'o', color="red", markersize=1)
                ax[1].set_title("before removing noise")

                ax[2].vlines(show_mz_array, 0, show_intensity_array, colors="green")
                ax[2].set_title("after removing noise")

                ax[3].vlines(mz_array, 0, intensity_array, colors="green")
                ax[3].set_title(f"reserved signal(sn >= {sn_threshold})")

                fig.suptitle(f"name:{name}, rt:{round(rt2[i], 2)}\n"
                             f"precursor_mz:{round(target_mz, 4)}, precursor_rt:{round(target_rt, 2)}\n "
                             f"precursor_rt_range:{(round(min_rt, 2), round(max_rt, 2))}")

                os.makedirs(os.path.join(path, accession), exist_ok=True)
                plt.savefig(os.path.join(os.path.join(path, accession), f'{i}.png'))
                plt.close()

    return new_ms2_mzs, new_ms2_intensities


# function to calculate the similarity of the peak shape of ms2 ion and the peak shape of precursor in full scan(ms1)
def ms2_peak_shape_similarity(
                   rt2, ms2_mzs, ms2_intensities,
                   rt1, ms1_precursor_intensities, target_mz,
                   name, path, ppm_threshold=10, rt_threshold=0.1, similarity_threshold1=0, save_info=False,
                   similarity_threshold2=0):
    '''
    :param rt2: ms2 rt list
    :param ms2_mzs: ms2 mz array list
    :param ms2_intensities: ms2 intensity array list
    :param rt1: rts in full scan
    :param ms1_precursor_intensities: precursor intensities in full scan
    :param name: name of the standard/metabolite
    :param path: path to save images
    :param ppm_threshold: to determine whether the mz value is the same or not
    :param rt_threshold: to determine whether the rt value is the same or not
    :return: target_mzs2, target_intensities2 (type = list)
    '''
    rt1 = np.array(rt1)
    ms1_precursor_intensities = np.array(ms1_precursor_intensities)

    target_mzs2 = []
    target_intensities2 = []

    ids = []
    similarities1 = []
    similarities2 = []
    all_mzs = []
    all_intensities = []

    for i in range(len(ms2_mzs)):
        mz_array = ms2_mzs[i]
        intensity_array = ms2_intensities[i]
        for j, mz in enumerate(mz_array):
            rts = []   # save ms2 rts
            intensities = []   # save ms2 intensities

            precursor_rts = []   # corresponding rts of precursor
            precursor_intensities = []  # corresponding intensities of precursor

            intensity = intensity_array[j]

            rts.append(rt2[i])
            intensities.append(intensity)

            rt_differ = np.abs(rt1 - rt2[i])
            precursor_rts.append(rt2[i])
            if np.min(rt_differ) <= rt_threshold:
                precursor_intensities.append(
                    float(ms1_precursor_intensities[rt_differ == np.min(rt_differ)][0]))
            else:
                precursor_intensities.append(0)

            for k in range(i+1, len(ms2_mzs)):   # subsequent array
                second_mz_array = ms2_mzs[k]
                second_intensity_array = ms2_intensities[k]
                if second_mz_array.shape[0] > 0:
                    ppm = np.abs(second_mz_array - mz) / second_mz_array * 10 ** 6
                    if np.min(ppm) <= ppm_threshold:
                        targeted_intensity = second_intensity_array[ppm <= ppm_threshold]
                        targeted_intensity = targeted_intensity[targeted_intensity != 0]
                        if targeted_intensity.shape[0] > 0:
                            rts.append(rt2[k])
                            # intensities.append(np.mean(targeted_intensity))
                            intensities.append(np.max(targeted_intensity))   # Use the maximum intensity

                            rt_differ = np.abs(rt1 - rt2[k])
                            precursor_rts.append(rt2[k])
                            if np.min(rt_differ) <= rt_threshold:
                                precursor_intensities.append(
                                    float(ms1_precursor_intensities[rt_differ == np.min(rt_differ)][0]))
                            else:
                                precursor_intensities.append(0)

            ids.append(f'{i}_{j}')
            all_mzs.append(mz)
            all_intensities.append(np.mean(intensities))

            if len(rts) > 1:
                intensities = np.array(intensities)
                norm_intensities = intensities / np.max(intensities)

                if not all(x == 0 for x in precursor_intensities):
                    precursor_intensities = np.array(precursor_intensities)
                    norm_precursor_intensities = precursor_intensities / np.max(precursor_intensities)

                    precursor_spectrum = Spectrum(
                        mz=np.array(precursor_rts),
                        intensities=np.array(norm_precursor_intensities)
                    )
                    sub_spectrum = Spectrum(
                        mz=np.array(rts),
                        intensities=np.array(norm_intensities),
                    )

                    cosine_h = CosineHungarian(tolerance=0)  # Cosine similarity
                    score1 = cosine_h.pair(precursor_spectrum, sub_spectrum)  # MatchMS similarity with intensity weighting
                    similarity1 = score1.item()[0]
                    similarity2, _ = pearsonr(norm_intensities, norm_precursor_intensities)

                    if similarity2 >= similarity_threshold2 or similarity1 >= similarity_threshold1:
                        target_mzs2.append(mz)
                        target_intensities2.append(np.mean(intensities[intensities != 0]))
    if save_info:
        df = pd.DataFrame({
            'id': ids,
            'mz': all_mzs,
            'mean_intensity': all_intensities,
        })
        df.to_csv(os.path.join(path, f'{path[-11:]}.csv'))

    return target_mzs2, target_intensities2


# function to merge the target mzs
def merge_target_mz(target_mzs, target_intensities, target_mz):
    target_mzs, target_intensities = np.array(target_mzs), np.array(target_intensities)
    sorted_indices = np.argsort(target_mzs)
    target_mzs = list(target_mzs[sorted_indices])
    target_intensities = list(target_intensities[sorted_indices])

    precursor_mz_int_num = math.floor(target_mz)
    found_idx = []
    new_target_mzs = []
    new_target_intensities = []
    for i, mz in enumerate(target_mzs):
        if i not in found_idx:
            int_num = math.floor(mz)
            indices = [j for j in range(len(target_mzs)) if int_num <= math.floor(target_mzs[j]) <= int_num + 1 and
                       math.floor(target_mzs[j]) < precursor_mz_int_num - 1]
            if len(indices) != 0:
                found_idx.extend(indices)
                intensities = [target_intensities[j] for j in indices]
                # intensity = np.mean(intensities)
                intensity = np.max(intensities)   # Use the maximum intensity
                new_target_mzs.append(mz)
                new_target_intensities.append(intensity)
            elif int_num < precursor_mz_int_num - 1:
                found_idx.append(i)
                new_target_mzs.append(mz)
                new_target_intensities.append(target_intensities[i])
    return new_target_mzs, new_target_intensities


def merge_mz(mzs, intensities, target_mz, name, accession, path, ppm_threshold=10, is_plot=True):
    new_mzs = []
    new_intensities = []

    for i in range(len(mzs)):
        mz_array = mzs[i]
        intensity_array = intensities[i]

        mz_array = mz_array[intensity_array != 0]   # remove zero intensity
        intensity_array = intensity_array[intensity_array != 0]

        sorted_indices = np.argsort(mz_array)
        mz_array = mz_array[sorted_indices]
        intensity_array = intensity_array[sorted_indices]

        new_mz_array = []
        new_intensity_array = []
        found_ids = []
        for j in range(mz_array.shape[0]):
            if j not in found_ids:
                mz = mz_array[j]
                ppm = np.abs(mz_array - mz) / mz_array * 10 ** 6
                if np.min(ppm) <= ppm_threshold:
                    position = ppm <= ppm_threshold
                    found_ids.extend(np.where(position)[0].tolist())
                    average_intensity = np.max(intensity_array[position])  # Use the maximum intensity
                    new_mz_array.append(mz)
                    new_intensity_array.append(average_intensity)
                else:
                    found_ids.append(j)
                    new_mz_array.append(mz)
                    new_intensity_array.append(intensity_array[j])
        new_mzs.append(np.array(new_mz_array))
        new_intensities.append(np.array(new_intensity_array))
        if is_plot:
            fig, ax = plt.subplots(1, 2, figsize=(10, 7))
            ax[0].vlines(mz_array, 0, intensity_array, colors="green")
            ax[0].set_title("before merging mz")
            ax[1].vlines(new_mz_array, 0, new_intensity_array, colors="orange")
            ax[1].set_title("after merging mz -- ppm_threshold = 10")
            os.makedirs(os.path.join(path, accession), exist_ok=True)
            fig.suptitle(f"name:{name}\n"
                         f"precursor_mz:{round(target_mz, 4)}\n ")
            plt.savefig(os.path.join(os.path.join(path, accession), f'{i}.png'))
            plt.close()

    return new_mzs, new_intensities


def merge_target_mz2(target_mzs, target_intensities):
    target_mzs, target_intensities = np.array(target_mzs), np.array(target_intensities)

    sorted_indices = np.argsort(target_mzs)
    target_mzs = list(target_mzs[sorted_indices])
    target_intensities = list(target_intensities[sorted_indices])

    found_idx = []
    new_target_mzs = []
    new_target_intensities = []
    for i, mz in enumerate(target_mzs):
        if i not in found_idx:
            int_num = math.floor(mz)
            indices = [j for j in range(len(target_mzs)) if int_num <= math.floor(target_mzs[j]) < int_num + 1]
            if len(indices) != 0:
                found_idx.extend(indices)
                intensities = [target_intensities[j] for j in indices]
                intensity = np.mean(intensities)
                # intensity = np.max(intensities)   # Use the maximum intensity
                new_target_mzs.append(math.floor(mz) + 0.5)
                new_target_intensities.append(intensity)
    return new_target_mzs, new_target_intensities


def merge_target_mz3(target_mzs, target_intensities, ppm_threshold=10):
    mz_array = np.array(target_mzs)
    intensity_array = np.array(target_intensities)
    sorted_indices = np.argsort(mz_array)
    mz_array = mz_array[sorted_indices]
    intensity_array = intensity_array[sorted_indices]

    new_mz_array = []
    new_intensity_array = []
    found_ids = []
    for j in range(mz_array.shape[0]):
        if j not in found_ids:
            mz = mz_array[j]
            ppm = np.abs(mz_array - mz) / mz_array * 10 ** 6
            if np.min(ppm) <= ppm_threshold:
                position = ppm <= ppm_threshold
                found_ids.extend(np.where(position)[0].tolist())
                average_intensity = np.mean(intensity_array[position])
                # average_intensity = np.max(intensity_array[position])  # Use the maximum intensity
                new_mz_array.append(mz)
                new_intensity_array.append(average_intensity)
            else:
                found_ids.append(j)
                new_mz_array.append(mz)
                new_intensity_array.append(intensity_array[j])

    return list(new_mz_array), list(new_intensity_array)


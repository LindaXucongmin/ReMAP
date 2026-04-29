# Noise removal and peak-shape utilities: consecutive-region detection, peak-shape checks, and peak-width estimation
import numpy as np
from sklearn.linear_model import LinearRegression
import scipy.stats as stats


# Find the consecutive non-zero region in rt-intensity that contains target_rt
def find_consecutive_region(rt, intensity, target_rt):
    sorted_indices = np.argsort(rt)
    rt = rt[sorted_indices]
    intensity = intensity[sorted_indices]

    rt, intensity = list(rt), list(intensity)
    target_rt = float(target_rt)
    target_rt_idx = [i for i in range(len(rt)) if rt[i] == target_rt][0]

    is_consecutive = False
    consecutive_regions = []  # Consecutive regions
    for i in range(len(rt)):
        if i != len(rt)-1:  # Skip the last rt value first
            if intensity[i] != 0:  # If the current rt has non-zero intensity
                if not is_consecutive:  # If we are not currently inside a consecutive region
                    if intensity[i+1] != 0:
                        is_consecutive = True
                        region = []
                        region.extend([i, i+1])
                else:  # If we are already inside a consecutive region
                    region.append(i)
            else:
                if is_consecutive:
                    consecutive_regions.append(region)
                    is_consecutive = False
    if is_consecutive:
        consecutive_regions.append(region)

    if len(consecutive_regions) != 0:
        target_rt_region = [region for region in consecutive_regions if target_rt_idx in region]
        if len(target_rt_region) != 0:
            return target_rt_region[0]
        else:
            return []
    else:
        return []


# Peak-shape check function 1
def check_peak_shape_near_rt1(rt, intensity, target_rt, window_size=0.5):
    """
    Check whether the signal forms a peak shape near target_rt.

    Args:
        rt: Retention-time array.
        intensity: Signal-intensity array.
        target_rt: Target retention time.
        window_size: Neighborhood half-width around target_rt.

    Returns:
        bool: True when a peak shape is detected near target_rt.
    """
    # Sort by rt in ascending order first
    sorted_indices = np.argsort(np.array(rt))
    rt = np.array(rt)[sorted_indices]
    intensity = np.array(intensity)[sorted_indices]

    rt = rt[intensity != 0]  # Remove zero-intensity entries
    intensity = intensity[intensity != 0]
    rt, intensity = list(rt), list(intensity)  # Convert to lists
    if len(rt) != 0 and len(intensity) != 0:
        rt, intensity = np.array(rt), np.array(intensity)

        window_mask1 = (rt >= target_rt - window_size) & (rt < target_rt)
        window_mask2 = (rt <= target_rt + window_size) & (rt > target_rt)

        first_rt = rt[window_mask1].reshape(-1, 1)
        first_intensity = list(intensity[window_mask1])

        second_rt = rt[window_mask2].reshape(-1, 1)
        second_intensity = list(intensity[window_mask2])

        if len(first_intensity) != 0 and len(second_intensity) != 0:
            model = LinearRegression()
            model.fit(first_rt, first_intensity)
            slope1 = model.coef_[0]  # Compute the slope of the first half

            model = LinearRegression()
            model.fit(second_rt, second_intensity)
            slope2 = model.coef_[0]  # Compute the slope of the second half

            tau1, p_value1 = stats.kendalltau(first_rt, first_intensity)  # Kendall tau significance check
            tau2, p_value2 = stats.kendalltau(second_rt, second_intensity)  # Kendall tau significance check

            if slope1 > 0 and slope2 < 0:  # The first half increases and the second half decreases
                if p_value1 <= 0.05 and p_value2 <= 0.05:
                    is_peak_shape = True
                else:
                    is_peak_shape = False
            else:
                is_peak_shape = False
        else:
            is_peak_shape = False
    else:
        is_peak_shape = False
    return is_peak_shape


# Peak-shape check function 2
def check_peak_shape_near_rt2(rt, intensity, target_rt, target_rt_region, scan_threshold=5, intensity_threshold=0.1):
    # This method does not require removing zero-intensity values
    target_rt = float(target_rt)

    rt, intensity = list(rt), list(intensity)  # Convert to lists

    if len(target_rt_region) == 0:
        return [False]
    else:
        target_rt_region = sorted(target_rt_region)
        rt = [rt[idx] for idx in target_rt_region]
        intensity = [intensity[idx] for idx in target_rt_region]

        # Find the baseline (or minimum) positions on both sides of target_rt to determine the scan span of the peak
        target_rt_idx = [i for i in range(len(rt)) if rt[i] == target_rt][0]

        max_intensity = max(intensity)  # Highest point
        # Search to the right: find the nearest low-signal point to the right of target_rt as the right boundary
        if len([intensity[i] for i in range(len(rt)) if rt[i] > target_rt]) == 0:
            idx2 = target_rt_idx + 1  # No data points on the right; use target_rt_idx + 1
        else:
            min_upper_value1 = (0, 0, 0)  # (index, rt value, distance from target_rt)
            min_intensity1 = min([intensity[i] for i in range(len(rt)) if rt[i] > target_rt])  # Lowest point
            ratio1 = min_intensity1 / max_intensity
            if ratio1 <= 0.1:
                indices1 = [i for i in range(len(intensity)) if intensity[i] <= max_intensity * intensity_threshold]
            else:
                indices1 = [i for i in range(len(intensity)) if intensity[i] <= min_intensity1]
            for idx in indices1:
                if rt[idx] - target_rt > 0:
                    if min_upper_value1[2] == 0:
                        min_upper_value1 = (idx, rt[idx], rt[idx] - target_rt)
                    if rt[idx] - target_rt < min_upper_value1[2]:
                        min_upper_value1 = (idx, rt[idx], rt[idx] - target_rt)
            idx2 = min_upper_value1[0] + 1

        # Search to the left: find the nearest low-signal point to the left of target_rt as the left boundary
        if len([intensity[i] for i in range(len(rt)) if rt[i] < target_rt]) == 0:
            idx1 = target_rt_idx  # No data points on the left
        else:
            max_lower_value1 = (0, 0, 0)  # (index, rt value, distance from target_rt)
            min_intensity2 = min([intensity[i] for i in range(len(rt)) if rt[i] < target_rt])
            ratio2 = min_intensity2 / max_intensity
            if ratio2 <= 0.1:
                indices2 = [i for i in range(len(intensity)) if intensity[i] <= max_intensity * intensity_threshold]
            else:
                indices2 = [i for i in range(len(intensity)) if intensity[i] <= min_intensity2]

            for idx in indices2:
                if rt[idx] - target_rt < 0:
                    if max_lower_value1[2] == 0:
                        max_lower_value1 = (idx, rt[idx], rt[idx] - target_rt)
                    if rt[idx] - target_rt > max_lower_value1[2]:
                        max_lower_value1 = (idx, rt[idx], rt[idx] - target_rt)

            idx1 = max_lower_value1[0]

        scan_differ_1 = idx2 - idx1  # Number of scans covered by the peak

        if scan_differ_1 < scan_threshold:  # If the scan count is too small, do not treat it as a peak
            is_peak_shape = False
            return [scan_differ_1, is_peak_shape]
        else:
            is_peak_shape = True
            return [is_peak_shape]


# Compute rt, intensity, ms1_mzs, and ms1_intensities within the peak-width window
# Use the same boundary search logic as check_peak_shape_near_rt2, but return the sliced data instead of a boolean decision
def calculate_peak_width(rt, intensity, ms1_mzs, ms1_intensities, target_rt, target_rt_region, intensity_threshold=0.1):

    target_rt = float(target_rt)   # Convert to float
    rt, intensity = list(rt), list(intensity)  # Convert to lists

    target_rt_region = sorted(target_rt_region)  # Sort target_rt_region in ascending order
    # Keep only rt and intensity values inside the consecutive region
    rt = [rt[idx] for idx in target_rt_region]
    intensity = [intensity[idx] for idx in target_rt_region]
    ms1_mzs = [ms1_mzs[idx] for idx in target_rt_region]
    ms1_intensities = [ms1_intensities[idx] for idx in target_rt_region]

    target_rt_idx = [i for i in range(len(rt)) if rt[i] == target_rt][0]

    max_intensity = max(intensity)  # Highest point
    if len([intensity[i] for i in range(len(rt)) if rt[i] > target_rt]) == 0:
        idx2 = target_rt_idx + 1
    else:
        min_upper_value1 = (0, 0, 0)
        min_intensity1 = min([intensity[i] for i in range(len(rt)) if rt[i] > target_rt])  # Lowest point
        ratio1 = min_intensity1 / max_intensity
        if ratio1 <= 0.1:
            indices1 = [i for i in range(len(intensity)) if intensity[i] <= max_intensity * intensity_threshold]
        else:
            indices1 = [i for i in range(len(intensity)) if intensity[i] <= min_intensity1]
        for idx in indices1:
            if rt[idx] - target_rt > 0:
                if min_upper_value1[2] == 0:
                    min_upper_value1 = (idx, rt[idx], rt[idx] - target_rt)
                if rt[idx] - target_rt < min_upper_value1[2]:
                    min_upper_value1 = (idx, rt[idx], rt[idx] - target_rt)
        idx2 = min_upper_value1[0] + 1

    if len([intensity[i] for i in range(len(rt)) if rt[i] < target_rt]) == 0:
        idx1 = target_rt_idx
    else:
        max_lower_value1 = (0, 0, 0)
        min_intensity2 = min([intensity[i] for i in range(len(rt)) if rt[i] < target_rt])
        ratio2 = min_intensity2 / max_intensity
        if ratio2 <= 0.1:
            indices2 = [i for i in range(len(intensity)) if intensity[i] <= max_intensity * intensity_threshold]
        else:
            indices2 = [i for i in range(len(intensity)) if intensity[i] <= min_intensity2]

        for idx in indices2:
            if rt[idx] - target_rt < 0:
                if max_lower_value1[2] == 0:
                    max_lower_value1 = (idx, rt[idx], rt[idx] - target_rt)
                if rt[idx] - target_rt > max_lower_value1[2]:
                    max_lower_value1 = (idx, rt[idx], rt[idx] - target_rt)

        idx1 = max_lower_value1[0]

    return rt[idx1:idx2], intensity[idx1:idx2], ms1_mzs[idx1:idx2], ms1_intensities[idx1:idx2]












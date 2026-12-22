'''
This module has two goals:
1. Match each m/z in the tissue data to candidate metabolites in the reference network, decide sure/unsure labels based on unique fragments observed in the current experiment, and save the metabolite-level inference results (meta_inferance_results);
2. Classify the node type matched to each m/z in the tissue data (fragment only, metabolite only, or both), and save that result as everymz_matching_nodes;
In addition, filter out every m/z value and fragment node unrelated to the inferred metabolites.
'''

import numpy as np
from collections import defaultdict
import os
import json
from tqdm import tqdm
from pathlib import Path
import logging
import yaml
from scipy import stats
import matplotlib.pyplot as plt

import sys
# Add the repository root to sys.path so local modules can be imported
root = str(Path(__file__).resolve().parents[1])
if root not in sys.path:
    sys.path.insert(0, root)


def read_aligned_msi(path, with_intensity):
    """Read a shared mass axis and keep intensities in measured pixel order."""
    from pyimzml.ImzMLParser import ImzMLParser

    with open(Path(path).with_suffix(".ibd"), "rb") as binary:
        reader = ImzMLParser(str(path), ibd_file=binary)
        if not reader.coordinates:
            raise ValueError(f"No pixels in {path}")
        axis, first = reader.getspectrum(0)
        if not axis.size or not np.isfinite(axis).all() or np.any(axis <= 0):
            raise ValueError(f"Expected a nonempty, positive, finite m/z axis in {path}")
        if np.unique(axis).size != axis.size:
            raise ValueError("Duplicate m/z values. Align the sample before inference.")
        observed = np.zeros(len(axis), dtype=bool)
        if with_intensity:
            matrix = np.empty((len(reader.coordinates), len(axis)), dtype=first.dtype)
        for i in range(len(reader.coordinates)):
            mz, signal = reader.getspectrum(i)
            if not np.array_equal(mz, axis) or len(signal) != len(axis):
                raise ValueError(f"Pixel {i} has a different m/z axis. Run MSI alignment first.")
            if not np.isfinite(signal).all():
                raise ValueError(f"Non-finite intensity in pixel {i}")
            observed |= signal > 0
            if with_intensity:
                matrix[i] = signal
    images = {float(m): matrix[:, j] for j, m in enumerate(axis)} if with_intensity else None
    return axis[observed].tolist(), images


class InferanceDataProcessor:
    def __init__(self, 
                 data_paths,
                 config,
                 save_dir, 
                 sample_name, 
                 is_pie_figure=False,
                 is_dot_figure=False,
             
                 msi_filter=False,
                 is_normalize=False,
                 second_modify=False,
           
                 **kwargs):
        self.data_paths = data_paths
        self.config = config
        self.save_dir = save_dir
        self.sample_name = sample_name
        
        self.is_pie_figure = is_pie_figure
        self.is_dot_figure = is_dot_figure

        self.msi_filter = msi_filter
        self.second_modify = second_modify
        self.is_normalize = is_normalize
        
        self.ppm_threshold = config.get('ppm_threshold', 20)

        # Internal state variables
        self.reference = None
        self.hmdb_data = None
        self.raw_data = {}
        self.msi = None
        self.matches = None
        self.processed_data = None
        self.inferance_results = None

        logging.basicConfig(level=logging.INFO)
        self.logger = logging.getLogger("MSInference")

    def load_config_data(self):
        """Load all external reference files required by the config."""
        ref_path = self.config.get('reference_network_path')
        hmdb_path = self.config.get('hmdb_info_path')

        if not (ref_path and hmdb_path):
            raise ValueError("Config must include reference_network_path and hmdb_info_path")
            
        with open(ref_path, 'r', encoding='utf-8') as f:
            self.reference = json.load(f)
        with open(hmdb_path, 'r', encoding='utf-8') as f:
            self.hmdb_data = json.load(f)

    def load_sample_data(self):
        """Load the sample-side m/z array and MSI payload."""
        mz_path = Path(self.data_paths['mz_array'])
        need_images = self.msi_filter or self.second_modify
        msi_path = Path(self.data_paths.get('msi_data') or mz_path)
        if mz_path.suffix.lower() == ".imzml":
            values, self.msi = read_aligned_msi(mz_path, need_images and mz_path == msi_path)
        else:
            with mz_path.open(encoding="utf-8") as stream:
                data = json.load(stream)
            if isinstance(data, dict) and "mz_array" not in data:
                raise ValueError("Expected a JSON array or an object containing mz_array")
            values = data["mz_array"] if isinstance(data, dict) else data
        mzs = np.asarray(values, dtype=float)
        if mzs.ndim != 1 or not mzs.size or not np.all(np.isfinite(mzs) & (mzs > 0)):
            raise ValueError("Expected a nonempty array of positive, finite m/z values.")
        # Preserve sample order for tied ppm matches.
        self.raw_data = {"mz_array": list(dict.fromkeys(mzs.tolist()))}
        if need_images and self.msi is None:
            if not self.data_paths.get("msi_data"):
                raise ValueError("For JSON masses, provide data_paths.msi_data or disable msi_filter and second_modify")
            if msi_path.suffix.lower() == ".imzml":
                _, self.msi = read_aligned_msi(msi_path, True)
            else:
                with msi_path.open(encoding="utf-8") as stream:
                    images = json.load(stream)
                if not isinstance(images, dict):
                    raise ValueError("Expected a JSON mapping from m/z to pixel intensities")
                self.msi = {float(m): np.asarray(img, dtype=float) for m, img in images.items()}
                shapes = {img.shape for img in self.msi.values()}
                if len(shapes) != 1 or any(img.ndim == 0 or not img.size or not np.isfinite(img).all()
                                           for img in self.msi.values()):
                    raise ValueError("MSI intensity arrays must be nonempty, finite and have the same shape")
        if need_images and not set(mzs).issubset(self.msi):
            raise ValueError("MSI intensities must cover every requested m/z.")

    def process(self):
        """Run the main processing workflow in the original algorithm order."""
        print(f"Starting data processing for sample: {self.sample_name}")
        os.makedirs(self.save_dir, exist_ok=True)
        
        self.load_config_data()
        self.load_sample_data()

        self.match_every_mz()
        self.filter_mzs()
        self.inferance_mz()

        if self.msi_filter:
            self.filter_MSI()

        processed_data = self.processed_data
        print(
            f"Final counts: {len(processed_data['only_M'])} metabolite-only m/z values,",
            f"{len(processed_data['M_and_F'])} m/z values that are both metabolites and fragments,",
            f"and {len(processed_data['only_F'])} fragment-only m/z values.")
        
        self.save_data()

        if self.is_pie_figure:
            self.draw_pie_figure()
        if self.is_dot_figure:
            self.draw_dot_figure()

    def match_every_mz(self):
        """Match every sample m/z value against the reference network."""
        mzs = self.raw_data.get('mz_array', [])
        reference = self.reference
        matches = defaultdict(list)
        # Search sorted masses but retain reference order for tied candidates.
        index = sorted((v, i) for i, node in enumerate(reference["nodes"]) for v in node["values"])
        masses = np.asarray([v for v, _ in index])
        for mz in tqdm(mzs, desc="Matching m/zs"):
            delta = mz * self.ppm_threshold / 1e6
            lo = masses.searchsorted(np.nextafter(mz - delta, -np.inf))
            hi = masses.searchsorted(np.nextafter(mz + delta, np.inf), side="right")
            for i in sorted({i for _, i in index[lo:hi]}):
                node = reference["nodes"][i]
                frag_values = np.asarray(node["values"])
                ppm = np.abs(frag_values - mz) / mz * 1e6
                if np.min(ppm) <= self.ppm_threshold:
                    node_match = node.copy()
                    node_match["match_node_mz"] = frag_values[ppm == np.min(ppm)][0]
                    node_match["match_ppm_value"] = np.min(ppm)
                    matches[str(mz)].append(node_match)
        self.matches = matches
        print(f"Matched {len(matches)} sample m/z values to nodes in the reference network.")

    def filter_mzs(self):
        """Deduplicate node assignments while preserving the original matching behavior."""
        matches = self.matches
        all_metas_ids = set([m["from_id"] for match in matches.values() for m in match if m["origin"] == "metabolite"])

        # Phase 1: basic ownership filtering
        new_matches = defaultdict(list)
        for mz, match in tqdm(matches.items(), desc="Filtering phase 1"):
            for m in match:
                if m["origin"] == "fragment":
                    if m["from_id"] in all_metas_ids:
                        new_matches[mz].append(m)
                else:
                    new_matches[mz].append(m)
        matches = new_matches

        # Phase 2: within-group uniqueness
        for mz, match in matches.items():
            found = set()
            clean = []
            for m in match:
                if (m["from_id"], m["origin"]) not in found:
                    clean.append(m)
                    found.add((m["from_id"], m["origin"]))
            matches[mz] = clean

        # Phase 3: deduplicate across m/z values by ppm (node IDs must be unique per m/z)
        node_id_matches = defaultdict(list)
        for mz, match in matches.items():
            for m in match:
                node_id_matches[str(m["id"])].append((m["match_ppm_value"], mz))

        remove_matches = defaultdict(list)
        for node_id_str, match_list in node_id_matches.items():
            ppms = [x[0] for x in match_list]
            min_idx = ppms.index(min(ppms))
            target_mz = str(match_list[min_idx][1])
            for i, x in enumerate(match_list):
                if i != min_idx:
                    rem_mz = str(x[1])
                    if rem_mz != target_mz:
                        for m in matches[rem_mz]:
                            if str(m["id"]) == node_id_str:
                                remove_matches[rem_mz].append(m)

        final_matches = {}
        for mz, match in matches.items():
            forbidden = remove_matches.get(mz, [])
            final_m = [m for m in match if m not in forbidden]
            if final_m:
                final_matches[mz] = final_m
        self.matches = final_matches

    def inferance_mz(self):
        """Infer metabolite-level assignments from the filtered match table."""
        matches = self.matches
        only_frag_matches = {mz: m for mz, m in matches.items() if not any(x["origin"]=="metabolite" for x in m)}
        meta_matches = {mz: m for mz, m in matches.items() if any(x["origin"]=="metabolite" for x in m)}

        unique_frag_nodes = []
        for match in only_frag_matches.values():
            if len(set(m["from_id"] for m in match)) == 1:
                unique_frag_nodes.extend(match)
        unique_metabolite_ids = set(m["from_id"] for m in unique_frag_nodes)
        
        sure_meta_ids = unique_metabolite_ids.copy()
        results = defaultdict(dict)

        for mz, match in meta_matches.items():
            results[mz]["sure"], results[mz]["unsure"] = [], []
            has_sure, not_shure_metas, meta_ids = False, [], set()
            for m in match:
                if m["origin"] == "metabolite":
                    if m["from_id"] in unique_metabolite_ids:
                        has_sure = True
                        results[mz]["sure"].append(m["from_id"])
                    else:
                        not_shure_metas.append(m)
                    meta_ids.add(m["from_id"])

            if not has_sure:
                if len(meta_ids) == 1:
                    ids = [m["from_id"] for m in not_shure_metas]
                    results[mz]["sure"].extend(ids)
                    sure_meta_ids.update(ids)
                else:
                    results[mz]["unsure"].extend([m["from_id"] for m in not_shure_metas])
            else:
                results[mz]["unsure"].extend([m["from_id"] for m in not_shure_metas])

        self.inferance_results = results
        all_unsure = set([m["from_id"] for match in meta_matches.values() for m in match if m["from_id"] not in sure_meta_ids])

        # Classify matches into output groups
        def wrap_matches(sub_dict):
            out = defaultdict(list)
            for mz, match in sub_dict.items():
                for m in match:
                    m_copy = m.copy()
                    fid = m_copy["from_id"]
                    m_copy["from_id"] = ("sure_" if fid in sure_meta_ids else "unsure_") + fid
                    out[mz].append(m_copy)
            return out

        only_meta_matches = {mz: match for mz, match in matches.items() if all(m["origin"] == "metabolite" for m in match)}
        meta_frag_matches = {mz: match for mz, match in matches.items() if any(m["origin"] == "fragment" for m in match) and any(m["origin"] == "metabolite" for m in match)}

        self.processed_data = {
            "only_M": wrap_matches(only_meta_matches),
            "M_and_F": wrap_matches(meta_frag_matches),
            "only_F": wrap_matches(only_frag_matches)
        }

        new_matches = self.processed_data
        if self.second_modify:  # to give second inferance by comparing metabolite and its precursors' signal values
            msi = self.msi
            p_mzs = {}
            for mz, match in new_matches['only_M'].items():
                for m in match:
                    p_mzs[m['from_id'].replace("unsure_", "").replace("sure_", "")] = mz
            for mz, match in new_matches['M_and_F'].items():
                for m in match:
                    if m["origin"] == "metabolite":
                        p_mzs[m['from_id'].replace("unsure_", "").replace("sure_", "")] = mz

            to_delete = []
            for mz, match in new_matches['M_and_F'].items():
                meta_ids = set([m['from_id'].replace("unsure_", "").replace("sure_", "") for m in match if m['origin'] == "metabolite"])
        
                m_msi = msi[float(mz)]
                mother_ids = set([m['from_id'].replace("unsure_", "").replace("sure_", "") for m in match if m['origin'] == "fragment"])
                satisfied = False
                for _id in mother_ids:
                    if _id not in p_mzs:
                        continue
                    p_mz = p_mzs[_id]
                    p_msi = msi[float(p_mz)]
                    mask = (p_msi != 0) & (m_msi != 0)
                    if np.any(mask):
                        if np.mean(p_msi[mask]) / np.mean(m_msi[mask]) > 0.2:
                            satisfied = True
                if not satisfied:
                    new_matches['only_M'][mz] = [m for m in match if m["origin"] == "metabolite"]   
                    to_delete.append(mz)
            if to_delete:
                for mz in to_delete:
                    del new_matches['M_and_F'][mz]
                   
            to_update = []
            for mz, match in new_matches['only_M'].items():
                meta_ids = set([m['from_id'].replace("unsure_", "").replace("sure_", "") for m in match])
                if len(meta_ids) != 1:
                    sure_matches = [m for m in match if "sure_" in m["from_id"] and "unsure_" not in m['from_id']]
                    if len(sure_matches) == 1:
                        to_update.append([mz, sure_matches])
            if to_update:
                for lst in to_update:
                    new_matches["only_M"][lst[0]] = lst[1]
            self.processed_data = new_matches

    def filter_MSI(self):
        """Filter MSI signals with the histogram-based intensity heuristic."""
        msi = self.msi
        if not msi: return
        processed_data = self.processed_data
        all_mzs = set()
        for _, matches in processed_data.items():
            for mz, _ in matches.items():
                all_mzs.add(float(mz))

        new_msi = {mz: img for mz, img in msi.items() if float(mz) in all_mzs}
        if not new_msi:
            self.msi = {}
            return
        new_means = {mz: np.log10(np.array(img).mean()+1) for mz, img in new_msi.items()}
        intensity_means = np.array(list(new_means.values()))
        mu, sigma = stats.norm.fit(intensity_means)

        plt.hist(intensity_means, bins='auto', density=True, alpha=0.6, color='g')
        x = np.linspace(min(intensity_means), max(intensity_means), 100)
        if sigma > 0:
            plt.plot(x, stats.norm.pdf(x, mu, sigma), 'r--')
        plt.xlabel("mean intensity")
        plt.ylabel("density")
        plt.title("m/z spatial signal distribution")
        plt.savefig(os.path.join(self.save_dir, f'{self.sample_name}_histogram.png'))
        plt.close()

        threshold_lower = mu - 2*sigma
        filtered_msi = {}
        right_mzs = set()
        for mz, img in new_msi.items():
            if threshold_lower <= np.log10(np.array(img).mean()+1):
                filtered_msi[mz] = img
                right_mzs.add(float(mz))
        self.msi = filtered_msi  # Trim the MSI payload in sync (matches original behavior)

        new_processed_data = {}
        for condition, matches in processed_data.items():
            new_matches = {}
            for mz, match in matches.items():
                if float(mz) in right_mzs:
                    new_matches[mz] = match
            new_processed_data[condition] = new_matches
        self.processed_data = new_processed_data

        remove_mzs = set()
        for mz in self.inferance_results:
            if float(mz) not in right_mzs: remove_mzs.add(mz)
        self.inferance_results = {k: v for k, v in self.inferance_results.items() if k not in remove_mzs}

    def save_data(self):
        with open(os.path.join(self.save_dir, f'{self.sample_name}_meta_inferance_results.json'), 'w') as f:
            json.dump(self.inferance_results, f, indent=2)
        with open(os.path.join(self.save_dir, f'{self.sample_name}_everymz_matching_nodes.json'), 'w') as f:
            json.dump(self.processed_data, f, indent=2)

    def draw_dot_figure(self):
        from fig_draw import DotMz
        nd = {m_id: (e.get('name') or [m_id])[0] for e in self.hmdb_data for m_id in e['id']}
        for sbn, sbd in self.processed_data.items():
            DotMz.draw_dot(sbd, os.path.join(self.save_dir, f'{self.sample_name}_{sbn}'), nd)

    def draw_pie_figure(self):
        from fig_draw import Pie
        cts = [len(self.processed_data[k]) for k in ('only_M', 'only_F', 'M_and_F')]
        if sum(cts):
            Pie.plot_pie(cts, ['Only M', 'Only F', 'M and F'], os.path.join(self.save_dir, f'{self.sample_name}_mzPie.pdf'), title=self.sample_name)


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Metabolite inference engine")
    parser.add_argument("--config", type=str, required=True, help="Path to the YAML configuration file")
    parser.add_argument("--sample_name", type=str, help="Override the sample name from config")
    args = parser.parse_args()
    with open(args.config, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    sn = args.sample_name or cfg.get("sample_name", "sample")
    settings = {**cfg, **cfg.get("config", {}), **cfg.get("algorithm_params", {})}
    flags = ("msi_filter", "second_modify", "is_dot_figure", "is_pie_figure")
    processor = InferanceDataProcessor(
        data_paths=cfg["data_paths"],
        config=settings,
        save_dir=cfg.get("save_dir", "./results"),
        sample_name=sn,
        **{key: settings[key] for key in flags if key in settings},
    )
    processor.process()


if __name__ == "__main__":
    main()

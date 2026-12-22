"""
Database-integration utilities for merging multiple MS2 sources and building a reference network.
"""
import matplotlib.pyplot as plt
import numpy as np
from pyteomics import mass
from collections import defaultdict
from networkx.readwrite import json_graph
import networkx as nx
import json
import json_tricks
import os


# Set plotting fonts so PDF/PS exports remain compatible
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42


class DbMiner:
    """
    Integrate MS2 evidence from multiple databases and build a reference network.

    Args:
        config: Runtime configuration dictionary.
        category: Metabolite category name to process.
    """

    def __init__(self, config, category):
        self.ionization_mode = None
        self.config = config
        self.peak_pick_params = None
        self.spectrums = None
        self.hmdb_data = None
        self.ppm_threshold = None
        self.integrate_db = False
        self.golden_db = None
        self.common_db = None
        self.db_names = None
        self.min_db_num = None
        self.save_path = None
        self.all_paths = None
        self.category = category

    def _calculate_precursor_mz(self, formula):
        charge = -1 if "neg" in self.ionization_mode else 1
        return mass.calculate_mass(formula, charge=charge)

    def _dump_json(self, path, data, use_json_tricks=False, indent=2):
        with open(path, "w", encoding="utf-8") as file:
            if use_json_tricks:
                json_tricks.dump(data, file, indent=indent)
            else:
                json.dump(data, file, indent=indent)

    def process(self):
        """Load the config and dispatch to single-source or multi-source processing."""
        self.load_config()
        if not self.integrate_db:
            ms2_sources = self.baseprocess(self.all_paths[0], self.db_names[0])
            self._dump_json(
                f"{self.save_path}/{self.db_names[0]}_{self.ionization_mode}_ms2_data.json",
                ms2_sources,
                use_json_tricks=True,
                indent=4,
            )
        else:
            self.integrate_dbs()

    def baseprocess(self, data_path, data_name):
        """Process a single source and extract fragment m/z values after peak picking."""
        self.get_spectrums(data_path)
        peak_pick_params = self.peak_pick_params
        hmdb_data = self.hmdb_data
        spectrums = self.spectrums
        ms2_sources = []
        for hmdb_id, spectrum in spectrums.items():
            hmdb_id = hmdb_id.split("_")[0]
            formula = [x for x in hmdb_data if hmdb_id in x["id"]][0]["formula"]
            precursor_mz = self._calculate_precursor_mz(formula)

            mzs, intensities = spectrum[0], spectrum[1]
            save_path = os.path.join(self.save_path, 'peak_picking', data_name)
            os.makedirs(save_path, exist_ok=True)
            roots, _ = self.peak_pick(mzs, intensities, save_path, **peak_pick_params)
            if not roots:
                continue

            frag_mzs = []
            for root in roots:
                frag_mz = root['mz']
                if int(frag_mz) < int(precursor_mz) - 1:
                    frag_mzs.append(frag_mz)
            if frag_mzs:
                frag_mzs = sorted(frag_mzs)
                ms2_sources.append({
                    'accession': hmdb_id,
                    'status': self.ionization_mode,
                    'spectrum': frag_mzs,
                })
        return ms2_sources

    def integrate_dbs(self):
        """Merge all configured sources and save the combined fragment set and graph."""
        ms2_data = defaultdict(list)
        datas = []
        for i, db_path in enumerate(self.all_paths):
            if self.db_names[i] not in self.golden_db:
                ms2_sources = self.baseprocess(data_path=db_path, data_name=self.db_names[i])
            else:
                with open(db_path, 'r') as file:
                    ms2_sources = json.load(file)

            if self.db_names[i] in self.golden_db:
                ms2_data = ms2_sources
            else:
                datas.append(ms2_sources)

        for accession, frag_mzs in ms2_data.items():
            ms2_data[accession] = sorted(frag_mzs)
        ms2_data = self.merge(datas=datas, target_dict=ms2_data,
                              ppm_threshold=self.ppm_threshold, min_db_num=self.min_db_num)
        ms2_data = self.build_frag_list(ms2_data, ppm_threshold=self.ppm_threshold)

        # Compute the precursor m/z for each metabolite
        id_values = {}
        hmdb_data = self.hmdb_data
        for accession in ms2_data.keys():
            formula = [x for x in hmdb_data if accession in x["id"]][0]["formula"]
            id_values[accession] = self._calculate_precursor_mz(formula)

        G = self.build_network(ms2_data, id_values=id_values, ppm_threshold=self.ppm_threshold)
        self._dump_json(
            f"{self.save_path}/{self.ionization_mode}_{self.category}_merged_ms2_data.json",
            ms2_data,
            use_json_tricks=True,
            indent=4,
        )

        data = json_graph.node_link_data(G)
        self._dump_json(
            f"{self.save_path}/{self.ionization_mode}_{self.category}_reference_network.json",
            data,
        )

    def peak_pick(self, mz, intensity, save_path,
                  sn=1/3, threshold=0.05, fraction=1/5, proximity=2,
                  max_peak_width=1.5, is_double=False,
                  draw_peak_fig=False, max_savefig_num=500):
        """Detect candidate peaks, merge child peaks, and return root peaks plus parent links."""
        mz = np.asarray(mz)
        y = np.asarray(intensity)

        if y.size == 0:
            return [], {}
        if np.min(y) > sn * np.max(y):
            return [], {}

        n = len(y)
        max_y = np.max(y)

        # ---- Step 1: candidate peak detection (sparse peaks + shape-based peaks) ----
        cands = []
        for i in range(n):
            h = y[i]
            if h < max_y * threshold:
                continue

            # Sparse single-point peak detection
            left_mz = mz[i] - proximity
            right_mz = mz[i] + proximity
            mask = (mz >= left_mz) & (mz <= right_mz)
            region = y[mask]

            if np.count_nonzero(region) == 1:
                cands.append({"idx": i, "mz": mz[i], "intensity": h, "is_sparse": True})
                continue

            # Shape-based peak detection
            cutoff = h * fraction

            j = i - 1
            left_ok = True
            while j >= 0 and y[j] >= cutoff:
                if y[j] > h:
                    left_ok = False
                    break
                j -= 1

            j = i + 1
            right_ok = True
            while j < n and y[j] >= cutoff:
                if y[j] > h:
                    right_ok = False
                    break
                j += 1

            if is_double:
                peak_ok = left_ok and right_ok
            else:
                peak_ok = left_ok or right_ok

            left_mz = mz[i] - max_peak_width
            right_mz = mz[i] + max_peak_width
            mask = (mz >= left_mz) & (mz <= right_mz)
            region = y[mask]
            nonzero_neighbors = np.count_nonzero(region) - 1

            if nonzero_neighbors <= 0:
                peak_ok = False

            if peak_ok:
                cands.append({"idx": i, "mz": mz[i], "intensity": h, "is_sparse": False})

        if not cands:
            return [], {}

        # ---- Step 2: bottom-up merging ----
        cands.sort(key=lambda x: x["intensity"])
        parent_map = {c["idx"]: None for c in cands}

        # Precompute control bounds at the 1/fraction height level
        bounds = {}
        for c in cands:
            i = c["idx"]
            h = c["intensity"]
            if c["is_sparse"]:
                bounds[i] = (i, i)
                continue
            L = i
            while L - 1 >= 0 and y[L - 1] >= h * fraction and y[L - 1] <= h:
                L -= 1
            R = i
            while R + 1 < n and y[R + 1] >= h * fraction and y[R + 1] <= h:
                R += 1
            bounds[i] = (L, R)

        # Merge from smaller peaks into larger peaks
        for i, c in enumerate(cands):
            idx = c["idx"]
            if c["is_sparse"]:
                continue
            for j in range(i + 1, len(cands)):
                p = cands[j]
                if p["is_sparse"]:
                    continue
                p_idx = p["idx"]
                # Merge by dominance region
                L, R = bounds[p_idx]
                if L <= idx <= R:
                    parent_map[idx] = p_idx
                    break
                # Merge by local proximity
                if abs(mz[idx] - mz[p_idx]) <= proximity:
                    parent_map[idx] = p_idx
                    break

        # ---- Step 3: build the child-peak table ----
        children = defaultdict(list)
        for ch, paa in parent_map.items():
            if paa is not None:
                children[paa].append(ch)

        # ---- Step 4: recursively build the final control bounds ----
        def get_control_bounds(idx):
            L, R = bounds[idx]
            for c in children.get(idx, []):
                cL, cR = get_control_bounds(c)
                L = min(L, cL)
                R = max(R, cR)
            return L, R

        control_bounds = {}
        for c in cands:
            idx = c["idx"]
            control_bounds[idx] = get_control_bounds(idx)

        control_bounds = {
            idx: (mz[L], mz[R]) for idx, (L, R) in control_bounds.items()
        }

        # Root peaks are sparse peaks plus ordinary peaks that were not merged
        roots_idx = [c["idx"] for c in cands if parent_map[c["idx"]] is None]
        roots = sorted(
            [{"idx": i, "mz": mz[i], "intensity": y[i], "control_bounds": control_bounds[i]}
             for i in roots_idx],
            key=lambda x: x["mz"]
        )
        peak_mzs = [root["mz"] for root in roots]
        peak_intensities = [root["intensity"] for root in roots]

        if draw_peak_fig:
            os.makedirs(os.path.join(save_path, 'peaks_info'), exist_ok=True)
            num_figs = len(os.listdir(save_path))
            if num_figs <= max_savefig_num:
                plt.vlines(x=mz, ymin=0, ymax=intensity, colors="blue")
                plt.scatter(x=peak_mzs, y=peak_intensities, c="red")
                plt.savefig(os.path.join(save_path, f'{num_figs}.png'))
                plt.close()
                with open(os.path.join(save_path, 'peaks_info', f'{num_figs}.json'), 'w') as file:
                    json_tricks.dump(roots, file, indent=2)

        return roots, parent_map

    def merge(self, datas, target_dict, min_db_num=2, ppm_threshold=10):
        """Merge fragment evidence across databases using ppm and rounded-m/z matching."""
        all_data = []
        for data in datas:
            all_data = all_data + data
        accessions = list(set(x["accession"] for x in all_data))

        for accession in accessions:
            spectra = [np.array(x["spectrum"]) for x in all_data if x["accession"] == accession]

            if len(spectra) == 1:
                if accession in target_dict:
                    target_dict[accession].extend(spectra[0].tolist())
                else:
                    target_dict[accession] = spectra[0].tolist()
                continue

            found_mzs = set()
            fragments = set()
            rounded_spectra = [np.round(spec, 2) for spec in spectra]

            for i, spec in enumerate(spectra[:-1]):
                for frag in spec:
                    if frag in found_mzs:
                        continue
                    group = {frag}
                    num = 1
                    frag_round = round(frag, 2)

                    for j in range(i + 1, len(spectra)):
                        other = spectra[j]
                        ppm = np.abs(other - frag) / frag * 1e6
                        matched = other[ppm <= ppm_threshold]
                        if matched.size > 0:
                            num += 1
                            group.update(matched.tolist())
                        group.update(other[rounded_spectra[j] == frag_round].tolist())
                        if np.any(rounded_spectra[j] == frag_round):
                            num += 1

                    group.update(spec[(rounded_spectra[i] == frag_round) & (spec != frag)].tolist())
                    ppm = np.abs(spec - frag) / frag * 1e6
                    group.update(spec[(ppm <= ppm_threshold) & (spec != frag)].tolist())

                    if num >= min_db_num:
                        fragments.update(group)
                    found_mzs.update(group)

            if fragments:
                if accession in target_dict:
                    target_dict[accession].extend(sorted(fragments))
                else:
                    target_dict[accession] = sorted(fragments)
        return target_dict

    def build_frag_list(self, ms2_dict, ppm_threshold=10):
        """Group fragment lists for each metabolite by ppm and rounded-m/z similarity."""
        for accession in ms2_dict.keys():
            fragments = np.array(ms2_dict[accession])
            new_fragments = []
            found_mzs = set()
            for _, frag in enumerate(fragments):
                if frag in found_mzs:
                    continue
                group = set()
                ppm = np.abs(fragments - frag) / frag * 1e6
                group.update(fragments[ppm <= ppm_threshold].tolist())
                found_mzs.update(fragments[ppm <= ppm_threshold].tolist())

                round_result = fragments[np.round(fragments, 2) == round(frag, 2)]
                group.update(round_result.tolist())
                found_mzs.update(round_result.tolist())

                new_fragments.append(list(group))
            ms2_dict[accession] = new_fragments
        return ms2_dict

    def build_network(self, data_dict, id_values, ppm_threshold=10):
        """Build a metabolite-fragment reference graph from grouped fragment evidence."""
        G = nx.Graph()
        nodes = {}

        # Create fragment nodes
        for sample_id, groups in data_dict.items():
            for group in groups:
                node = (sample_id, tuple(sorted(group)))
                G.add_node(node, values=tuple(group), from_id=sample_id, origin="fragment")
                nodes.setdefault(sample_id, []).append(node)

        # Create metabolite nodes
        for sample_id, val in id_values.items():
            node = (sample_id, (val,))
            G.add_node(node, values=(val,), from_id=sample_id, origin="metabolite")
            nodes.setdefault(sample_id, []).append(node)

        # Add metabolite-to-fragment edges within the same sample_id
        for sample_id, node_list in nodes.items():
            metabolites = [n for n in node_list if G.nodes[n]["origin"] == "metabolite"]
            fragments = [n for n in node_list if G.nodes[n]["origin"] == "fragment"]
            for m in metabolites:
                for f in fragments:
                    G.add_edge(m, f, type="M to F")

        # Add ppm-matching edges
        value_index = []
        all_nodes = list(G.nodes())
        for idx, node in enumerate(all_nodes):
            for v in G.nodes[node]["values"]:
                value_index.append((v, idx))
        value_index.sort(key=lambda x: x[0])

        connected = set()
        for i, (val, idx_a) in enumerate(value_index):
            node_a = all_nodes[idx_a]
            values_a = np.array(G.nodes[node_a]["values"], dtype=float)
            ppm_range = val * ppm_threshold / 1e6

            j = i + 1
            while j < len(value_index) and value_index[j][0] - val <= ppm_range:
                idx_b = value_index[j][1]
                if idx_a != idx_b:
                    node_b = all_nodes[idx_b]
                    values_b = np.array(G.nodes[node_b]["values"], dtype=float)
                    if (node_a, node_b) not in connected and (node_b, node_a) not in connected:
                        diff_ppm = np.abs(values_a[:, None] - values_b) / values_a[:, None] * 1e6
                        if np.any(diff_ppm <= ppm_threshold):
                            G.add_edge(node_a, node_b, type="ppm")
                            connected.add((node_a, node_b))
                j += 1
        return G

    def get_spectrums(self, data_path):
        """Load spectral data from an npz or JSON file."""
        if ".npz" not in data_path and ".json" not in data_path:
            raise ValueError("Input data must be in npz or json format.")
        if ".npz" in data_path:
            spectrums = np.load(data_path, allow_pickle=True)
        else:
            with open(data_path, "r", encoding="utf-8") as file:
                spectrums = json.load(file)
        self.spectrums = spectrums

    def load_config(self):
        """Load parameters and external metadata from the config dictionary."""
        try:
            self.ppm_threshold = self.config["ppm_threshold"]
            self.integrate_db = self.config["integrate_db"]
            self.ionization_mode = self.config["ionization_mode"]
            self.all_paths = self.config["all_paths"]
            self.golden_db = self.config.get("golden_db", [])
            self.common_db = self.config.get("common_db", [])
            self.db_names = self.config["db_names"]
            if self.ionization_mode not in ("negative", "positive"):
                raise ValueError("ionization_mode must be negative or positive")
            if self.ionization_mode == "positive" and "GOLDEN" in self.db_names:
                raise ValueError("GOLDEN is available only in negative mode")
            opposite = "positive" if self.ionization_mode == "negative" else "negative"
            for path in self.all_paths:
                if f"_{opposite}_" in os.path.basename(path).lower():
                    raise ValueError(f"Input {path} conflicts with ionization_mode={self.ionization_mode}")
            self.min_db_num = self.config.get("min_db_num", 2)
            self.peak_pick_params = self.config["peak_pick_params"]

            hmdb_data_path = self.config["hmdb_data_path"]
            if not os.path.exists(hmdb_data_path):
                raise FileNotFoundError(f"HMDB metadata file does not exist: {hmdb_data_path}")

            with open(hmdb_data_path, "r", encoding="utf-8") as file:
                hmdb_data = json.load(file)
            self.hmdb_data = hmdb_data
            self.save_path = self.config["save_path"]
            os.makedirs(self.save_path, exist_ok=True)
        except KeyError as e:
            raise KeyError(f"Config dictionary is missing a required key: {e}") from e
def main():
    """Configuration-based entry point."""
    import argparse
    import yaml

    parser = argparse.ArgumentParser(description="Merge multi-source MS2 databases into a reference network.")
    parser.add_argument("--config", required=True, type=str, help="Path to the YAML configuration file")
    parser.add_argument("--category", type=str, default="endogenous", help="Metabolite category to process (default: endogenous)")
    args = parser.parse_args()

    if args.config and os.path.exists(args.config):
        with open(args.config, "r", encoding="utf-8") as f:
            config = yaml.safe_load(f)

        miner = DbMiner(config=config, category=args.category)
        miner.process()
        print(f"Processing complete. Results were saved to {config['save_path']}")
    else:
        parser.error(f"Configuration file not found: {args.config}")


if __name__ == '__main__':
    main()

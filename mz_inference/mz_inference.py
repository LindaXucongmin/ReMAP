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
import re
import logging
import yaml
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from sklearn.metrics.pairwise import cosine_similarity

import sys
# Add the repository root to sys.path so local modules can be imported
root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if root not in sys.path:
    sys.path.insert(0, root)

try:
    from fig_draw import DotMz, Pie
    HAS_FIG_DRAW = True
except ImportError:
    HAS_FIG_DRAW = False


class InferanceDataProcessor:
    def __init__(self, 
                 data_paths,
                 config,
                 save_dir, 
                 sample_name, 
                 is_pie_figure=False,
                 is_dot_figure=False,
                 add_C_isomer=False,
                 add_N_isomer=False,
                 add_O_isomer=False,
                 msi_filter=False,
                 unique_inferance=False,
                 is_normalize=False,
                 cosine_threshold1=0.65,
                 cosine_threshold2=0.5,
                 **kwargs):
        self.data_paths = data_paths
        self.config = config
        self.save_dir = save_dir
        self.sample_name = sample_name
        
        self.is_pie_figure = is_pie_figure
        self.is_dot_figure = is_dot_figure

        self.add_C_isomer = add_C_isomer
        self.add_N_isomer = add_N_isomer
        self.add_O_isomer = add_O_isomer

        self.msi_filter = msi_filter
        self.unique_inferance = unique_inferance

        self.cosine_threshold1 = cosine_threshold1
        self.cosine_threshold2 = cosine_threshold2
        self.is_normalize = is_normalize
        
        self.ppm_threshold = config.get('ppm_threshold', 20)

        # Internal state variables
        self.reference = None
        self.hmdb_data = None
        self.endogenous_info = None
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
        endo_path = self.config.get('endogenous_metabolites_path')

        if not (ref_path and hmdb_path):
            raise ValueError("Config must include reference_network_path and hmdb_info_path")
            
        with open(ref_path, 'r', encoding='utf-8') as f:
            self.reference = json.load(f)
        with open(hmdb_path, 'r', encoding='utf-8') as f:
            self.hmdb_data = json.load(f)
        if endo_path and os.path.exists(endo_path):
            if endo_path.endswith('.xlsx'):
                self.endogenous_info = pd.read_excel(endo_path)
            else:
                self.endogenous_info = pd.read_csv(endo_path)

    def load_sample_data(self):
        """Load the sample-side m/z array and MSI payload."""
        mz_path = self.data_paths.get('mz_array')
        if mz_path:
            with open(mz_path, 'r') as f:
                self.raw_data = json.load(f)
        
        msi_path = self.data_paths.get('msi_data')
        if msi_path:
            with open(msi_path, 'r') as f:
                self.msi = json.load(f)

    def process(self):
        """Run the main processing workflow in the original algorithm order."""
        print(f"Starting data processing for sample: {self.sample_name}")
        os.makedirs(self.save_dir, exist_ok=True)
        
        self.load_config_data()
        self.load_sample_data()

        if self.add_C_isomer or self.add_N_isomer or self.add_O_isomer:
            self.calculate_isomer_mz()

        self.match_every_mz()
        self.filter_mzs()
        self.inferance_mz()

        if self.msi_filter:
            self.filter_MSI()
        if self.unique_inferance:
            self.infer_effective_unique_frag()

        processed_data = self.processed_data
        print(
            f"Final counts: {len(processed_data["only_M"])} metabolite-only m/z values,",
            f"{len(processed_data["M_and_F"])} m/z values that are both metabolites and fragments,",
            f"and {len(processed_data["only_F"])} fragment-only m/z values.")
        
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
        num_frag, num_meta = 0, 0
        for mz in tqdm(mzs, desc="Matching m/zs"):
            for node in reference["nodes"]:
                frag_values = np.array(node["values"])
                ppm = np.abs(frag_values - mz) / mz * 1e6
                if np.min(ppm) <= self.ppm_threshold:
                    node_match = node.copy()
                    node_match["match_node_mz"] = frag_values[ppm == np.min(ppm)][0]
                    node_match["match_ppm_value"] = np.min(ppm)
                    matches[str(mz)].append(node_match)
                    if node_match["origin"] == "fragment": num_frag += 1
                    if node_match["origin"] == "metabolite": num_meta += 1
        self.matches = matches
        print(f"Matched {len(matches)} sample m/z values to nodes in the reference network.")

    def calculate_isomer_mz(self):
        """Augment the reference network with isotope-derived metabolite nodes."""
        reference = self.reference
        hmdb_data = self.hmdb_data

        def get_isomer_num(formula):
            pattern = r'([A-Z][a-z]*)(\d*)'
            found = re.findall(pattern, formula)
            counts = {el: int(n) if n else 1 for el, n in found}
            return counts.get('C', 0), counts.get('N', 0), counts.get('O', 0)

        new_nodes = []
        for node in reference["nodes"]:
            if node["origin"] != "metabolite": 
                new_nodes.append(node)
                node["annotate"] = None
                continue
            node["annotate"] = "NotIsomer"
            new_nodes.append(node)

            meta_id = node["from_id"]
            formula_hits = [x for x in hmdb_data if meta_id in x["id"]]
            if not formula_hits: continue
            
            formula = formula_hits[0]["formula"]
            C_num, N_num, O_num = get_isomer_num(formula)
            mz = node["values"][0]
            if self.add_C_isomer: mz += C_num * 1.003354835
            if self.add_N_isomer: mz += N_num * 0.99703489445
            if self.add_O_isomer: mz += O_num * 2.00424499329

            isomer_node = node.copy()
            isomer_node["values"] = [mz]
            isomer_node["id"] = [meta_id, [mz]]
            isomer_node["annotate"] = f"C13{C_num}N15{N_num}O18{O_num}isomer-all"
            new_nodes.append(isomer_node)
        reference["nodes"] = new_nodes

    def filter_mzs(self):
        """Deduplicate node assignments while preserving the original matching behavior."""
        endogenous_ids = set()
        if self.endogenous_info is not None:
            for _, row in self.endogenous_info.iterrows():
                if row.get("is endogenous in mammal?") == 1 and row.get("is essential?") == 1:
                    if ":" not in str(row["name"]) and "(" not in str(row["name"]):
                        endogenous_ids.add(row["id"])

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
            # Apply the endogenous whitelist
            if endogenous_ids:
                final_m = [m for m in final_m if m["from_id"] in endogenous_ids]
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
        new_means = {mz: np.log10(np.array(img).mean()+1) for mz, img in new_msi.items()}
        intensity_means = np.array(list(new_means.values()))
        mu, sigma = stats.norm.fit(intensity_means)

        plt.hist(intensity_means, bins='auto', density=True, alpha=0.6, color='g')
        x = np.linspace(min(intensity_means), max(intensity_means), 100)
        plt.plot(x, stats.norm.pdf(x, mu, sigma), 'r--')
        plt.xlabel("mean intensity")
        plt.ylabel("density")
        plt.title("m/z spatial signal distribution")
        plt.savefig(f'Histgram of {self.sample_name}.png')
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

    def infer_effective_unique_frag(self):
        """Refine unique-fragment assignments with cosine similarity."""
        msi = self.msi
        if not msi: return
        processed_data = self.processed_data
        only_M = processed_data["only_M"]
        only_F = processed_data["only_F"]
        M_and_F = processed_data["M_and_F"]

        only_m_ids = set()
        for _, matches in only_M.items():
            for match in matches:
                only_m_ids.add(match["from_id"].replace("unsure_", "").replace("sure_", ""))

        p_mzs = {}
        for mz, match in only_M.items():
            for m in match:
                p_mzs[m["from_id"].replace("unsure_", "").replace("sure_", "")] = mz
        for mz, match in M_and_F.items():
            for m in match:
                if m["origin"] == "metabolite":
                    p_mzs[m["from_id"].replace("unsure_", "").replace("sure_", "")] = mz

        new_only_F = {}
        new_sure_ids = set()
        for mz, match in only_F.items():
            meta_ids = list(set([m["from_id"].replace("unsure_", "").replace("sure_", "") for m in match]))
            # Branch 1: multiple precursor candidates, with at least one present in only_M
            if any(_id in only_m_ids for _id in meta_ids) and len(meta_ids) > 1:
                meta_ids = [_id for _id in meta_ids if _id in only_m_ids]
                cos_similarities = {}
                for meta_id in meta_ids:
                    p_mz = p_mzs.get(meta_id)
                    p_array = np.array(msi[float(p_mz)])
                    f_array = np.array(msi[float(mz)])
                    mask = (p_array != 0) & (f_array != 0)
                    vector1, vector2 = p_array[mask], f_array[mask]
                    cos_sim = cosine_similarity(vector1.flatten().reshape(1, -1), vector2.flatten().reshape(1, -1))[0][0]
                    cos_similarities[meta_id] = cos_sim
                if max(cos_similarities.values()) >= self.cosine_threshold1:
                    unique_meta_id = [_id for _id, value in cos_similarities.items() if value == max(cos_similarities.values())][0]
                    match = [m for m in match if m["from_id"].replace("unsure_", "").replace("sure_", "") == unique_meta_id]
                    new_match = []
                    for m in match:
                        m["annotate"] = "unique and can be used"
                        m["from_id"] = f"sure_{unique_meta_id}"
                        new_sure_ids.add(unique_meta_id)
                        new_match.append(m)
                    new_only_F[mz] = new_match
                else:
                    new_match = []
                    for m in match:
                        m["annotate"] = "not unique and can not be used"
                        new_match.append(m)
                    new_only_F[mz] = new_match
            # Branch 2: a single precursor candidate that is present in only_M
            elif len(meta_ids) == 1 and meta_ids[0] in only_m_ids:
                p_mz = p_mzs.get(meta_ids[0])
                p_array = np.array(msi[float(p_mz)])
                f_array = np.array(msi[float(mz)])
                mask = (p_array != 0) & (f_array != 0)
                vector1, vector2 = p_array[mask], f_array[mask]
                cos_sim = cosine_similarity(vector1.flatten().reshape(1, -1), vector2.flatten().reshape(1, -1))[0][0]
                new_match = []
                for m in match:
                    if cos_sim >= self.cosine_threshold2:
                        m["annotate"] = "unique and can be used"
                    else:
                        m["annotate"] = "unique and can not be used"
                    new_match.append(m)
                new_only_F[mz] = new_match
            # Branch 3: a single precursor candidate that is not present in only_M
            elif len(meta_ids) == 1 and meta_ids[0] not in only_m_ids:
                new_match = []
                for m in match:
                    m["annotate"] = "unique and can not be used"
                    new_match.append(m)
                new_only_F[mz] = new_match
            # Branch 4: all other cases
            else:
                new_match = []
                for m in match:
                    m["annotate"] = "not unique and can not be used"
                    new_match.append(m)
                new_only_F[mz] = new_match

        # Update prefixes in only_M for newly confirmed precursors (matches original behavior)
        processed_data["only_F"] = new_only_F
        for _id in new_sure_ids:
            mz = p_mzs.get(_id)
            match = processed_data["only_M"][str(mz)]
            new_match = []
            for m in match:
                if _id in m["from_id"]:
                    m["from_id"] = f"sure_{_id}"
                    new_match.append(m)
                else:
                    new_match.append(m)
            processed_data["only_M"][str(mz)] = new_match

        self.processed_data = processed_data
        # Update inferance_results in sync (matches original behavior)
        inferance_results = self.inferance_results
        for mz, result in inferance_results.items():
            new_sure_metas = []
            new_unsure_metas = []
            for _id in result["unsure"]:
                if _id in new_sure_ids:
                    new_sure_metas.append(_id)
                else:
                    new_unsure_metas.append(_id)
            for _id in result["sure"]:
                new_sure_metas.append(_id)
            inferance_results[mz]["sure"] = new_sure_metas
            inferance_results[mz]["unsure"] = new_unsure_metas
        self.inferance_results = inferance_results

    def save_data(self):
        with open(os.path.join(self.save_dir, f'{self.sample_name}_meta_inferance_results.json'), 'w') as f:
            json.dump(self.inferance_results, f, indent=2)
        with open(os.path.join(self.save_dir, f'{self.sample_name}_everymz_matching_nodes.json'), 'w') as f:
            json.dump(self.processed_data, f, indent=2)

    def draw_dot_figure(self):
        if not HAS_FIG_DRAW: return
        nd = {m_id: e['name'][0] for e in self.hmdb_data for m_id in e['id']}
        for sbn, sbd in self.processed_data.items():
            DotMz.draw_dot(sbd, os.path.join(self.save_dir, f'{self.sample_name}_{sbn}'), nd)

    def draw_pie_figure(self):
        if not HAS_FIG_DRAW: return
        cts = [len(v) for v in self.processed_data.values()]
        Pie.plot_pie(cts, ['Only M', 'Only F', 'M or F'], os.path.join(self.save_dir, f'{self.sample_name}_mzPie.pdf'), self.sample_name)


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Metabolite inference engine")
    parser.add_argument("--config", type=str, required=True, help="Path to the YAML configuration file")
    parser.add_argument("--sample_name", type=str, help="Override the sample name from config")
    args = parser.parse_args()
    with open(args.config, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    sn = args.sample_name or cfg.get("sample_name", "sample")
    processor = InferanceDataProcessor(
        data_paths=cfg["data_paths"],
        config=cfg,
        save_dir=cfg.get("save_dir", "./results"),
        sample_name=sn,
        **cfg.get("algorithm_params", {}),
    )
    processor.process()


if __name__ == "__main__":
    main()

import networkx as nx
import numpy as np
import matplotlib.pyplot as plt
import json
from collections import defaultdict
import re

plt.rcParams['pdf.fonttype'] = 42   
plt.rcParams['ps.fonttype']  = 42


# 导入不同种类的网络
with open('/data/share/janus-ISF/test_dataset/hmdb_category/different_ids.json', 'r') as file:
    data_dict = json.load(file)

import random
# SEED = 56
# np.random.seed(SEED)
# random.seed(SEED)


data = {"nodes": [], "links": []}
for category in data_dict:
    file_path = f'/data/share/janus-ISF/results/network/negative_{category}_reference_network.json'
    if category in ["toxin",  # 不要toxin
                    ]: continue
    
    with open(file_path, 'r') as file:
        network = json.load(file)
        for node in network["nodes"]:
            node["catalog"] = category
            data["nodes"].append(node)
        for link in network["links"]:
            link["catalog"] = category
            data["links"].append(link)

max_node_num = {  # 控制不同类别网络节点的数量, 不至于数量多到爆炸
    "endogenous": 1200,
    "food": 1200,
    "drug and metabolite": 1200,
    'microbial': 200,
    'plant': 200,
}

if max_node_num:
    found_metabolites = defaultdict(set)
    for node in data["nodes"]:
        if node["origin"] == "metabolite":
            if node["catalog"] in max_node_num:
                if len(found_metabolites[node["catalog"]]) <= max_node_num[node["catalog"]]:
                    found_metabolites[node["catalog"]].add(node["from_id"])
            else:
                found_metabolites[node["catalog"]].add(node["from_id"])
    new_nodes = []
    new_links = []
    for node in data["nodes"]:
        if node["from_id"] in found_metabolites[node["catalog"]]:
            new_nodes.append(node)
    for link in data["links"]:
        if link["target"][0] in found_metabolites[link["catalog"]] and link["source"][0]in found_metabolites[link["catalog"]]:
            new_links.append(link)
    data = {"nodes": new_nodes, "links": new_links}


max_link_num = 7  # 控制每个母代谢物连接碎片的最大数量
if max_link_num:
    import random
    target_nums = {}
    new_links = []
    new_nodes = []
    meta_link = defaultdict(list)
    for node in data["nodes"]:
        if node["origin"] == "metabolite":
            if node["from_id"] not in target_nums:
                target_nums[node["from_id"]] = random.randint(2, max_link_num)

    for node in data["nodes"]:
        if node["origin"] == "metabolite":
            meta_link[node["from_id"]].append(str(node["id"]))
            new_nodes.append(node)
        else:
            num = len(meta_link[node["from_id"]])
            if num < target_nums[node["from_id"]]:
                meta_link[node["from_id"]].append(str(node["id"]))
    
    for node in data["nodes"]:
        if node["origin"] != "metabolite":
            if str(node["id"]) in meta_link[node["from_id"]]:
                new_nodes.append(node)

    for link in data["links"]:
        source = str(link["source"])
        target = str(link["target"])
        meta_id1 = link["source"][0]
        meta_id2 = link["target"][0]
        if source in meta_link[meta_id1] and target in meta_link[meta_id2]:
            new_links.append(link)

    random.shuffle(new_nodes)
    random.shuffle(new_links)
    data = {"nodes": new_nodes, "links": new_links}


meta_ids = set()
frag_ids = set()
for node in data["nodes"]:
    if node["origin"] == "metabolite":
        meta_ids.add(str(node["id"]))
    else:
        frag_ids.add(str(node["id"]))

has_link_ids = []
for link in data["links"]:
    source = str(link["source"])
    target = str(link["target"])
    if link["type"] == "ppm":
        if source in meta_ids:
            has_link_ids.append(source)
        if target in meta_ids:
            has_link_ids.append(target)

remove_ids = set()
remove_real_ids = set()

new_nodes = []
new_links = []
for node in data["nodes"]:
    if str(node["id"]) not in remove_ids and node["from_id"] not in remove_real_ids:
        new_nodes.append(node)

for link in data["links"]:
    source = str(link["source"])
    target = str(link["target"])
    if source not in remove_ids and target not in remove_ids:
        new_links.append(link)
data = {"nodes": new_nodes, "links": new_links}


m_and_f_ids = set()
meta_ids = set()
frag_ids = set()
num1, num2, num3, num4, num5 = 0, 0, 0, 0, 0
for node in data["nodes"]:
    if node["origin"] == "metabolite":
        meta_ids.add(str(node["id"]))
        category = node["catalog"]
        if category == "endogenous":
            num1 += 1
        if category == "food":
            num2 += 1
        if category == "drug and metabolite":
            num3 += 1
        if category == "microbial":
            num4 += 1
        if category == "plant":
            num5 += 1
    else:
        frag_ids.add(str(node["id"]))

for link in data["links"]:
    if link["type"] == "ppm":
        source = str(link["source"])
        target = str(link["target"])
        if source in meta_ids and target in frag_ids:
            m_and_f_ids.add(source)
        if target in meta_ids and source in frag_ids:
            m_and_f_ids.add(target)


G = nx.Graph()
classes = ['endogenous', 'food', 'drug and metabolite', 'microbial', 'plant']
color_map = {
    "endogenous": { 
                'onlyM': "#2865B5", "MandF": "#549CCD", "onlyF": "#8DC5E4"},
    "food": {
            'onlyM': "#BC0000", "MandF": "#CF4444", "onlyF": "#D78787"},
    "plant": {
            'onlyM': "#FF7A0E", "MandF": "#F2A752", "onlyF": "#FAD9B4"},
    "microbial": {
            'onlyM': "#6E22BE", "MandF": "#8557B6", "onlyF": "#AE93C9"},
    "drug and metabolite":{
            'onlyM': "#057D33", "MandF": "#469A66", "onlyF": "#8ED3A9"}}

size_map = {'onlyM': 30, "MandF": 30, "onlyF": 5}
radius = 0.2  # 环绕半径
scale =  5


labels = {}
colors = []
sizes = []
num = 0
for i, target_class in enumerate(classes):
    for node in data["nodes"]:
        if node['catalog'] == target_class and node["origin"] == "metabolite":
            if str(node["id"]) in m_and_f_ids:
                G.add_node(num)
                labels[f'{str(node["id"])}-{target_class}-m'] = f'{target_class}-mf-{num}'
                color = color_map[target_class]["MandF"]
                colors.append(color)
                sizes.append(size_map["MandF"])
            else:
                G.add_node(num)
                labels[f'{str(node["id"])}-{target_class}-m'] = f'{target_class}-m-{num}'
                color = color_map[target_class]["onlyM"]
                colors.append(color)
                sizes.append(size_map["onlyM"])
            print(num, target_class)
            num += 1
max_num = num

# 排碎片的函数
def place_new_nodes_around(parent_pos, num_new, radius=0.2):
    cx, cy = parent_pos
    angles = np.linspace(0, 2*np.pi, num_new, endpoint=False)

    new_positions = []
    for theta in angles:
        x = cx + radius * np.cos(theta)
        y = cy + radius * np.sin(theta)
        new_positions.append((x, y))
    return new_positions


# 原图和原pos
parent_id_relations = {}
for node in data["nodes"]:
    if node["origin"] == "metabolite":
        parent_id_relations[node["from_id"]] = str(node["id"])

from tqdm import tqdm
found_pairs = set()
for link in tqdm(data["links"]):
    source = str(link["source"])
    target = str(link["target"])

    category = link["catalog"]
    if source in meta_ids:
        if f'{source}-{category}-m' in labels and f'{target}-{category}-m' in labels:
            source_num = int(labels[f'{source}-{category}-m'].split("-")[-1])
            target_num = int(labels[f'{target}-{category}-m'].split("-")[-1])
            G.add_edge(target_num, source_num)
            found_pairs.add((target_num, source_num))
            found_pairs.add((source_num, target_num))


import random
class_sizes = [num1, num2, num3, num4, num5]

G2 = nx.Graph()
node_id = 0

for i, size in enumerate(class_sizes):
    nodes = list(range(node_id, node_id+size))
    G2.add_nodes_from(nodes)

    # 类内随机连边
    for _ in range(size*2):
        u, v = np.random.choice(nodes, 2, replace=False)
        G2.add_edge(u, v)
    node_id += size

pos = nx.spring_layout(G2, k=0.3, iterations=200) 

pos_new = pos.copy()
labels_arr = np.array(labels)
pos_arr = np.array([pos[n] for n in range(len(pos))])
for cls in np.unique(labels_arr):
    idx = np.where(labels_arr == cls)[0]
    points = pos_arr[idx]

    # 质心
    cx, cy = points.mean(axis=0)
    # 距离分布
    dists = np.sqrt((points[:,0]-cx)**2 + (points[:,1]-cy)**2)
    # cluster半径
    r_max = np.percentile(dists, 98)
    # 离群点
    outliers = dists > r_max

    for node_idx, is_out in zip(idx, outliers):
        if is_out:
            # 在圆内随机采样
            theta = np.random.uniform(0, 2*np.pi)
            r = np.random.uniform(0, r_max)
            x_new = cx + r * np.cos(theta)
            y_new = cy + r * np.sin(theta)
            pos_new[node_idx] = (x_new, y_new)

pos = pos_new
pos = {n: (x*scale, y*scale) for n, (x,y) in pos.items()}
pos_old = pos.copy()


# 初始位置：围绕parent节点放一圈
parent_frags = defaultdict(set)
frag_num = max_num
for i, target_class in enumerate(classes):
    for node in data["nodes"]:
        if node['catalog'] == target_class and node["origin"] == "fragment":
            frag_num += 1
            parent_id = parent_id_relations[node["from_id"]]
            parent_frags[f'{parent_id}-{target_class}'].add(str(node["id"]))
            labels[f'{str(node["id"])}-{target_class}-f'] = f'{target_class}-f-{frag_num}'
            color = color_map[target_class]["onlyF"]
            colors.append(color)
            sizes.append(size_map["onlyF"])


for parent_info, values in parent_frags.items():
    parent_id = parent_info.split("-")[0]
    target_class = parent_info.split("-")[1]
    for j, frag_id in enumerate(values):
        frag_num = int(labels[f'{frag_id}-{target_class}-f'].split('-')[-1])
        G.add_node(frag_num)


# 重新排碎片节点
for parent_info, values in parent_frags.items():
    parent_id = parent_info.split("-")[0]
    target_class = parent_info.split("-")[1]
    parent_num = int(labels[f'{parent_id}-{target_class}-m'].split("-")[-1])
    parent_pos = pos_old[parent_num]
    child_positions = place_new_nodes_around(parent_pos, len(values), radius)

    for j, frag_id in enumerate(values):
        frag_num = int(labels[f'{frag_id}-{target_class}-f'].split('-')[-1])
        p = child_positions[j]
        pos_old[frag_num] = p


from tqdm import tqdm
for link in tqdm(data["links"]):
    source = str(link["source"])
    target = str(link["target"])

    category = link["catalog"]
    if source in meta_ids:
        source_num = int(labels[f'{source}-{category}-m'].split("-")[-1])
    elif source in frag_ids:
        source_num = int(labels[f'{source}-{category}-f'].split("-")[-1])

    if target in meta_ids:
        target_num = int(labels[f'{target}-{category}-m'].split("-")[-1])
    elif target in frag_ids:
        target_num = int(labels[f'{target}-{category}-f'].split("-")[-1])
    
    if (target_num, source_num) not in found_pairs and (source_num, target_num) not in found_pairs:
        G.add_edge(target_num, source_num)


plt.figure(figsize=(15, 15))
nx.draw_networkx_nodes(
    G, pos_old,
    node_color=colors,
    node_size=sizes,
    # edgecolors="black",   # 轮廓颜色
    # linewidths=0.1,        # 轮廓粗细
)

nx.draw_networkx_edges(
    G, pos_old,
    edge_color="black",
    width=0.05,
    alpha=0.1,
)


plt.axis("off")
plt.savefig('reference_network_G.pdf', dpi=300)
plt.savefig('reference_network_G.png')
plt.close()

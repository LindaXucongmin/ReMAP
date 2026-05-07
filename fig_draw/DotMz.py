'''

 Draw a bubble-style graph for m/z annotation results
 

'''

from graphviz import Digraph
import graphviz

graphviz.set_default_engine("dot")
graphviz.set_default_format("png")
# graphviz.backend.execute.run_dot = lambda args, **kwargs: graphviz.backend.execute.run(args=["C:/Program Files/Graphviz/bin/dot.exe"] + args[1:], **kwargs)


def draw_dot(
        data_subset,  # Classified subset of m/z assignments
        filename,  # Output filename
        name_dict,   # Mapping from IDs to display names
        fontsize={
            'mz': '13', 
            'origin': '13',
            'id': '10',
            'name': '10',
        }, 
        colors={
            'mz': 'lightblue', 
            'origin_metabolite': 'lightgreen',
            'origin_fragment': 'lightyellow',
            'id': "lightcoral",
            'name': "lightgray"
        }):

    dot = Digraph(comment=filename, format="svg") 

    # Tune the layout style
    dot.attr(rankdir="TB", nodesep="0.2", ranksep="0.5", splines="ortho")  

    for mz, entries in data_subset.items():  
        mz_value = round(float(mz), 4)
        mz_str = f'{mz_value}'
        # m/z node
        dot.node(mz_str, mz_str, shape="circle", style="filled", color=colors['mz'], fontsize=fontsize['mz'])

        # Origin nodes have two types: metabolite and fragment
        origins_dict = {"metabolite": [], "fragment": []}
        for e in entries:
            origins_dict[e["origin"]].append(e["from_id"])  # IDs grouped by origin-node type

        # Place origin nodes on the same rank
        with dot.subgraph() as s:
            s.attr(rank="same")
            for origin_key, ids in origins_dict.items():
                if ids:
                    origin_node = f"{mz_value}_{origin_key}"
                    color = colors["origin_metabolite"] if origin_key == "metabolite" else colors["origin_fragment"]
                    dot.node(origin_node, origin_key, shape="circle", style="filled", color=color, fontsize=fontsize['origin'])
                    dot.edge(mz_str, origin_node)

        # Draw a separate node for each ID
        for origin_key, ids in origins_dict.items():
            if ids:
                origin_node = f"{mz_value}_{origin_key}"
                for idx, id_val in enumerate(ids):
                    # Add a unique suffix to each ID node so repeated IDs remain distinct
                    id_node = f"{mz_value}_{origin_key}_id{idx}_{id_val}"
                    name_node = f"{id_node}_name"

                    real_id = id_val.replace("sure_", "").replace("un", "")  # Metabolite ID without the sure/unsure prefix, used to look up the metabolite name
                    name_label = name_dict.get(real_id, "")  # Look up the metabolite name
                    
                    dot.node(id_node, id_val, shape="circle", style="filled", color=colors['id'], fontsize=fontsize['id'])  # ID node
                    dot.node(name_node, name_label, shape="ellipse", style="filled", color=colors['name'], fontsize=fontsize['name'])  # Metabolite name node
                    dot.edge(origin_node, id_node)
                    dot.edge(id_node, name_node)

    dot.render(filename, cleanup=True)
    print(f"saved to {filename}.svg")

import argparse
import pandas as pd
from bdsg.bdsg import PackedGraph

"""
USAGE: 
python3 get_paths_traversing_nodes.py \
    -g /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/results/graph/hprc-v1.1-mc-chm13.d9.pg.vg \
    -n 54891068 54891069 \
    -o test_script_output.tsv
"""

def collect_path_handles(graph, node):
    """Collect all paths that traverse a given node."""
    path_names = []

    def callback(step_handle):
        path_handle = graph.get_path_handle_of_step(step_handle)
        path_names.append(graph.get_path_name(path_handle))
        return True

    graph.for_each_step_on_handle(graph.get_handle(node), callback)
    return path_names

def main():
    parser = argparse.ArgumentParser(description="Extract paths for given nodes from a VG graph")
    parser.add_argument("-g", "--graph", required=True, help="Path to the VG graph file")
    parser.add_argument("-n", "--nodes", required=True, nargs="+", type=int, help="List of node IDs")
    parser.add_argument("-o", "--output", required=True, help="Output TSV file")
    args = parser.parse_args()

    graph = PackedGraph()
    graph.deserialize(args.graph)

    results = []
    for node in args.nodes:
        path_names = collect_path_handles(graph, node)
        results.append([node, ",".join(path_names), len(path_names)])

    df = pd.DataFrame(results, columns=["node_ID", "path_names", "num_paths"])
    df.to_csv(args.output, sep="\t", index=False)

    print(f"Output saved to {args.output}")

if __name__ == "__main__":
    main()

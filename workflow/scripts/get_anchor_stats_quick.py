import argparse
import csv
import json
import re
from collections import Counter, defaultdict

import pandas as pd


def split_anchor_nodes(anchor_id):
    tokens = [tok for tok in re.split(r"[<>]", anchor_id.strip()) if tok]
    if len(tokens) < 2:
        raise ValueError(f"Anchor {anchor_id} does not contain enough boundary nodes.")
    return tokens[0].strip(), tokens[-1].strip()


def classify_anchors(anchors_file):
    with open(anchors_file, "r") as f:
        anchors = json.load(f)

    anchor_to_snarl = {}
    snarl_counts = Counter()
    anchor_ids = []

    for anchor in anchors:
        try:
            anchor_id = anchor[0]
        except (TypeError, IndexError):
            raise ValueError("Anchor entry must be an iterable whose first element is the anchor_id.")
        anchor_ids.append(anchor_id)
        start_node, end_node = split_anchor_nodes(anchor_id)
        boundary = sorted([start_node, end_node])
        snarl_id = f"snarl{boundary[0]}_{boundary[1]}"
        anchor_to_snarl[anchor_id] = snarl_id
        snarl_counts[snarl_id] += 1

    anchor_type_lookup = {}
    classification_rows = []
    for anchor_id in anchor_ids:
        snarl_id = anchor_to_snarl[anchor_id]
        anchor_type = "het" if snarl_counts[snarl_id] >= 2 else "hom"
        anchor_type_lookup[anchor_id] = anchor_type
        classification_rows.append(
            {
                "anchor_id": anchor_id,
                "snarl_id": snarl_id,
                "anchor_type": anchor_type,
            }
        )

    totals_by_type = Counter(anchor_type_lookup.values())
    totals_by_type["all"] = len(anchor_to_snarl)

    return classification_rows, anchor_type_lookup, totals_by_type


def write_anchor_type_table(classification_rows, output_tsv):
    with open(output_tsv, "w", newline="") as out_f:
        writer = csv.DictWriter(out_f, fieldnames=["anchor_id", "snarl_id", "anchor_type"], delimiter="\t")
        writer.writeheader()
        for row in classification_rows:
            writer.writerow(row)


def get_shasta_anchor_usage_stats(csv_file, anchor_type_lookup):
    stats_by_type = defaultdict(Counter)

    with open(csv_file, "r") as f:
        reader = csv.reader(f)
        for row in reader:
            if not row:
                continue
            anchor_id = row[0]
            anchor_type = anchor_type_lookup.get(anchor_id, "unknown")

            if len(row) == 2:
                bucket = "Rejected_clipping_to_markers"
            elif len(row) == 3:
                if row[1] == "Discarded due to coverage":
                    bucket = "Rejected_low_coverage"
                elif row[1].endswith("+"):
                    bucket = "Used"
                else:
                    raise ValueError(f"Unable to classify row: {row}")
            else:
                raise ValueError(f"Invalid row: {row}. Modify the script to handle this case.")

            stats_by_type[anchor_type][bucket] += 1
            stats_by_type["all"][bucket] += 1

    return stats_by_type


def build_stats_dataframe(totals_by_type, usage_stats_by_type):
    all_types = set(totals_by_type.keys()) | set(usage_stats_by_type.keys())
    order = ["het", "hom", "unknown", "all"]
    sorted_types = sorted(all_types, key=lambda t: (order.index(t) if t in order else len(order), t))

    rows = []
    for anchor_type in sorted_types:
        usage = usage_stats_by_type.get(anchor_type, Counter())
        rows.append(
            {
                "anchor_type": anchor_type,
                "Total": totals_by_type.get(anchor_type, 0),
                "Used": usage.get("Used", 0),
                "Rejected_clipping_to_markers": usage.get("Rejected_clipping_to_markers", 0),
                "Rejected_low_coverage": usage.get("Rejected_low_coverage", 0),
            }
        )

    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-j", "--json", type=str, required=True, help="JSON file containing anchors")
    parser.add_argument("-c", "--csv", type=str, required=True, help="CSV file containing anchors used by shasta")
    parser.add_argument(
        "-t", "--anchor-types-tsv", type=str, required=True, help="Output TSV file listing each anchor and its type"
    )
    parser.add_argument("-o", "--output", type=str, required=True, help="Output TSV file containing anchor stats")
    args = parser.parse_args()

    classification_rows, anchor_type_lookup, totals_by_type = classify_anchors(args.json)
    write_anchor_type_table(classification_rows, args.anchor_types_tsv)

    usage_stats = get_shasta_anchor_usage_stats(args.csv, anchor_type_lookup)
    stats_df = build_stats_dataframe(totals_by_type, usage_stats)
    stats_df.to_csv(args.output, sep="\t", index=False)

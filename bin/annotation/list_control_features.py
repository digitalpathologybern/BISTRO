"""List the control features of a SpatialData store's raw table.

The filtered table BISTRO works on no longer holds the control features; their
per-cell total is carried in obs (total_counts_Negative). InSituType needs the
per-cell MEAN negative-control count, so run_insitutype.R divides that total by
the number of negative-control features of the panel. This script reads that
number from the store: it writes the control features of the raw table
(tables['table'], optional) as a TSV with the columns feature, class
(Negative or System) and rule.

A feature is classified by the boolean var columns 'Negative' and 'System'
when the raw table has them (rule 'flag': these are the features that were
summed into total_counts_Negative and total_counts_System), and otherwise by
its name (rule 'prefix'): NegPrb, Negative, NegControlProbe and Blank are
negative controls; FalseCode, SystemControl and NegControlCodeword are system
controls. A store without a raw table gives a file with the header alone, and
the annotation then needs params.negative_features.

Only the var table is read, never the expression matrix.

Usage:
    python list_control_features.py <store.zarr> <output.tsv> [raw table name]
"""
import sys

import pandas as pd
import zarr

try:
    from anndata.io import read_elem
except ImportError:  # anndata < 0.11
    from anndata.experimental import read_elem

NEGATIVE_PREFIXES = ("NegPrb", "Negative", "NegControlProbe", "Blank")
SYSTEM_PREFIXES = ("FalseCode", "SystemControl", "NegControlCodeword")
COLUMNS = ["feature", "class", "rule"]


def list_control_features(zarr_path, raw_table="table"):
    """Return the control features of tables[raw_table] as a DataFrame (feature, class, rule)."""
    store = zarr.open(zarr_path, mode="r")
    key = f"tables/{raw_table}/var"
    if key not in store:
        return pd.DataFrame(columns=COLUMNS)

    var = read_elem(store[key])
    names = pd.Index(var.index.astype(str))
    parts = []
    for label, prefixes in (("Negative", NEGATIVE_PREFIXES), ("System", SYSTEM_PREFIXES)):
        if label in var.columns and pd.api.types.is_bool_dtype(var[label]):
            mask, rule = var[label].fillna(False).to_numpy(dtype=bool), "flag"
        else:
            mask, rule = names.str.startswith(prefixes), "prefix"
        parts.append(pd.DataFrame({"feature": names[mask], "class": label, "rule": rule}))
    return pd.concat(parts, ignore_index=True)[COLUMNS]


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    features = list_control_features(sys.argv[1], *sys.argv[3:4])
    features.to_csv(sys.argv[2], sep="\t", index=False)
    counts = features["class"].value_counts()
    print(f"Control features of {sys.argv[1]}: "
          f"{int(counts.get('Negative', 0))} negative, {int(counts.get('System', 0))} system")

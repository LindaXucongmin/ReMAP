import argparse
import sys
import os
import numpy as np

sys.path.append(os.path.join(os.path.dirname(__file__), '../../..'))
from pkg.utils import get_combined_dataframe_from_files


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Extracts median overall spectrum')
    parser.add_argument('imzML_dir', type=str, help='folder to MSI imzML files')
    parser.add_argument('output', type=str, help='output file')
    parser.add_argument('-samples', nargs='+', help='Sample stems for this batch')
    args = parser.parse_args()

    if args.samples:
        files = [name + '.imzML' for name in args.samples]
    else:
        files = [f.name for f in os.scandir(args.imzML_dir) if f.is_file() and f.name.endswith('.imzML')]
    df = get_combined_dataframe_from_files(args.imzML_dir, files, multi_index=True)

    df = df.replace(0, np.nan)
    median_spec = df.median(axis=0, skipna=True).to_numpy()

    np.save(args.output, median_spec)

# Configuration template for LC-MS (QE/QTOF) fragment extraction

# 1. Runtime I/O settings
input_dir: "data/raw/lcms/mzXML"        # Directory containing the raw mzXML files
targets_csv: "data/raw/lcms/targets.csv"  # Target metabolite table (file_name, name, formula, accession)
save_path: "outputs/lcms_extracted"      # Root output directory

# 2. Algorithm parameters
ppm_threshold: 5             # m/z matching tolerance in ppm
similarity_threshold: 0.9    # Peak-shape similarity threshold
remove_noise: false          # Whether to denoise the target scan
status: "neg"                # Ionization mode ("neg" or "pos")
is_ms1: true                 # Whether to extract MS1 fragments
is_ms2: false                # Whether to extract MS2 fragments

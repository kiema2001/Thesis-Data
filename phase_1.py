import pandas as pd
import numpy as np
from pathlib import Path

# Set the base directory
base_dir = Path("/mnt/f/Neisseria_datasets")

print("="*70)
print("PHASE 1: BUILDING MASTER METADATA & CLEAN COUNTS")
print("="*70)


# 1. LOAD THE ISOLATE LISTS

groups = {}
for group_name, filename in [('A', 'gyra_wt_isolates.txt'), 
                             ('B', 'gyra_only_isolates.txt'), 
                             ('C', 'gyra_parc_isolates.txt')]:
    filepath = base_dir / filename
    if filepath.exists():
        with open(filepath, 'r') as f:
            isolates = [line.strip() for line in f if line.strip()]
            groups[group_name] = isolates
            print(f"Loaded Group {group_name}: {len(isolates)} isolates")
    else:
        print(f" File not found: {filename}")

# Create a DataFrame for the metadata
metadata_records = []
for group, isolates in groups.items():
    for iso in isolates:
        metadata_records.append({'Isolate_ID': iso, 'Group': group})

metadata = pd.DataFrame(metadata_records)
print(f"\nTotal unique isolates in metadata: {len(metadata)}")


# 2. PARSE AMRFINDERPLUS FOR QRDR GENOTYPES

amr_file = base_dir / "Kenya_Gonorrhoeae_AMRFinder_All.csv"
amr_df = pd.read_csv(amr_file)

# We need to extract gyrA and parC point mutations
# AMRFinder outputs mutations in the 'Element symbol' or 'Element name' column (e.g., 'gyrA_S91F')
# Let's create a pivot table of mutations per isolate

print("\nParsing AMRFinderPlus point mutations...")

# Filter for gyrA and parC
qrdr_amr = amr_df[amr_df['Element symbol'].str.contains('gyrA|parC', na=False, case=False)]

# Get unique mutations per isolate
iso_mutations = qrdr_amr.groupby('Isolate')['Element symbol'].apply(lambda x: ', '.join(x.unique())).reset_index()
iso_mutations.rename(columns={'Isolate': 'Isolate_ID', 'Element symbol': 'QRDR_Mutations'}, inplace=True)

# Merge with metadata
metadata = metadata.merge(iso_mutations, on='Isolate_ID', how='left')
metadata['QRDR_Mutations'] = metadata['QRDR_Mutations'].fillna('Wild-Type')

# 3. LOAD PANAROO MATRIX & CALCULATE EXACT COUNTS

panaroo_file = base_dir / "panaroo_results" / "gene_presence_absence.csv"
panaroo_df = pd.read_csv(panaroo_file)

# Panaroo format: First 14 columns are annotations, columns 15+ are isolate names
# We need to transpose this to get isolates as rows
print("\nProcessing Panaroo presence/absence matrix...")

# Set 'Gene' as index
panaroo_df = panaroo_df.set_index('Gene')

# Drop non-isolate columns (keep only columns that match our isolate IDs)
isolate_cols = [col for col in panaroo_df.columns if col in metadata['Isolate_ID'].values]
gene_matrix = panaroo_df[isolate_cols]

# Convert to binary (1 if present, 0 if NaN/empty)
gene_matrix = gene_matrix.applymap(lambda x: 1 if pd.notna(x) and str(x).strip() != '' else 0)

# Transpose so rows are isolates, columns are genes
gene_matrix = gene_matrix.T
gene_matrix.index.name = 'Isolate_ID'

print(f"Gene matrix shape: {gene_matrix.shape} (Isolates x Genes)")


# 4. CREATE THE MASTER METADATA TABLE

master_metadata = metadata.merge(gene_matrix, on='Isolate_ID', how='inner')
print(f"\nMaster Metadata shape: {master_metadata.shape}")

# Save this for Phase 2 & 3
master_metadata.to_csv(base_dir / "Phase1_Master_Metadata.csv", index=False)
print(f"✓ Saved master metadata to Phase1_Master_Metadata.csv")


# 5. GENERATE THE CLEAN PHASE 1 TABLE (Exact Counts)

print("\n" + "="*70)
print("PHASE 1 RESULT: EXACT COUNTS & PREVALENCE PER GROUP")
print("="*70)

# We will focus on the 5 island genes identified in your previous work
island_genes = ['topB', 'traC', 'dsbC', 'yhaV', 'parA_2']

# Find the exact column names in Panaroo (they might have suffixes like _1, _2)
# We will do a regex search for the base name
def find_gene_columns(base_name, columns):
    return [c for c in columns if base_name.lower() in c.lower()]

summary_data = []

for gene_base in island_genes:
    exact_cols = find_gene_columns(gene_base, master_metadata.columns)
    
    if not exact_cols:
        print(f"⚠️ Gene {gene_base} not found in matrix.")
        continue
        
    # Use the first matching column (or sum them if it's a multi-copy family)
    # For topB, we might have topB and topB_2. Let's check both.
    for col in exact_cols:
        row = {'Gene_Column': col, 'Base_Gene': gene_base}
        
        for group in ['A', 'B', 'C']:
            group_data = master_metadata[master_metadata['Group'] == group]
            n_total = len(group_data)
            n_present = group_data[col].sum()
            pct = (n_present / n_total) * 100 if n_total > 0 else 0
            
            row[f'Group_{group}_Total'] = n_total
            row[f'Group_{group}_Pres'] = n_present
            row[f'Group_{group}_Pct'] = round(pct, 1)
            
        summary_data.append(row)

phase1_table = pd.DataFrame(summary_data)

# Reorder columns for readability
cols = ['Base_Gene', 'Gene_Column', 
        'Group_A_Total', 'Group_A_Pres', 'Group_A_Pct',
        'Group_B_Total', 'Group_B_Pres', 'Group_B_Pct',
        'Group_C_Total', 'Group_C_Pres', 'Group_C_Pct']
phase1_table = phase1_table[[c for c in cols if c in phase1_table.columns]]

print(phase1_table.to_string(index=False))

# Save the table
phase1_table.to_csv(base_dir / "Phase1_Clean_Counts_Table.csv", index=False)
print(f"\n Saved clean counts table to Phase1_Clean_Counts_Table.csv")

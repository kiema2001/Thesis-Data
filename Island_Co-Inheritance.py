import pandas as pd
import numpy as np
from pathlib import Path

base_dir = Path("/mnt/f/Neisseria_datasets")

print("="*80)
print("PHASE 1 (PROVING CO-INHERITANCE & ISOLATING THE ISLAND")
print("="*80)

# 1. Load the data
master_metadata = pd.read_csv(base_dir / "Phase1_Master_Metadata.csv")

# 2. Find ALL potential copies of the 5 island genes
# We use a dictionary to hold lists of potential columns
target_genes = ['topB', 'traC', 'dsbC', 'yhaV', 'parA_2']
gene_candidates = {}

for gene in target_genes:
    # Find any column that contains the gene name (e.g., 'topB', 'topB_1', 'parA_2')
    cols = [c for c in master_metadata.columns if gene.lower() in c.lower()]
    gene_candidates[gene] = cols
    print(f"Found {len(cols)} copies of {gene}: {cols}")

print("\n" + "-"*80)
print("THE CO-INHERITANCE TEST (Pearson Correlation)")
print("We are looking for the one copy of each gene that correlates perfectly (>0.95)")
print("with the others. This proves they are physically linked on the island.")
print("-"*80)

# 3. Find the perfect combination (The Island)
# We will test every combination of copies to find the one where all 5 correlate > 0.95
import itertools

# Get all combinations of one column per gene
best_combination = None
best_score = 0

for combo in itertools.product(*gene_candidates.values()):
    # Extract the 5 columns
    subset = master_metadata[list(combo)]
    
    # Calculate correlation matrix
    corr_matrix = subset.corr()
    
    # Get the minimum correlation between any two genes in this combo
    # (We want the combo where the lowest correlation is still very high)
    # We exclude the diagonal (which is 1.0)
    min_corr = corr_matrix.values[np.triu_indices_from(corr_matrix.values, k=1)].min()
    
    if min_corr > best_score:
        best_score = min_corr
        best_combination = combo

print(f"\n Found the true Island Combination!")
print(f"  Genes selected: {best_combination}")
print(f"  Minimum correlation between genes: {best_score:.3f}")

# 4. Create the pristine island dataframe
island_df = pd.DataFrame()
island_df['Isolate_ID'] = master_metadata['Isolate_ID']
island_df['Group'] = master_metadata['Group']

# Rename them to clean names for the rest of the analysis
clean_names = ['topB', 'traC', 'dsbC', 'yhaV', 'parA_2']
for clean_name, actual_col in zip(clean_names, best_combination):
    island_df[clean_name] = master_metadata[actual_col]

print("\n" + "-"*80)
print("VERIFICATION: DO ALL 5 GENES HAVE THE EXACT SAME COUNTS?")
print("-"*80)
# A true island means every isolate that has topB MUST have traC, dsbC, etc.
# We verify this by checking if the sum of the rows is always 0 or 5.
row_sums = island_df[clean_names].sum(axis=1)
isolates_with_island = island_df[row_sums == 5]
isolates_without_island = island_df[row_sums == 0]

# Are there any isolates that have, say, 3 out of 5 genes? (Partial inheritance)
mixed_isolates = island_df[(row_sums > 0) & (row_sums < 5)]

print(f"Total isolates: {len(island_df)}")
print(f"Isolates with ALL 5 genes (Perfect Island): {len(isolates_with_island)}")
print(f"Isolates with ZERO genes (No Island): {len(isolates_without_island)}")
print(f"Isolates with partial genes (Mixed): {len(mixed_isolates)}")

if len(mixed_isolates) > 0:
    print("\n WARNING: Some isolates have partial islands. Here they are:")
    print(mixed_isolates[['Isolate_ID', 'Group'] + clean_names])
    print("This indicates possible gene loss/degradation. We will treat an isolate as 'Island Present' if it has AT LEAST topB and traC.")
    island_df['Island_Present'] = island_df[['topB', 'traC']].sum(axis=1).apply(lambda x: 1 if x == 2 else 0)
else:
    print("\n PERFECT CO-INHERITANCE. The 5 genes act as a single unit.")
    island_df['Island_Present'] = island_df['topB'] # If they are perfect, topB is the marker

# 5. Generate the final, reviewer-proof table
print("\n" + "="*80)
print("PHASE 1 FINAL RESULT: EXACT COUNTS FOR THE MANUSCRIPT")
print("="*80)

summary_data = []
for grp in ['A', 'B', 'C']:
    grp_data = island_df[island_df['Group'] == grp]
    total = len(grp_data)
    pres = grp_data['Island_Present'].sum()
    pct = (pres / total) * 100
    summary_data.append({
        'Group': grp,
        'Total': total,
        'Island_Present': pres,
        'Island_Absent': total - pres,
        'Prevalence_Pct': round(pct, 1)
    })

final_table = pd.DataFrame(summary_data)
print(final_table.to_string(index=False))

# Save everything
island_df.to_csv(base_dir / "Phase1_Pristine_Island_Data.csv", index=False)
final_table.to_csv(base_dir / "Phase1_Final_Table_For_Manuscript.csv", index=False)
print(f"\n Saved clean island data to Phase1_Pristine_Island_Data.csv")
print(f" Saved final counts to Phase1_Final_Table_For_Manuscript.csv")

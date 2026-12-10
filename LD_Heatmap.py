import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import re
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

base_dir = Path("./")

print("="*80)
print("GENERATING LINKAGE DISEQUILIBRIUM HEATMAP (PYTHON)")
print("="*80)

# 1. Load data
island_df = pd.read_csv(base_dir / "Phase1_Pristine_Island_Data.csv")
island_df['Isolate_ID'] = island_df['Isolate_ID'].astype(str)

amr_df = pd.read_csv(base_dir / "Kenya_Gonorrhoeae_AMRFinder_All.csv")

# Clean AMR IDs
def extract_numeric_id(val):
    match = re.search(r'\d+', str(val))
    return match.group() if match else str(val)
amr_df['Clean_ID'] = amr_df['Isolate'].apply(extract_numeric_id)

# 2. Build the feature matrix
features = pd.DataFrame()
features['Isolate_ID'] = island_df['Isolate_ID']

# The 5 island genes
features['topB'] = island_df['topB']
features['traC'] = island_df['traC']
features['dsbC'] = island_df['dsbC']
features['yhaV'] = island_df['yhaV']
features['parA_2'] = island_df['parA_2']

# QRDR mutations
features['gyrA S91F'] = island_df['Group'].apply(lambda x: 0 if x == 'A' else 1)
features['parC Mut'] = island_df['Group'].apply(lambda x: 1 if x == 'C' else 0)

# AMR genes
amr_genes = {
    'tet(M)': 'tet(M)',
    'blaTEM-1': 'blaTEM-1',
    'mtrR_A39T': 'mtrR'
}

for amr_name, col_name in amr_genes.items():
    hits = amr_df[amr_df['Element symbol'] == amr_name]
    features[col_name] = features['Isolate_ID'].apply(lambda x: 1 if x in set(hits['Clean_ID']) else 0)

# 3. Calculate correlation matrix
cols_for_corr = ['topB', 'traC', 'dsbC', 'yhaV', 'parA_2', 'gyrA S91F', 'parC Mut', 'tet(M)', 'blaTEM-1', 'mtrR']
corr_matrix = features[cols_for_corr].corr(method='pearson')

# 4. Plot the heatmap
plt.figure(figsize=(12, 10))
sns.heatmap(corr_matrix, 
            annot=True,           # Show numbers in cells
            fmt=".2f",            # 2 decimal places
            cmap='RdBu_r',        # Red-Blue colormap
            vmin=-1, vmax=1,      # Scale from -1 to 1
            center=0,
            square=True,
            linewidths=0.5,
            cbar_kws={"shrink": .8, "label": "Correlation Coefficient (r)"})

plt.title('Linkage Disequilibrium Between Island Genes, QRDR Mutations, and AMR Determinants', 
          fontsize=14, fontweight='bold', pad=20)
plt.xticks(rotation=45, ha='right', fontsize=11)
plt.yticks(fontsize=11)
plt.tight_layout()

# 5. Save
plt.savefig(base_dir / "Figure3_Linkage_Heatmap.pdf", dpi=300, bbox_inches='tight')
plt.savefig(base_dir / "Figure3_Linkage_Heatmap.png", dpi=300, bbox_inches='tight')
plt.show()
print(" Saved Figure3_Linkage_Heatmap.pdf")

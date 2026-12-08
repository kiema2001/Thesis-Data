import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
from pathlib import Path

base_dir = Path("/mnt/f/Neisseria_datasets")
island_df = pd.read_csv(base_dir / "Phase1_Pristine_Island_Data.csv")

print("="*80)
print("PHASE 2: GENUINE STATISTICAL ASSOCIATION (FISHER'S EXACT TEST)")
print("="*80)

def calculate_stats(group1, group2, group1_name, group2_name):
    """Calculates Fisher's Exact, OR, and 95% CI"""
    # Extract counts
    n1_total = len(group1)
    n1_pres = group1['Island_Present'].sum()
    n1_abs = n1_total - n1_pres
    
    n2_total = len(group2)
    n2_pres = group2['Island_Present'].sum()
    n2_abs = n2_total - n2_pres
    
    # 2x2 contingency table: [[Pres, Abs], [Pres, Abs]]
    table = [[n1_pres, n1_abs], [n2_pres, n2_abs]]
    
    # Fisher's Exact Test
    odds_ratio, p_value = fisher_exact(table, alternative='two-sided')
    
    # Calculate 95% Confidence Interval (Woolf's method)
    # Add 0.5 to avoid division by zero if a count is 0 (Haldane-Anscombe correction)
    a, b = n1_pres + 0.5, n1_abs + 0.5
    c, d = n2_pres + 0.5, n2_abs + 0.5
    
    log_or = np.log((a * d) / (b * c))
    se_log_or = np.sqrt((1/a) + (1/b) + (1/c) + (1/d))
    
    ci_lower = np.exp(log_or - 1.96 * se_log_or)
    ci_upper = np.exp(log_or + 1.96 * se_log_or)
    
    print(f"\n--- Comparison: {group1_name} vs {group2_name} ---")
    print(f"  {group1_name}: {n1_pres}/{n1_total} ({n1_pres/n1_total*100:.1f}%)")
    print(f"  {group2_name}: {n2_pres}/{n2_total} ({n2_pres/n2_total*100:.1f}%)")
    print(f"  Odds Ratio: {odds_ratio:.2f}")
    print(f"  95% CI: [{ci_lower:.2f} - {ci_upper:.2f}]")
    print(f"  P-value: {p_value:.2e}")
    
    if ci_lower > 1:
        print("  -> Statistically significant (CI does not cross 1.0)")
    else:
        print("  -> NOT significant (CI crosses 1.0)")
        
    return {
        'Comparison': f"{group1_name} vs {group2_name}",
        'OR': odds_ratio,
        'CI_Lower': ci_lower,
        'CI_Upper': ci_upper,
        'P_value': p_value
    }

# Define our groups
group_A = island_df[island_df['Group'] == 'A']
group_B = island_df[island_df['Group'] == 'B']
group_C = island_df[island_df['Group'] == 'C']

# Run the three comparisons
results = []
results.append(calculate_stats(group_C, group_B, "Group C (Dual)", "Group B (Single)"))  # The main finding
results.append(calculate_stats(group_B, group_A, "Group B (Single)", "Group A (WT)"))     # The fitness collapse
results.append(calculate_stats(group_C, group_A, "Group C (Dual)", "Group A (WT)"))       # The overall enrichment

# Save results
results_df = pd.DataFrame(results)
results_df.to_csv(base_dir / "Phase2_Statistical_Results.csv", index=False)
print(f"\n Saved statistical results to Phase2_Statistical_Results.csv")

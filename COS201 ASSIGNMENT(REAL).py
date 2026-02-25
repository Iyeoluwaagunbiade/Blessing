# First, install and import necessary libraries
# Run these commands in your terminal first:
# pip install chembl_webresource_client pandas matplotlib

import os

from chembl_webresource_client.new_client import new_client
import pandas as pd
import matplotlib.pyplot as plt

# Initialize the ChEMBL client
molecule = new_client.molecule
target = new_client.target
activity = new_client.activity

# 1. Search for Plasmodium falciparum targets
print("Searching for Plasmodium falciparum targets...")
falciparum_targets = target.search('plasmodium falciparum')

# Convert to DataFrame and display
targets_df = pd.DataFrame(falciparum_targets)
print(f"Found {len(targets_df)} targets")
print(targets_df[['target_chembl_id', 'pref_name', 'organism', 'target_type']].head(10))

# 2. Get a specific P. falciparum target (e.g., PfDHFR - Dihydrofolate reductase)
# You can modify this to any target of interest
specific_target = 'CHEMBL2363546'  # This is Plasmodium falciparum DHFR-TS

# 3. Get activities for this target
print(f"\nFetching activities for target {specific_target}...")
activities = activity.filter(target_chembl_id=specific_target).filter(standard_type__in=['IC50', 'Ki', 'EC50'])

# Convert to DataFrame
activities_df = pd.DataFrame(activities)
print(f"Found {len(activities_df)} activities")

# 4. Clean and filter the data
# Keep only relevant columns and remove NaN values
if not activities_df.empty:
    # Select important columns
    columns_to_keep = ['molecule_chembl_id', 'standard_type', 'standard_value', 
                       'standard_units', 'assay_description', 'document_chembl_id']
    
    available_cols = [col for col in columns_to_keep if col in activities_df.columns]
    df_clean = activities_df[available_cols].copy()
    
    # Remove rows with missing standard values
    df_clean = df_clean.dropna(subset=['standard_value'])
    
    # Convert standard_value to numeric
    df_clean['standard_value'] = pd.to_numeric(df_clean['standard_value'], errors='coerce')
    df_clean = df_clean.dropna(subset=['standard_value'])
    
    print(f"\nCleaned data: {len(df_clean)} activities")
    print("\nFirst few entries:")
    print(df_clean.head(10))
    
    # 5. Sort by potency (lower IC50 = more potent)
    df_sorted = df_clean.sort_values('standard_value')
    
    print("\nTop 10 most potent inhibitors:")
    print(df_sorted[['molecule_chembl_id', 'standard_type', 'standard_value', 'standard_units']].head(10))
    
    # 6. Get molecule details for top inhibitors
    top_molecules = df_sorted['molecule_chembl_id'].head(10).tolist()
    
    print("\nFetching details for top inhibitors...")
    top_molecule_details = []
    for mol_id in top_molecules:
        mol_info = molecule.get(mol_id)
        if mol_info:
            top_molecule_details.append({
                'molecule_chembl_id': mol_id,
                'pref_name': mol_info.get('pref_name', 'N/A'),
                'molecule_type': mol_info.get('molecule_type', 'N/A'),
                'max_phase': mol_info.get('max_phase', 0),
                'structure_type': mol_info.get('structure_type', 'N/A')
            })
    
    mol_details_df = pd.DataFrame(top_molecule_details)
    print("\nTop inhibitors details:")
    print(mol_details_df)
    
    # 7. Visualize the distribution of activities
    plt.figure(figsize=(10, 6))
    
    # Convert to nM for better visualization
    df_nM = df_clean[df_clean['standard_units'] == 'nM'].copy()
    if not df_nM.empty:
        plt.hist(np.log10(df_nM['standard_value']), bins=30, edgecolor='black')
        plt.xlabel('log10(IC50 in nM)')
        plt.ylabel('Frequency')
        plt.title(f'Distribution of inhibitor potencies for {specific_target}')
        plt.grid(True, alpha=0.3)
        plt.show()
    
    # 8. Export results
    df_sorted.to_csv('falciparum_inhibitors.csv', index=False)
    print("\nResults saved to 'falciparum_inhibitors.csv'")

else:
    print("No activities found for this target")

# 9. Search for multiple P. falciparum targets
print("\n\n=== SEARCHING FOR MULTIPLE P. FALCIPARUM TARGETS ===")

# Common P. falciparum drug targets
target_names = [
    'Plasmodium falciparum DHFR',
    'Plasmodium falciparum cytochrome b',
    'Plasmodium falciparum dihydroorotate dehydrogenase',
    'Plasmodium falciparum proteasome',
    'falciparum kinase'
]

for target_name in target_names:
    print(f"\nSearching for: {target_name}")
    results = target.search(target_name)
    
    if results:
        target_info = results[0]  # Get first result
        print(f"  Target ChEMBL ID: {target_info['target_chembl_id']}")
        print(f"  Organism: {target_info['organism']}")
        print(f"  Target Type: {target_info['target_type']}")
        
        # Get a few activities for this target
        acts = activity.filter(target_chembl_id=target_info['target_chembl_id']).filter(standard_type='IC50')[:5]
        if acts:
            print(f"  Found {len(acts)} IC50 activities")
        else:
            print("  No IC50 activities found")
    else:
        print("  No targets found")

# 10. Function to search for inhibitors of a specific protein
def search_falciparum_inhibitors(protein_name, organism='Plasmodium falciparum'):
    """
    Search for inhibitors of a specific P. falciparum protein
    
    Args:
        protein_name: Name of the protein (e.g., 'DHFR', 'cytochrome b')
        organism: Organism name (default: Plasmodium falciparum)
    
    Returns:
        DataFrame with inhibitor information
    """
    search_query = f"{organism} {protein_name}"
    print(f"\nSearching for: {search_query}")
    
    targets = target.search(search_query)
    
    if not targets:
        print(f"No targets found for {search_query}")
        return None
    
    all_inhibitors = []
    
    for t in targets[:3]:  # Check first 3 targets
        target_id = t['target_chembl_id']
        print(f"  Checking target: {t['pref_name']} ({target_id})")
        
        acts = activity.filter(target_chembl_id=target_id).filter(
            standard_type__in=['IC50', 'Ki', 'EC50']
        )[:100]  # Limit to 100 activities per target
        
        for act in acts:
            if act.get('standard_value') and act.get('standard_units'):
                all_inhibitors.append({
                    'target_name': t['pref_name'],
                    'target_chembl_id': target_id,
                    'molecule_chembl_id': act.get('molecule_chembl_id'),
                    'standard_type': act.get('standard_type'),
                    'standard_value': act.get('standard_value'),
                    'standard_units': act.get('standard_units'),
                    'assay_description': act.get('assay_description')
                })
    
    if all_inhibitors:
        df = pd.DataFrame(all_inhibitors)
        df['standard_value'] = pd.to_numeric(df['standard_value'], errors='coerce')
        df = df.dropna(subset=['standard_value'])
        df = df.sort_values('standard_value')
        
        print(f"\nFound {len(df)} inhibitors for {protein_name}")
        return df
    else:
        print(f"No inhibitors found for {protein_name}")
        return None

# Example usage
dihydrofolate_reductase_inhibitors = search_falciparum_inhibitors('DHFR')
if dihydrofolate_reductase_inhibitors is not None:
    print("\nTop DHFR inhibitors:")
    print(dihydrofolate_reductase_inhibitors.head(10))

# Save to Desktop (this WILL work)
desktop = os.path.join(os.path.expanduser("~"), "Desktop") 
filepath = os.path.join(desktop, "falciparum_targets_list.csv")

targets_df[['target_chembl_id', 'pref_name']].to_csv(filepath, index=False)
print(f"\n SUCCESS! File saved to: {filepath}")
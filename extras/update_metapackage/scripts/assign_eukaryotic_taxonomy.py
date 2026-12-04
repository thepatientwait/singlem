#!/usr/bin/env python3

import argparse
import pandas as pd
import sys
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description='Assign eukaryotic taxonomy to SingleM OTU tables')
    parser.add_argument('--otu-table-list', type=str, required=True,
                        help='File containing list of OTU table paths')
    parser.add_argument('--taxonomy-mapping', type=str, required=True,
                        help='Path to taxonomy mapping TSV file')
    
    args = parser.parse_args()
    
    # Read taxonomy mapping
    taxonomy_df = pd.read_csv(args.taxonomy_mapping, sep='\t')
    taxonomy_dict = dict(zip(taxonomy_df['taxon_id'], taxonomy_df['parsed_taxon_string']))
    
    # Read OTU table list
    with open(args.otu_table_list, 'r') as f:
        otu_table_paths = [line.strip() for line in f if line.strip()]
    
    # Process each OTU table
    all_results = []
    
    for otu_table_path in otu_table_paths:
        if not Path(otu_table_path).exists():
            print(f"Warning: OTU table not found: {otu_table_path}", file=sys.stderr)
            continue
        
        try:
            # Read OTU table
            otu_df = pd.read_csv(otu_table_path, sep='\t')
            
            # Extract taxon_id from sample name (assumes format like "group/taxon_id")
            if 'sample' in otu_df.columns:
                # Extract taxon_id from the sample name
                otu_df['taxon_id'] = otu_df['sample'].str.extract(r'/([^/]+)$')[0]
                
                # Assign taxonomy
                otu_df['taxonomy'] = otu_df['taxon_id'].map(taxonomy_dict)
                
                # Fill missing taxonomies with default eukaryotic taxonomy
                otu_df['taxonomy'] = otu_df['taxonomy'].fillna('d__Eukaryota')
                
                all_results.append(otu_df)
            
        except Exception as e:
            print(f"Error processing {otu_table_path}: {e}", file=sys.stderr)
    
    # Combine all results
    if all_results:
        combined_df = pd.concat(all_results, ignore_index=True)
        
        # Write to stdout
        combined_df.to_csv(sys.stdout, sep='\t', index=False)
    else:
        print("No valid OTU tables found", file=sys.stderr)
        sys.exit(1)

if __name__ == '__main__':
    main()
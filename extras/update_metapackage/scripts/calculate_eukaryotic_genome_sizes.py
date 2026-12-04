#!/usr/bin/env python3

import argparse
import logging
import sys
import os
import polars as pl
from pathlib import Path

import gzip

sys.path = [os.path.join(os.path.dirname(os.path.realpath(__file__)),'..','..','..')] + sys.path

from singlem.genome_size import GenomeSizes

def calculate_genome_size_from_faa(faa_path):
    """Calculate approximate genome size from protein file"""
    try:
        with gzip.open(faa_path, 'rt') as f:
            total_na_length = 0
            for line in f:
                if not line.startswith('>'):
                    total_na_length += len(line.strip())

        return total_na_length
    except Exception as e:
        logging.error(f"Error processing {faa_path}: {e}")
        return None

def main():
    parent_parser = argparse.ArgumentParser(add_help=False)
    parent_parser.add_argument('--debug', help='output debug information', action="store_true")
    parent_parser.add_argument('--quiet', help='only output errors', action="store_true")
    parent_parser.add_argument('--taxonomy-mapping', type=str, required=True,
                        help='Path to taxonomy mapping TSV file')
    parent_parser.add_argument('--genome-dir', type=str, required=True,
                        help='Directory containing genome .faa files')
    
    args = parent_parser.parse_args()
    
    # Setup logging
    if args.debug:
        loglevel = logging.DEBUG
    elif args.quiet:
        loglevel = logging.ERROR
    else:
        loglevel = logging.INFO
    logging.basicConfig(level=loglevel, format='%(asctime)s %(levelname)s: %(message)s', datefmt='%Y/%m/%d %I:%M:%S %p')
    
    # Read taxonomy mapping
    taxonomy_df = pl.read_csv(args.taxonomy_mapping, separator='\t')
    logging.info(f"Read in {len(taxonomy_df)} taxonomy entries")
    
    # Find all .faa files in genome directory
    genome_dir = Path(args.genome_dir)
    
    faa_files = list(genome_dir.rglob('*.fasta.gz'))
    
    logging.info(f"Found {len(faa_files)} .fasta files")
    
    # Calculate genome sizes
    results = []
    
    for faa_path in faa_files:
        # Extract taxon_id from path
        # Assumes path format like: group/taxon_id.faa or similar
        relative_path = faa_path.relative_to(genome_dir)
        taxon_id = relative_path.stem.split('.')[0]
        
        # Calculate genome size
        genome_size = calculate_genome_size_from_faa(faa_path)
        
        if genome_size is not None:
            results.append({
                'taxon_id': taxon_id,
                'genome_size': genome_size
            })
        else:
            logging.warning(f"Could not calculate genome size for {taxon_id}")
    
    if not results:
        logging.error("No genome sizes calculated")
        sys.exit(1)
    
    # Convert to polars DataFrame
    genome_sizes_df = pl.DataFrame(results)
    logging.info(f"Calculated genome sizes for {len(genome_sizes_df)} genomes")
    
    logging.info(genome_sizes_df)
    logging.info(taxonomy_df)

    genome_tax_df = genome_sizes_df.join(
        taxonomy_df, 
        on='taxon_id', 
        how='inner'
    )
    
    if len(genome_tax_df) == 0:
        logging.error("No genomes matched with taxonomy data")
        sys.exit(1)
    
    logging.info(f"Matched {len(genome_tax_df)} genomes with taxonomy")
    
    # Use the same GenomeSizes calculation as the original script
    final = GenomeSizes.calculate_rank_genome_sizes(
        list(genome_tax_df['parsed_taxon_string']),
        list(genome_tax_df['genome_size'])
    )
    
    # Write to stdout in the same format as original
    final.write_csv("/dev/stdout", separator="\t")

if __name__ == '__main__':
    main()
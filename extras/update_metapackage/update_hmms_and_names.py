#!/usr/bin/env python3

import argparse
import os
import sys
from pathlib import Path

def extract_packages_from_metapackage(metapackage_path):
    """Extract package names from a SingleM metapackage directory"""
    metapackage_dir = Path(metapackage_path)
    
    if not metapackage_dir.exists():
        raise FileNotFoundError(f"Metapackage not found: {metapackage_path}")
    
    # Look for .spkg directories in the metapackage
    spkg_files = list(metapackage_dir.glob("*.spkg"))
    
    if not spkg_files:
        raise ValueError(f"No .spkg files found in {metapackage_path}")
    
    # Extract package names (remove .spkg extension)
    package_names = [spkg.stem for spkg in spkg_files]
    package_names.sort()  # Sort for consistent output
    
    print(f"Found {len(package_names)} packages in metapackage", file=sys.stderr)
    
    return package_names

def create_hmms_and_names_content(package_names, package_type="eukaryota"):
    """Create the content for hmms_and_names file"""
    lines = ["HMM\ttype\tname\tname_without_number"]
    
    for package_name in package_names:
        line = f"{package_name}\t{package_type}\t{package_name}\t{package_name}"
        lines.append(line)
    
    return "\n".join(lines)

def main():
    parser = argparse.ArgumentParser(
        description="Update hmms_and_names file with packages from a SingleM metapackage"
    )
    parser.add_argument(
        "--metapackage", 
        type=str, 
        required=True,
        help="Path to the SingleM metapackage directory"
    )
    parser.add_argument(
        "--output", 
        type=str, 
        default="hmms_and_names",
        help="Output file path (default: hmms_and_names)"
    )
    parser.add_argument(
        "--package-type", 
        type=str, 
        default="eukaryota",
        choices=["eukaryota", "bacteria", "archaea", "both"],
        help="Package type to use in the file (default: eukaryota)"
    )
    parser.add_argument(
        "--dry-run", 
        action="store_true",
        help="Print output to stdout instead of writing to file"
    )
    
    args = parser.parse_args()
    
    try:
        # Extract package names from metapackage
        package_names = extract_packages_from_metapackage(args.metapackage)
        
        # Create file content
        content = create_hmms_and_names_content(package_names, args.package_type)
        
        if args.dry_run:
            # Print to stdout
            print(content)
        else:
            # Write to file
            with open(args.output, 'w') as f:
                f.write(content)
            
            print(f"Updated {args.output} with {len(package_names)} packages from {args.metapackage}", 
                  file=sys.stderr)
    
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()
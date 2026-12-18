
"""
pyTHiA-CNA.py:Python Toolkit for informed Copy Number Annotation - Copy Number Annotation Tool

This script annotates copy number segments with gene information from GTF files.
It identifies genes that overlap with copy number segments and categorizes the
overlap type (full coverage, partial coverage, or uncovered).

Copyright (C) 2024 Navonil De Sarkar <ndesarkar@mcw.edu>

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.


Usage:
    python pyTHiA-CNA.py -s segments.txt -g annotation.gtf -o output.txt

Authors:
        Navonil De Sarkar¹²³ <ndesarkar@mcw.edu, navonil.de@gmail.com> (Algorithm Design)
        Bindita Chaudhuri² <bindita91@gmail.com> (Founding Developer)
        Divin Wilson¹ <divinewilson069@mcw.edu> (Current & Lead Developer)
    
Affiliations:
        ¹Medical college of Wisconsin, milwaukee, WI
        ²University of Washington, Seattle, WA 
        ³Fred Hutchinson Cancer Center, Seattle, WA 
        
Version: 2.0.0
Date: 2024-09-18
"""


import argparse
import pandas as pd
import sys
from pathlib import Path
import logging

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


def parse_arguments():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description='Annotate copy number segments with gene information',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Enable writing uncovered genes (default):
  python copy_number_annotation.py -s segments.txt -g annotation.gtf -o output.txt -f T
  
  # Disable writing uncovered genes:
  python copy_number_annotation.py -s segments.txt -g annotation.gtf -o output.txt -f F
        """
    )
    
    parser.add_argument(
        '-s', '--segfile', 
        type=str, 
        required=True,
        help="Path to copy number segments file"
    )
    
    parser.add_argument(
        '-g', '--gtffile', 
        type=str, 
        required=True,
        help="Path to GTF annotation file"
    )
    
    parser.add_argument(
        '-o', '--output', 
        type=str, 
        required=True,
        help="Path to output file"
    )
    
    parser.add_argument(
        '-f', '--flag', 
        type=str, 
        choices=['T', 'F', 'True', 'False', 'true', 'false'],
        default='F',
        help="Include uncovered genes in output (T/F, default: F)"
    )
    
    return parser.parse_args()


def validate_files(segfile, gtffile):
    """Validate that input files exist."""
    for filepath in [segfile, gtffile]:
        if not Path(filepath).exists():
            raise FileNotFoundError(f"Input file not found: {filepath}")
        if not Path(filepath).is_file():
            raise ValueError(f"Path is not a file: {filepath}")


def load_segments_file(segfile):
    """
    Load copy number segments file.
    
    Expected format: chromosome, start, end, [other columns...]
    """
    try:
        # Try to read the file and infer structure
        df = pd.read_csv(segfile, sep='\t', header=0)
        
        # Ensure we have the required columns
        if len(df.columns) < 3:
            raise ValueError(f"Segments file must have at least 3 columns, found {len(df.columns)}")
        
        # Standardize column names for the first few columns
        columns = ['chromosome', 'start', 'end'] + list(df.columns[3:])
        df.columns = columns
        
        # Clean chromosome names (remove quotes if present)
        df['chromosome'] = df['chromosome'].astype(str).str.strip('"')
        
        # Ensure start and end are numeric
        df['start'] = pd.to_numeric(df['start'], errors='coerce')
        df['end'] = pd.to_numeric(df['end'], errors='coerce')
        
        # Remove rows with invalid coordinates
        df = df.dropna(subset=['start', 'end'])
        
        logger.info(f"Loaded {len(df)} copy number segments")
        return df
        
    except Exception as e:
        raise RuntimeError(f"Error loading segments file {segfile}: {str(e)}")


def load_gtf_file(gtffile):
    """
    Load GTF file and extract gene information.
    
    Returns DataFrame with gene entries only.
    """
    try:
        # GTF column names
        gtf_columns = [
            'seqname', 'source', 'feature', 'start', 'end', 
            'score', 'strand', 'frame', 'attribute'
        ]
        
        # Read GTF file
        df = pd.read_csv(gtffile, sep='\t', comment='#', names=gtf_columns, header=None)
        
        # Filter for gene entries only
        gene_df = df[df['feature'] == 'gene'].copy()
        
        if len(gene_df) == 0:
            raise ValueError("No gene entries found in GTF file")
        
        # Parse attributes to extract gene information
        gene_df = parse_gtf_attributes(gene_df)
        
        # Clean chromosome names
        gene_df['seqname'] = gene_df['seqname'].astype(str).str.strip('"')
        
        logger.info(f"Loaded {len(gene_df)} genes from GTF file")
        return gene_df
        
    except Exception as e:
        raise RuntimeError(f"Error loading GTF file {gtffile}: {str(e)}")


def parse_gtf_attributes(df):
    """
    Parse GTF attribute column to extract gene_id, gene_type, and gene_name.
    """
    def extract_attribute(attr_string, key):
        """Extract a specific attribute from GTF attribute string."""
        try:
            for item in attr_string.split(';'):
                if key in item:
                    return item.split('"')[1]
        except:
            pass
        return 'unknown'
    
    # Extract gene attributes
    df['gene_id'] = df['attribute'].apply(lambda x: extract_attribute(x, 'gene_id'))
    df['gene_type'] = df['attribute'].apply(lambda x: extract_attribute(x, 'gene_type'))
    df['gene_name'] = df['attribute'].apply(lambda x: extract_attribute(x, 'gene_name'))
    
    return df


def calculate_overlap_type(gene_start, gene_end, seg_start, seg_end):
    """
    Calculate overlap type between gene and segment.
    
    Returns:
        1: Full coverage (gene completely within segment)
        0.6: Partial coverage (gene start within segment, gene end outside)
        0.3: Partial coverage (gene start outside segment, gene end within)
        0: No overlap
    """
    gene_start, gene_end = int(gene_start), int(gene_end)
    seg_start, seg_end = int(seg_start), int(seg_end)
    
    # Full coverage: gene completely within segment
    if gene_start >= seg_start and gene_end <= seg_end:
        return 1.0
    # Partial coverage: gene starts before segment but ends within
    elif gene_start < seg_start and gene_end > seg_start and gene_end <= seg_end:
        return 0.3
    # Partial coverage: gene starts within segment but ends after
    elif gene_start >= seg_start and gene_start <= seg_end and gene_end > seg_end:
        return 0.6
    # No overlap
    else:
        return 0.0


def annotate_genes_with_segments(genes_df, segments_df, include_uncovered=False):
    """
    Annotate genes with overlapping copy number segments.
    
    Returns DataFrame with annotated gene information.
    """
    results = []
    
    logger.info("Starting gene annotation...")
    genes_df = genes_df.reset_index(drop=True)
    
    for row_num, (idx, gene) in enumerate(genes_df.iterrows()):
        
        if row_num % 1000 == 0:
            logger.info(f"Processing gene {row_num + 1}/{len(genes_df)}")
        
        if row_num +1 == len(genes_df):
            logger.info(f"Processing gene {row_num +1}/{len(genes_df)}")
        
        # Find segments on the same chromosome
        matching_segments = segments_df[segments_df['chromosome'] == gene['seqname']]
        
        gene_annotated = False
        
        for _, segment in matching_segments.iterrows():
            overlap = calculate_overlap_type(
                gene['start'], gene['end'],
                segment['start'], segment['end']
            )
            
            if overlap > 0:
                # Create annotation record
                result = create_annotation_record(gene, segment, overlap)
                results.append(result)
                gene_annotated = True
                
                # For full coverage, we can break (no need to check other segments)
                if overlap == 1.0:
                    break
        
        # Add uncovered genes if requested
        if not gene_annotated and include_uncovered:
            result = create_uncovered_record(gene)
            results.append(result)
    
    return pd.DataFrame(results)


def create_annotation_record(gene, segment, overlap):
    """Create annotation record for gene-segment overlap."""
    # Determine coverage type
    if overlap == 1.0:
        coverage_type = 'fcov'  # full coverage
        adj_start, adj_end = gene['start'], gene['end']
    elif overlap == 0.3:
        coverage_type = 'pcov'  # partial coverage
        adj_start, adj_end = segment['end'], gene['end']  # Adjust start to segment boundary
    elif overlap == 0.6:
        coverage_type = 'pcov'  # partial coverage  
        adj_start, adj_end = gene['start'], segment['start']  # Adjust end to segment boundary
    else:
        coverage_type = 'ucov'  # uncovered
        adj_start, adj_end = gene['start'], gene['end']
    
    # Get segment data (last 4 columns typically contain copy number info)
    segment_cols = segment.iloc[-4:].values
    
    return {
        'seqname': gene['seqname'],
        'source': gene['source'], 
        'feature': gene['feature'],
        'start': adj_start,
        'end': adj_end,
        'gene_id': gene['gene_id'],
        'gene_type': gene['gene_type'],
        'gene_name': gene['gene_name'],
        'seg_col1': segment_cols[0] if len(segment_cols) > 0 else '.',
        'seg_col2': segment_cols[1] if len(segment_cols) > 1 else '.',
        'seg_col3': segment_cols[2] if len(segment_cols) > 2 else '.',
        'seg_col4': segment_cols[3] if len(segment_cols) > 3 else '.',
        'coverage_type': coverage_type
    }


def create_uncovered_record(gene):
    """Create record for uncovered gene."""
    return {
        'seqname': gene['seqname'],
        'source': gene['source'],
        'feature': gene['feature'], 
        'start': gene['start'],
        'end': gene['end'],
        'gene_id': gene['gene_id'],
        'gene_type': gene['gene_type'],
        'gene_name': gene['gene_name'],
        'seg_col1': '.',
        'seg_col2': '.',
        'seg_col3': '.',
        'seg_col4': '.',
        'coverage_type': 'ucov'
    }


def save_results(results_df, output_file):
    """Save results to output file."""
    try:
        results_df.to_csv(output_file, sep='\t', index=False, header=False)
        logger.info(f"Results saved to {output_file}")
        logger.info(f"Total annotated genes: {len(results_df)}")
        
        # Print coverage statistics
        coverage_stats = results_df['coverage_type'].value_counts()
        logger.info("Coverage statistics:")
        for cov_type, count in coverage_stats.items():
            cov_names = {
                'fcov': 'Full coverage',
                'pcov': 'Partial coverage', 
                'ucov': 'Uncovered'
            }
            logger.info(f"  {cov_names.get(cov_type, cov_type)}: {count}")
            
    except Exception as e:
        raise RuntimeError(f"Error saving results to {output_file}: {str(e)}")


def main():
    """Main function."""
    try:
        # Parse arguments
        args = parse_arguments()
        
        # Convert flag to boolean
        include_uncovered = args.flag.lower() in ['t', 'true']
        
        logger.info("Starting copy number annotation...")
        logger.info(f"Segments file: {args.segfile}")
        logger.info(f"GTF file: {args.gtffile}")
        logger.info(f"Output file: {args.output}")
        logger.info(f"Include uncovered genes: {include_uncovered}")
        
        # Validate input files
        validate_files(args.segfile, args.gtffile)
        
        # Load data
        logger.info("Loading input files...")
        segments_df = load_segments_file(args.segfile)
        genes_df = load_gtf_file(args.gtffile)
        
        # Perform annotation
        results_df = annotate_genes_with_segments(genes_df, segments_df, include_uncovered)
        
        # Save results
        save_results(results_df, args.output)
        
        logger.info("Copy number annotation completed successfully!")
        
    except Exception as e:
        logger.error(f"Error: {str(e)}")
        sys.exit(1)


if __name__ == '__main__':
    main()

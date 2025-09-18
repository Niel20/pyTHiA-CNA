# Test Data

This directory contains sample data for testing the gene coverage analysis tool.

## Input Files
- `sample.gtf`: Sample gene annotation file in GTF format
- `sample_segments.txt`: Tab-delimited copy number segment file

## Output Files  
- `expected_results.txt`: Expected analysis results for validation

## Usage
Run tests using: `python pyTHiA-CNA.py -s test_data/input/sample_segments.txt -g test_data/input/sample.gtf -o test_data/input/expected_results.txt`

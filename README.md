# pyTHiA-CNA.py: Python Toolkit for informed Copy Number Annotation

A Python tool for annotating copy number segments with gene information from GTF files. This tool identifies genes that overlap with copy number segments and categorizes the overlap type.

## Features

- **Fast Processing**: Built with pandas for efficient data handling
- **Flexible Input**: Supports standard GTF and tab-delimited segment files including Sequenza segment files
- **Gene-Only Annotations**: Focuses specifically on gene annotations for targeted analysis
- **Coverage Analysis**: Infers and categorizes gene-segment overlaps as fully covered, partially covered, or uncovered regions separately
- **Multi-Platform Compatibility**: Works with WGS (Whole Genome Sequencing), WES (Whole Exome Sequencing), and targeted sequencing data
- **Sequenza Integration**: Optimized to work seamlessly with Sequenza segment files as input
- **Detailed Logging**: Comprehensive progress tracking and statistics
- **Error Handling**: Robust input validation and error reporting

## Installation

### Requirements

- Python 3.7+
- pandas
- pathlib (included in Python 3.4+)

### Install Dependencies

```bash
pip install pandas
```

Or using conda:

```bash
conda install pandas
```

### Download

```bash
git clone https://github.com/Niel20/pyTHiA-CNA.git
cd pyTHiA-CNA
```

## Usage

### Basic Usage

```bash
python copy_number_annotation.py -s segments.txt -g annotation.gtf -o output.txt
```

### Command Line Options

- `-s, --segfile`: Path to copy number segments file (required)
- `-g, --gtffile`: Path to GTF annotation file (required)  
- `-o, --output`: Path to output file (required)
- `-f, --flag`: Include uncovered genes in output (T/F, default: F)

### Examples

Exclude uncovered genes (default):
```bash
python copy_number_annotation.py -s segments.txt -g gencode.gtf -o annotated_output.txt -f F
```

Include uncovered genes :
```bash
python pyTHiA-CNA.py -s segments.txt -g gencode.gtf -o annotated_output.txt -f T
```

## Input File Formats

### Copy Number Segments File

Tab-delimited file with columns:
```
chromosome    start    end    [additional_columns...]
chr1          1000     2000   0.5    100    
chr1          3000     4000   -0.3   150
```

### GTF File

Standard GTF format with gene annotations:
```
chr1    source    gene    1000    2000    .    +    .    gene_id "GENE1"; gene_type "protein_coding"; gene_name "GENE1";
```

## Output Format

Tab-delimited file with columns:
```
seqname source feature start end gene_id gene_type gene_name seg_col1 seg_col2 seg_col3 seg_col4 coverage_type
```

### Coverage Types

- **fcov**: Full coverage - gene completely within segment
- **pcov**: Partial coverage - gene partially overlaps segment  
- **ucov**: Uncovered - gene not covered by any segment (optional)

## Performance

The tool processes large datasets efficiently:
- ~1000 genes/second on typical hardware
- Memory usage scales with input file size
- Progress logging every 1000 genes processed

## Example Output Statistics

```
2024-01-15 10:30:15 - INFO - Results saved to output.txt
2024-01-15 10:30:15 - INFO - Total annotated genes: 25000
2024-01-15 10:30:15 - INFO - Coverage statistics:
2024-01-15 10:30:15 - INFO -   Full coverage: 15000
2024-01-15 10:30:15 - INFO -   Partial coverage: 3000
2024-01-15 10:30:15 - INFO -   Uncovered: 7000
```

## Error Handling

The tool includes comprehensive error handling for:
- Missing input files
- Invalid file formats
- Corrupted data
- Memory issues with large files


## License

This project is licensed under the GNU General Public License v3.0 - see the [LICENSE](LICENSE) file for details.


## Changelog

### Version 2.0.0
- Complete rewrite using pandas for better performance
- Improved error handling and logging
- Enhanced command line interface
- Better documentation and code structure
- 

## Contributors

- **divinewilson** ([@divinewilson](https://github.com/divinewilson)) - Main developer and maintainer

Want to contribute? Check out our [contribution guidelines](CONTRIBUTING.md)!


## Support

For questions, issues, or feature requests, please:
1. Check the [Issues](https://github.com/Niel20/pyTHiA-CNA/issues) page
2. Create a new issue if your problem isn't already listed
3. Provide sample data and error messages when reporting bugs

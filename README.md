# Isomorph-1

**Autonomous Discovery of High-Impact Regulatory Variants**

Isomorph-1 is a Python CLI tool that performs autonomous discovery of high-impact regulatory variants using the AlphaGenome API and public genomic datasets.

## Overview

Most GWAS studies report the strongest statistical association, but that SNP is often just a "bystander." Isomorph-1 finds the **actual causal variant** nearby that AlphaGenome identifies as the functional driver.

### What Isomorph-1 Does

1. **Variant Ingestion**: Connects to the GWAS Catalog REST API to pull lead variants (SNPs) for a user-specified trait
2. **Regulatory Expansion**: Uses Ensembl's REST API to find all non-coding variants in a 1Mb window that are in high Linkage Disequilibrium (R² > 0.8)
3. **AlphaGenome Scoring**: Runs each variant through AlphaGenome requesting specific tracks:
   - **CAGE**: Finds shifts in transcription initiation
   - **ATAC**: Finds changes in chromatin accessibility (the "on/off" switch)
   - **SPLICE_SITES**: Identifies "silent" mutations that actually disrupt RNA processing
4. **Novel Discovery Logic**: Cross-references high-impact hits against ClinVar. If a hit has "Unknown Significance" (VUS) in ClinVar but a high functional score in AlphaGenome, it's flagged as a **Novel Discovery**
5. **Discovery Report**: Generates a CSV sorted by **Isomorphic Delta** (the magnitude of predicted change between Reference and Variant sequences)

## Installation

```bash
# Clone the repository
git clone https://github.com/your-org/isomorph-1.git
cd isomorph-1

# Install with pip
pip install -e .

# Or install dependencies directly
pip install -r requirements.txt
```

### Requirements

- Python 3.10+
- AlphaGenome API access (`alphagenome` package)
- Internet access for public API queries

## Usage

### Basic Usage

```bash
# Analyze Type 2 Diabetes variants
isomorph1 "Type 2 Diabetes"

# Analyze Alzheimer's Disease with custom output directory
isomorph1 "Alzheimer's Disease" --output-dir ./reports

# Run with mock AlphaGenome predictions (for testing)
isomorph1 "Parkinson's Disease" --mock-alphagenome
```

### Command Line Options

```
Usage: isomorph1 [OPTIONS] TRAIT

  Isomorph-1: Autonomous discovery of high-impact regulatory variants.

Arguments:
  TRAIT  The trait to analyze (e.g., "Type 2 Diabetes")

Options:
  -o, --output-dir PATH      Output directory for reports [default: ./isomorph1_output]
  --r2-threshold FLOAT       R² threshold for LD expansion [default: 0.8]
  --delta-threshold FLOAT    Minimum Isomorphic Delta for high impact [default: 0.1]
  --max-lead-variants INT    Maximum number of lead variants to process
  --max-ld-variants INT      Maximum LD variants per lead variant
  --mock-alphagenome         Use mock AlphaGenome predictions (for testing)
  --ncbi-api-key TEXT        NCBI API key for ClinVar queries
  -v, --verbose              Enable verbose logging
  --help                     Show this message and exit.
```

### Running as a Module

```bash
python -m isomorph1.main "Type 2 Diabetes"
```

## Output

Isomorph-1 generates several output files:

### Discovery Report CSV

`isomorph1_discovery_<trait>_<timestamp>.csv`

Columns:
- `rank`: Rank by Isomorphic Delta
- `rsid`: Variant rsID
- `chromosome`, `position`: Genomic location
- `ref_allele`, `alt_allele`: Reference and alternate alleles
- `isomorphic_delta`: Total magnitude of functional change
- `is_novel_discovery`: Boolean flag for Novel Discoveries
- `clinvar_significance`: ClinVar clinical significance
- `lead_variant_rsid`: Original GWAS lead variant
- `r2_with_lead`: LD R² with lead variant
- `cage_delta`, `atac_delta`, `splice_delta`: Individual track deltas
- `discovery_notes`: Detailed notes on functional evidence

### Novel Discoveries Report

`isomorph1_novel_discoveries_<trait>_<timestamp>.csv`

A focused report containing only variants flagged as Novel Discoveries.

## Understanding the Output

### Isomorphic Delta

The **Isomorphic Delta** is the sum of absolute changes across all functional tracks:

```
Isomorphic Delta = |CAGE_delta| + |ATAC_delta| + |SPLICE_delta|
```

Higher values indicate stronger predicted functional impact.

### Novel Discovery Criteria

A variant is flagged as a **Novel Discovery** when:
1. It has high functional evidence (Isomorphic Delta ≥ threshold)
2. ClinVar classifies it as:
   - "Uncertain Significance" (VUS)
   - Not in ClinVar
   - "Not Provided"

### Functional Tracks

- **CAGE Delta**: Shift in transcription initiation. Large changes suggest the variant affects promoter activity.
- **ATAC Delta**: Change in chromatin accessibility. Indicates whether the variant opens or closes chromatin.
- **Splice Delta**: Disruption of splice sites. Identifies variants that may cause aberrant splicing.

## API Dependencies

Isomorph-1 uses the following public APIs:

- **GWAS Catalog REST API**: https://www.ebi.ac.uk/gwas/rest/api
- **Ensembl REST API**: https://rest.ensembl.org
- **NCBI E-utilities (ClinVar)**: https://eutils.ncbi.nlm.nih.gov/entrez/eutils
- **AlphaGenome**: Requires `alphagenome` package

### Rate Limits

The tool implements automatic rate limiting and retry logic:
- GWAS Catalog: 0.5s between requests
- Ensembl: 0.1s between requests
- NCBI/ClinVar: 0.34s between requests (3/sec without API key)

For faster ClinVar queries, set the `NCBI_API_KEY` environment variable.

## Architecture

```
src/isomorph1/
├── __init__.py          # Package initialization
├── main.py              # CLI entry point and pipeline orchestration
├── models.py            # Data models (Variant, ScoredVariant, DiscoveryResult)
├── gwas_client.py       # GWAS Catalog API client
├── ensembl_client.py    # Ensembl REST API client for LD expansion
├── alphagenome_scorer.py # AlphaGenome functional scoring
├── clinvar_client.py    # ClinVar cross-reference
└── discovery_report.py  # CSV report generation
```

## Example Output

```
================================================================================
                     ISOMORPH-1 DISCOVERY REPORT SUMMARY
================================================================================

Trait Analyzed: Type 2 Diabetes
Analysis Date: 2024-01-15 14:30:00

--------------------------------------------------------------------------------
VARIANT STATISTICS
--------------------------------------------------------------------------------
Total Variants Analyzed: 1,247
Novel Discoveries: 23 (1.8% of total)

Isomorphic Delta Statistics:
  - Mean: 0.0834
  - Maximum: 0.4521

--------------------------------------------------------------------------------
TOP 10 DISCOVERIES BY ISOMORPHIC DELTA
--------------------------------------------------------------------------------
 1. rs12345678      delta=0.4521 ClinVar=uncertain_significance [NOVEL]
 2. rs87654321      delta=0.3892 ClinVar=unknown                [NOVEL]
 3. rs11111111      delta=0.3654 ClinVar=benign
...
================================================================================
```

## License

MIT License

## Contributing

Contributions are welcome! Please read our contributing guidelines before submitting pull requests.

## Citation

If you use Isomorph-1 in your research, please cite:

```
Isomorph-1: Autonomous Discovery of High-Impact Regulatory Variants
Using AlphaGenome Functional Predictions
```

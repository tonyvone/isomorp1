"""
Discovery Report generator for Isomorph-1.

Generates CSV reports of discovered regulatory variants sorted by
Isomorphic Delta (magnitude of predicted change).
"""

import csv
import logging
from datetime import datetime
from pathlib import Path
from typing import Optional

import pandas as pd

from .models import DiscoveryResult

logger = logging.getLogger(__name__)


class DiscoveryReportGenerator:
    """Generator for Isomorph-1 Discovery Reports."""

    # Column order for the CSV report
    COLUMNS = [
        "rank",
        "rsid",
        "chromosome",
        "position",
        "ref_allele",
        "alt_allele",
        "isomorphic_delta",
        "is_novel_discovery",
        "clinvar_significance",
        "lead_variant_rsid",
        "r2_with_lead",
        "trait",
        "cage_delta",
        "atac_delta",
        "splice_delta",
        "cage_ref",
        "cage_alt",
        "atac_ref",
        "atac_alt",
        "splice_ref",
        "splice_alt",
        "p_value",
        "clinvar_id",
        "clinvar_condition",
        "discovery_notes",
    ]

    def __init__(self, output_dir: Optional[Path] = None):
        """
        Initialize the report generator.

        Args:
            output_dir: Directory for output files. Defaults to current directory.
        """
        self.output_dir = output_dir or Path.cwd()
        self.output_dir = Path(self.output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)

    def generate_report(
        self,
        results: list[DiscoveryResult],
        trait_name: str,
        output_filename: Optional[str] = None,
    ) -> Path:
        """
        Generate a CSV Discovery Report sorted by Isomorphic Delta.

        Args:
            results: List of discovery results.
            trait_name: The trait that was analyzed.
            output_filename: Custom output filename (optional).

        Returns:
            Path to the generated CSV file.
        """
        # Sort by Isomorphic Delta (descending)
        sorted_results = sorted(
            results,
            key=lambda r: r.isomorphic_delta,
            reverse=True,
        )

        # Generate filename if not provided
        if not output_filename:
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            safe_trait = "".join(c if c.isalnum() else "_" for c in trait_name)
            output_filename = f"isomorph1_discovery_{safe_trait}_{timestamp}.csv"

        output_path = self.output_dir / output_filename

        # Convert to list of dicts with rank
        rows = []
        for rank, result in enumerate(sorted_results, start=1):
            row = result.to_dict()
            row["rank"] = rank
            rows.append(row)

        # Create DataFrame and reorder columns
        df = pd.DataFrame(rows)

        # Ensure all columns exist
        for col in self.COLUMNS:
            if col not in df.columns:
                df[col] = ""

        # Select and order columns
        df = df[self.COLUMNS]

        # Write to CSV
        df.to_csv(output_path, index=False)

        logger.info(f"Generated discovery report: {output_path}")
        logger.info(f"Total variants: {len(results)}")

        # Log summary statistics
        novel_discoveries = [r for r in results if r.is_novel_discovery]
        if novel_discoveries:
            logger.info(f"Novel Discoveries: {len(novel_discoveries)}")
            logger.info("Top Novel Discoveries:")
            for r in sorted(
                novel_discoveries,
                key=lambda x: x.isomorphic_delta,
                reverse=True,
            )[:5]:
                logger.info(
                    f"  {r.variant.rsid}: delta={r.isomorphic_delta:.4f}, "
                    f"ClinVar={r.clinvar_significance.value}"
                )

        return output_path

    def generate_summary_report(
        self,
        results: list[DiscoveryResult],
        trait_name: str,
    ) -> str:
        """
        Generate a text summary of the discovery analysis.

        Args:
            results: List of discovery results.
            trait_name: The trait that was analyzed.

        Returns:
            Summary text.
        """
        total = len(results)
        novel = sum(1 for r in results if r.is_novel_discovery)

        # Calculate statistics
        deltas = [r.isomorphic_delta for r in results]
        mean_delta = sum(deltas) / len(deltas) if deltas else 0
        max_delta = max(deltas) if deltas else 0

        # ClinVar breakdown
        clinvar_counts = {}
        for r in results:
            sig = r.clinvar_significance.value
            clinvar_counts[sig] = clinvar_counts.get(sig, 0) + 1

        # Track breakdown for novel discoveries
        novel_results = [r for r in results if r.is_novel_discovery]
        cage_shifts = sum(1 for r in novel_results if abs(r.scores.cage_delta) >= 0.05)
        atac_shifts = sum(1 for r in novel_results if abs(r.scores.atac_delta) >= 0.05)
        splice_shifts = sum(1 for r in novel_results if abs(r.scores.splice_delta) >= 0.05)

        summary = f"""
================================================================================
                     ISOMORPH-1 DISCOVERY REPORT SUMMARY
================================================================================

Trait Analyzed: {trait_name}
Analysis Date: {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}

--------------------------------------------------------------------------------
VARIANT STATISTICS
--------------------------------------------------------------------------------
Total Variants Analyzed: {total}
Novel Discoveries: {novel} ({100*novel/total:.1f}% of total)

Isomorphic Delta Statistics:
  - Mean: {mean_delta:.4f}
  - Maximum: {max_delta:.4f}

--------------------------------------------------------------------------------
CLINVAR SIGNIFICANCE BREAKDOWN
--------------------------------------------------------------------------------
"""
        for sig, count in sorted(clinvar_counts.items(), key=lambda x: -x[1]):
            summary += f"  {sig}: {count} ({100*count/total:.1f}%)\n"

        summary += f"""
--------------------------------------------------------------------------------
NOVEL DISCOVERY FUNCTIONAL EVIDENCE
--------------------------------------------------------------------------------
Variants with CAGE shifts (transcription initiation): {cage_shifts}
Variants with ATAC shifts (chromatin accessibility): {atac_shifts}
Variants with Splice site disruption: {splice_shifts}

--------------------------------------------------------------------------------
TOP 10 DISCOVERIES BY ISOMORPHIC DELTA
--------------------------------------------------------------------------------
"""
        sorted_results = sorted(results, key=lambda r: r.isomorphic_delta, reverse=True)
        for i, r in enumerate(sorted_results[:10], 1):
            novel_flag = " [NOVEL]" if r.is_novel_discovery else ""
            summary += (
                f"{i:2d}. {r.variant.rsid:15s} "
                f"delta={r.isomorphic_delta:.4f} "
                f"ClinVar={r.clinvar_significance.value:20s}{novel_flag}\n"
            )

        summary += """
================================================================================
"""
        return summary

    def generate_novel_discoveries_report(
        self,
        results: list[DiscoveryResult],
        trait_name: str,
        output_filename: Optional[str] = None,
    ) -> Optional[Path]:
        """
        Generate a focused report of only Novel Discoveries.

        Args:
            results: List of discovery results.
            trait_name: The trait that was analyzed.
            output_filename: Custom output filename (optional).

        Returns:
            Path to the generated CSV file, or None if no novel discoveries.
        """
        novel_results = [r for r in results if r.is_novel_discovery]

        if not novel_results:
            logger.info("No Novel Discoveries to report")
            return None

        if not output_filename:
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            safe_trait = "".join(c if c.isalnum() else "_" for c in trait_name)
            output_filename = f"isomorph1_novel_discoveries_{safe_trait}_{timestamp}.csv"

        return self.generate_report(novel_results, trait_name, output_filename)

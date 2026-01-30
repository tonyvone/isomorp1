#!/usr/bin/env python3
"""
Isomorph-1: Autonomous discovery of high-impact regulatory variants.

A CLI tool that performs autonomous discovery of high-impact regulatory variants
using the AlphaGenome API and public genomic datasets.

Usage:
    python -m isomorph1.main "Type 2 Diabetes"
    python -m isomorph1.main "Alzheimer's Disease" --output-dir ./reports
    isomorph1 "Parkinson's Disease" --max-variants 100
"""

import asyncio
import logging
import sys
from pathlib import Path
from typing import Optional

import click
from rich.console import Console
from rich.logging import RichHandler
from rich.progress import Progress, SpinnerColumn, TextColumn, BarColumn, TaskProgressColumn
from rich.panel import Panel
from rich.table import Table

from .gwas_client import GWASCatalogClient
from .ensembl_client import EnsemblLDClient
from .alphagenome_scorer import AlphaGenomeScorer
from .clinvar_client import ClinVarClient
from .discovery_report import DiscoveryReportGenerator
from .models import Variant, ScoredVariant, DiscoveryResult

# Initialize rich console
console = Console()

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format="%(message)s",
    handlers=[RichHandler(console=console, rich_tracebacks=True)],
)
logger = logging.getLogger("isomorph1")


class Isomorph1Pipeline:
    """
    Main pipeline for Isomorph-1 regulatory variant discovery.

    This pipeline:
    1. Ingests lead variants from GWAS Catalog for a trait
    2. Expands to LD variants using Ensembl
    3. Scores variants using AlphaGenome (CAGE, ATAC, SPLICE_SITES)
    4. Cross-references with ClinVar for Novel Discovery identification
    5. Generates a discovery report sorted by Isomorphic Delta
    """

    def __init__(
        self,
        trait_name: str,
        output_dir: Path,
        r2_threshold: float = 0.8,
        delta_threshold: float = 0.1,
        max_lead_variants: Optional[int] = None,
        max_ld_variants_per_lead: Optional[int] = None,
        use_mock_alphagenome: bool = False,
        ncbi_api_key: Optional[str] = None,
    ):
        """
        Initialize the Isomorph-1 pipeline.

        Args:
            trait_name: The trait to analyze (e.g., "Type 2 Diabetes").
            output_dir: Directory for output files.
            r2_threshold: Minimum R² for LD expansion.
            delta_threshold: Minimum Isomorphic Delta for high impact.
            max_lead_variants: Maximum number of lead variants to process.
            max_ld_variants_per_lead: Maximum LD variants per lead variant.
            use_mock_alphagenome: Use mock AlphaGenome predictions.
            ncbi_api_key: NCBI API key for ClinVar queries.
        """
        self.trait_name = trait_name
        self.output_dir = Path(output_dir)
        self.r2_threshold = r2_threshold
        self.delta_threshold = delta_threshold
        self.max_lead_variants = max_lead_variants
        self.max_ld_variants_per_lead = max_ld_variants_per_lead
        self.use_mock_alphagenome = use_mock_alphagenome
        self.ncbi_api_key = ncbi_api_key

        # Will be initialized in run()
        self.gwas_client: Optional[GWASCatalogClient] = None
        self.ensembl_client: Optional[EnsemblLDClient] = None
        self.alphagenome_scorer: Optional[AlphaGenomeScorer] = None
        self.clinvar_client: Optional[ClinVarClient] = None
        self.report_generator: Optional[DiscoveryReportGenerator] = None

    async def run(self) -> tuple[Path, list[DiscoveryResult]]:
        """
        Run the complete Isomorph-1 discovery pipeline.

        Returns:
            Tuple of (report_path, discovery_results).
        """
        console.print(Panel(
            f"[bold blue]Isomorph-1 Discovery Pipeline[/bold blue]\n\n"
            f"Trait: [green]{self.trait_name}[/green]\n"
            f"R² threshold: {self.r2_threshold}\n"
            f"Delta threshold: {self.delta_threshold}",
            title="Starting Analysis",
        ))

        # Initialize clients
        async with GWASCatalogClient() as gwas, \
                   EnsemblLDClient(r2_threshold=self.r2_threshold) as ensembl, \
                   AlphaGenomeScorer(use_mock=self.use_mock_alphagenome) as alphagenome, \
                   ClinVarClient(api_key=self.ncbi_api_key) as clinvar:

            self.gwas_client = gwas
            self.ensembl_client = ensembl
            self.alphagenome_scorer = alphagenome
            self.clinvar_client = clinvar
            self.report_generator = DiscoveryReportGenerator(self.output_dir)

            with Progress(
                SpinnerColumn(),
                TextColumn("[progress.description]{task.description}"),
                BarColumn(),
                TaskProgressColumn(),
                console=console,
            ) as progress:

                # Step 1: Fetch lead variants from GWAS Catalog
                task1 = progress.add_task(
                    "[cyan]Fetching lead variants from GWAS Catalog...",
                    total=None,
                )
                lead_variants = await self._fetch_lead_variants()
                progress.update(task1, completed=True, total=1)

                if not lead_variants:
                    console.print("[yellow]No lead variants found for this trait.[/yellow]")
                    return None, []

                console.print(f"[green]Found {len(lead_variants)} lead variants[/green]")

                # Step 2: Expand to LD variants
                task2 = progress.add_task(
                    "[cyan]Expanding to LD variants...",
                    total=len(lead_variants),
                )
                all_variants = await self._expand_ld_variants(lead_variants, progress, task2)
                console.print(f"[green]Expanded to {len(all_variants)} total variants[/green]")

                # Step 3: Score variants with AlphaGenome
                task3 = progress.add_task(
                    "[cyan]Scoring variants with AlphaGenome...",
                    total=len(all_variants),
                )
                scored_variants = await self._score_variants(all_variants, progress, task3)
                console.print(f"[green]Scored {len(scored_variants)} variants[/green]")

                # Step 4: Cross-reference with ClinVar
                task4 = progress.add_task(
                    "[cyan]Cross-referencing with ClinVar...",
                    total=len(scored_variants),
                )
                discovery_results = await self._annotate_with_clinvar(
                    scored_variants, progress, task4
                )

                # Step 5: Generate report
                task5 = progress.add_task(
                    "[cyan]Generating discovery report...",
                    total=None,
                )
                report_path = self._generate_report(discovery_results)
                progress.update(task5, completed=True, total=1)

            # Display summary
            self._display_summary(discovery_results)

            return report_path, discovery_results

    async def _fetch_lead_variants(self) -> list[Variant]:
        """Fetch lead variants from GWAS Catalog."""
        variants = await self.gwas_client.get_associations_for_trait(self.trait_name)

        if self.max_lead_variants and len(variants) > self.max_lead_variants:
            logger.info(f"Limiting to {self.max_lead_variants} lead variants")
            variants = variants[:self.max_lead_variants]

        return variants

    async def _expand_ld_variants(
        self,
        lead_variants: list[Variant],
        progress: Progress,
        task_id,
    ) -> list[Variant]:
        """Expand lead variants to include LD variants."""
        all_variants = []
        seen_rsids = set()

        for i, lead in enumerate(lead_variants):
            # Add lead variant
            if lead.rsid not in seen_rsids:
                annotated = await self.ensembl_client.annotate_variant(lead)
                all_variants.append(annotated)
                seen_rsids.add(lead.rsid)

            # Get LD variants
            try:
                ld_variants = await self.ensembl_client.get_ld_variants(lead)

                # Limit LD variants per lead if specified
                if self.max_ld_variants_per_lead:
                    ld_variants = ld_variants[:self.max_ld_variants_per_lead]

                for ld_var in ld_variants:
                    if ld_var.rsid not in seen_rsids:
                        all_variants.append(ld_var)
                        seen_rsids.add(ld_var.rsid)

            except Exception as e:
                logger.warning(f"Error expanding {lead.rsid}: {e}")

            progress.update(task_id, advance=1)

        return all_variants

    async def _score_variants(
        self,
        variants: list[Variant],
        progress: Progress,
        task_id,
    ) -> list[ScoredVariant]:
        """Score variants with AlphaGenome."""
        # Create a sequence fetcher function
        async def fetch_sequence(chrom: str, start: int, end: int) -> Optional[str]:
            return await self.ensembl_client.get_sequence(chrom, start, end)

        scored = []

        # Process in batches
        batch_size = 10
        for i in range(0, len(variants), batch_size):
            batch = variants[i:i + batch_size]

            try:
                batch_scored = await self.alphagenome_scorer.score_variants_batch(
                    batch, fetch_sequence
                )
                scored.extend(batch_scored)
            except Exception as e:
                logger.error(f"Error scoring batch: {e}")
                # Add unscored variants
                from .models import AlphaGenomeScores
                for v in batch:
                    scored.append(ScoredVariant(variant=v, scores=AlphaGenomeScores()))

            progress.update(task_id, advance=len(batch))

        return scored

    async def _annotate_with_clinvar(
        self,
        scored_variants: list[ScoredVariant],
        progress: Progress,
        task_id,
    ) -> list[DiscoveryResult]:
        """Annotate scored variants with ClinVar data."""
        results = []

        # Process in smaller batches for ClinVar rate limits
        batch_size = 5
        for i in range(0, len(scored_variants), batch_size):
            batch = scored_variants[i:i + batch_size]

            try:
                batch_results = await self.clinvar_client.annotate_scored_variants(
                    batch, self.delta_threshold
                )
                results.extend(batch_results)
            except Exception as e:
                logger.error(f"Error annotating batch: {e}")
                # Add unannotated results
                from .models import ClinVarSignificance
                for sv in batch:
                    results.append(DiscoveryResult(
                        scored_variant=sv,
                        clinvar_significance=ClinVarSignificance.UNKNOWN,
                    ))

            progress.update(task_id, advance=len(batch))

        return results

    def _generate_report(self, results: list[DiscoveryResult]) -> Path:
        """Generate discovery reports."""
        # Generate main report
        report_path = self.report_generator.generate_report(results, self.trait_name)

        # Generate novel discoveries report
        self.report_generator.generate_novel_discoveries_report(results, self.trait_name)

        # Print summary to console
        summary = self.report_generator.generate_summary_report(results, self.trait_name)
        console.print(summary)

        return report_path

    def _display_summary(self, results: list[DiscoveryResult]):
        """Display a summary table of top discoveries."""
        table = Table(title="Top 10 Discoveries by Isomorphic Delta")

        table.add_column("Rank", style="dim")
        table.add_column("rsID", style="cyan")
        table.add_column("Position")
        table.add_column("Delta", style="magenta")
        table.add_column("ClinVar")
        table.add_column("Novel?", style="green")

        sorted_results = sorted(results, key=lambda r: r.isomorphic_delta, reverse=True)

        for i, r in enumerate(sorted_results[:10], 1):
            novel = "[bold green]YES[/bold green]" if r.is_novel_discovery else "No"
            table.add_row(
                str(i),
                r.variant.rsid,
                f"chr{r.variant.chromosome}:{r.variant.position}",
                f"{r.isomorphic_delta:.4f}",
                r.clinvar_significance.value,
                novel,
            )

        console.print(table)


@click.command()
@click.argument("trait", type=str)
@click.option(
    "--output-dir", "-o",
    type=click.Path(),
    default="./isomorph1_output",
    help="Output directory for reports",
)
@click.option(
    "--r2-threshold",
    type=float,
    default=0.8,
    help="R² threshold for LD expansion (default: 0.8)",
)
@click.option(
    "--delta-threshold",
    type=float,
    default=0.1,
    help="Minimum Isomorphic Delta for high impact (default: 0.1)",
)
@click.option(
    "--max-lead-variants",
    type=int,
    default=None,
    help="Maximum number of lead variants to process",
)
@click.option(
    "--max-ld-variants",
    type=int,
    default=None,
    help="Maximum LD variants per lead variant",
)
@click.option(
    "--mock-alphagenome",
    is_flag=True,
    default=False,
    help="Use mock AlphaGenome predictions (for testing)",
)
@click.option(
    "--ncbi-api-key",
    type=str,
    default=None,
    envvar="NCBI_API_KEY",
    help="NCBI API key for ClinVar queries",
)
@click.option(
    "--verbose", "-v",
    is_flag=True,
    default=False,
    help="Enable verbose logging",
)
def main(
    trait: str,
    output_dir: str,
    r2_threshold: float,
    delta_threshold: float,
    max_lead_variants: Optional[int],
    max_ld_variants: Optional[int],
    mock_alphagenome: bool,
    ncbi_api_key: Optional[str],
    verbose: bool,
):
    """
    Isomorph-1: Autonomous discovery of high-impact regulatory variants.

    Analyzes GWAS variants for a given TRAIT using AlphaGenome functional
    predictions to identify novel regulatory variants.

    Examples:

        isomorph1 "Type 2 Diabetes"

        isomorph1 "Alzheimer's Disease" --output-dir ./reports

        isomorph1 "Parkinson's Disease" --max-lead-variants 50 --mock-alphagenome
    """
    if verbose:
        logging.getLogger("isomorph1").setLevel(logging.DEBUG)

    # Create pipeline
    pipeline = Isomorph1Pipeline(
        trait_name=trait,
        output_dir=Path(output_dir),
        r2_threshold=r2_threshold,
        delta_threshold=delta_threshold,
        max_lead_variants=max_lead_variants,
        max_ld_variants_per_lead=max_ld_variants,
        use_mock_alphagenome=mock_alphagenome,
        ncbi_api_key=ncbi_api_key,
    )

    # Run the pipeline
    try:
        report_path, results = asyncio.run(pipeline.run())

        if report_path:
            console.print(f"\n[bold green]Discovery report saved to:[/bold green] {report_path}")

            novel_count = sum(1 for r in results if r.is_novel_discovery)
            if novel_count > 0:
                console.print(
                    f"[bold yellow]Found {novel_count} potential Novel Discoveries![/bold yellow]"
                )
        else:
            console.print("[yellow]No variants found for analysis.[/yellow]")
            sys.exit(1)

    except KeyboardInterrupt:
        console.print("\n[red]Analysis cancelled by user.[/red]")
        sys.exit(130)
    except Exception as e:
        console.print(f"[red]Error during analysis: {e}[/red]")
        if verbose:
            console.print_exception()
        sys.exit(1)


if __name__ == "__main__":
    main()

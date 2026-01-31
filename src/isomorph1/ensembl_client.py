"""
Ensembl REST API client for Linkage Disequilibrium expansion.

This module uses Ensembl's REST API to find non-coding variants in a 1Mb window
that are in high Linkage Disequilibrium (R² > 0.8) with lead variants.
"""

import asyncio
import logging
from typing import Optional

import httpx

from .models import Variant

logger = logging.getLogger(__name__)

# Ensembl REST API base URL
ENSEMBL_REST_API = "https://rest.ensembl.org"

# Default population for LD calculations (1000 Genomes European)
DEFAULT_POPULATION = "1000GENOMES:phase_3:EUR"

# Window size for LD expansion (1Mb = 1,000,000 bp)
LD_WINDOW_SIZE = 1_000_000


class EnsemblLDClient:
    """Client for Ensembl REST API for LD expansion and variant annotation."""

    def __init__(
        self,
        population: str = DEFAULT_POPULATION,
        r2_threshold: float = 0.8,
        timeout: float = 60.0,
        max_retries: int = 3,
        rate_limit_delay: float = 0.1,
    ):
        """
        Initialize the Ensembl LD client.

        Args:
            population: Population for LD calculations.
            r2_threshold: Minimum R² threshold for LD.
            timeout: Request timeout in seconds.
            max_retries: Maximum number of retries for failed requests.
            rate_limit_delay: Delay between requests to respect rate limits.
        """
        self.population = population
        self.r2_threshold = r2_threshold
        self.timeout = timeout
        self.max_retries = max_retries
        self.rate_limit_delay = rate_limit_delay
        self._client: Optional[httpx.AsyncClient] = None

    async def __aenter__(self):
        self._client = httpx.AsyncClient(
            timeout=httpx.Timeout(self.timeout),
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json",
            },
        )
        return self

    async def __aexit__(self, exc_type, exc_val, exc_tb):
        if self._client:
            await self._client.aclose()

    async def _request_with_retry(
        self, method: str, url: str, json_data: dict = None
    ) -> Optional[dict | list]:
        """Make a request with retry logic."""
        for attempt in range(self.max_retries):
            try:
                if method == "GET":
                    response = await self._client.get(url)
                else:
                    response = await self._client.post(url, json=json_data)

                response.raise_for_status()
                return response.json()
            except httpx.HTTPStatusError as e:
                if e.response.status_code == 429:  # Rate limited
                    wait_time = (attempt + 1) * 2
                    logger.warning(f"Rate limited, waiting {wait_time}s")
                    await asyncio.sleep(wait_time)
                elif e.response.status_code == 400:
                    logger.debug(f"Bad request: {url}")
                    return None
                elif e.response.status_code == 404:
                    logger.debug(f"Not found: {url}")
                    return None
                else:
                    logger.error(f"HTTP error {e.response.status_code}")
                    if attempt == self.max_retries - 1:
                        return None
            except httpx.RequestError as e:
                logger.error(f"Request error: {e}")
                if attempt == self.max_retries - 1:
                    return None
                await asyncio.sleep((attempt + 1) * 2)

        return None

    async def get_variant_info(self, rsid: str) -> Optional[dict]:
        """
        Get detailed variant information from Ensembl.

        Args:
            rsid: The rsID of the variant.

        Returns:
            Variant information dictionary or None.
        """
        url = f"{ENSEMBL_REST_API}/variation/human/{rsid}?content-type=application/json"
        await asyncio.sleep(self.rate_limit_delay)
        return await self._request_with_retry("GET", url)

    async def annotate_variant(self, variant: Variant) -> Variant:
        """
        Annotate a variant with allele information from Ensembl.

        Args:
            variant: The variant to annotate.

        Returns:
            Updated variant with allele information.
        """
        info = await self.get_variant_info(variant.rsid)

        if info and "mappings" in info:
            for mapping in info["mappings"]:
                if mapping.get("seq_region_name") == variant.chromosome:
                    allele_string = mapping.get("allele_string", "")
                    if "/" in allele_string:
                        alleles = allele_string.split("/")
                        if len(alleles) >= 2:
                            variant.ref_allele = alleles[0]
                            variant.alt_allele = alleles[1]
                    break

        return variant

    async def get_ld_variants(
        self,
        lead_variant: Variant,
        window_size: int = LD_WINDOW_SIZE,
    ) -> list[Variant]:
        """
        Get variants in LD with a lead variant within a specified window.

        Args:
            lead_variant: The lead variant to expand.
            window_size: Window size in base pairs (default 1Mb).

        Returns:
            List of variants in high LD with the lead variant.
        """
        await asyncio.sleep(self.rate_limit_delay)

        # Use the LD region endpoint
        url = (
            f"{ENSEMBL_REST_API}/ld/human/{lead_variant.rsid}/{self.population}"
            f"?window_size={window_size}&r2={self.r2_threshold}"
            f"&content-type=application/json"
        )

        logger.info(
            f"Fetching LD variants for {lead_variant.rsid} "
            f"(R² > {self.r2_threshold}, window: {window_size/1e6:.1f}Mb)"
        )

        result = await self._request_with_retry("GET", url)

        if not result or not isinstance(result, list):
            logger.warning(f"No LD data found for {lead_variant.rsid}")
            return []

        ld_variants = []

        for entry in result:
            r2 = entry.get("r2")
            if r2 is None or r2 < self.r2_threshold:
                continue

            # Get the variant that's in LD (not the query variant)
            variation = entry.get("variation2")
            if variation == lead_variant.rsid:
                variation = entry.get("variation1")

            if not variation or variation == lead_variant.rsid:
                continue

            # Get variant details
            variant_info = await self.get_variant_info(variation)
            if not variant_info or "mappings" not in variant_info:
                continue

            for mapping in variant_info["mappings"]:
                chrom = mapping.get("seq_region_name")
                pos = mapping.get("start")
                allele_string = mapping.get("allele_string", "N/N")

                if not chrom or not pos:
                    continue

                alleles = allele_string.split("/")
                ref = alleles[0] if len(alleles) >= 1 else "N"
                alt = alleles[1] if len(alleles) >= 2 else "N"

                ld_variant = Variant(
                    rsid=variation,
                    chromosome=str(chrom),
                    position=int(pos),
                    ref_allele=ref,
                    alt_allele=alt,
                    trait=lead_variant.trait,
                    r2_with_lead=float(r2),
                    lead_variant_rsid=lead_variant.rsid,
                )
                ld_variants.append(ld_variant)
                break

        logger.info(
            f"Found {len(ld_variants)} variants in LD with {lead_variant.rsid}"
        )
        return ld_variants

    async def get_sequence(
        self,
        chromosome: str,
        start: int,
        end: int,
    ) -> Optional[str]:
        """
        Get the genomic sequence for a region.

        Args:
            chromosome: Chromosome name.
            start: Start position (1-based).
            end: End position (1-based).

        Returns:
            DNA sequence string or None.
        """
        await asyncio.sleep(self.rate_limit_delay)

        # Ensembl has a limit on sequence length, so we may need to chunk
        max_length = 10_000_000  # 10Mb max
        if end - start > max_length:
            logger.warning(f"Sequence request too large, truncating to {max_length}bp")
            end = start + max_length

        url = (
            f"{ENSEMBL_REST_API}/sequence/region/human/"
            f"{chromosome}:{start}..{end}?content-type=application/json"
        )

        result = await self._request_with_retry("GET", url)

        if result and "seq" in result:
            return result["seq"]

        return None

    async def expand_lead_variants(
        self,
        lead_variants: list[Variant],
        max_concurrent: int = 5,
    ) -> list[Variant]:
        """
        Expand a list of lead variants to include all LD variants.

        Args:
            lead_variants: List of lead variants.
            max_concurrent: Maximum concurrent requests.

        Returns:
            Combined list of lead variants and their LD partners.
        """
        all_variants = []
        seen_rsids = set()

        # Add lead variants first
        for lv in lead_variants:
            if lv.rsid not in seen_rsids:
                annotated = await self.annotate_variant(lv)
                all_variants.append(annotated)
                seen_rsids.add(lv.rsid)

        # Process lead variants with semaphore for rate limiting
        semaphore = asyncio.Semaphore(max_concurrent)

        async def process_lead_variant(lv: Variant) -> list[Variant]:
            async with semaphore:
                return await self.get_ld_variants(lv)

        # Gather LD variants for all lead variants
        tasks = [process_lead_variant(lv) for lv in lead_variants]
        results = await asyncio.gather(*tasks, return_exceptions=True)

        for result in results:
            if isinstance(result, Exception):
                logger.error(f"Error in LD expansion: {result}")
                continue

            for ld_var in result:
                if ld_var.rsid not in seen_rsids:
                    all_variants.append(ld_var)
                    seen_rsids.add(ld_var.rsid)

        logger.info(
            f"Expanded {len(lead_variants)} lead variants to {len(all_variants)} total variants"
        )
        return all_variants

    async def filter_non_coding(self, variants: list[Variant]) -> list[Variant]:
        """
        Filter variants to keep only non-coding variants.

        Args:
            variants: List of variants to filter.

        Returns:
            List of non-coding variants.
        """
        non_coding = []
        coding_consequences = {
            "missense_variant",
            "synonymous_variant",
            "stop_gained",
            "stop_lost",
            "frameshift_variant",
            "inframe_insertion",
            "inframe_deletion",
            "start_lost",
            "protein_altering_variant",
        }

        for variant in variants:
            info = await self.get_variant_info(variant.rsid)
            if not info:
                # If we can't get info, include it
                non_coding.append(variant)
                continue

            consequences = info.get("most_severe_consequence", "")
            if consequences not in coding_consequences:
                non_coding.append(variant)

        logger.info(
            f"Filtered to {len(non_coding)} non-coding variants "
            f"from {len(variants)} total"
        )
        return non_coding

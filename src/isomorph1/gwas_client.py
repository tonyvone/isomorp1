"""
GWAS Catalog REST API client for variant ingestion.

This module connects to the GWAS Catalog REST API to pull lead variants (SNPs)
for a user-specified trait.
"""

import asyncio
import logging
from typing import Optional
from urllib.parse import quote

import httpx

from .models import Variant

logger = logging.getLogger(__name__)

# GWAS Catalog REST API base URL
GWAS_CATALOG_API = "https://www.ebi.ac.uk/gwas/rest/api"


class GWASCatalogClient:
    """Client for the GWAS Catalog REST API."""

    def __init__(
        self,
        timeout: float = 60.0,
        max_retries: int = 3,
        rate_limit_delay: float = 0.5,
    ):
        """
        Initialize the GWAS Catalog client.

        Args:
            timeout: Request timeout in seconds.
            max_retries: Maximum number of retries for failed requests.
            rate_limit_delay: Delay between requests to respect rate limits.
        """
        self.timeout = timeout
        self.max_retries = max_retries
        self.rate_limit_delay = rate_limit_delay
        self._client: Optional[httpx.AsyncClient] = None

    async def __aenter__(self):
        self._client = httpx.AsyncClient(
            timeout=httpx.Timeout(self.timeout),
            headers={"Accept": "application/json"},
        )
        return self

    async def __aexit__(self, exc_type, exc_val, exc_tb):
        if self._client:
            await self._client.aclose()

    async def _request_with_retry(self, url: str) -> Optional[dict]:
        """Make a request with retry logic."""
        for attempt in range(self.max_retries):
            try:
                response = await self._client.get(url)
                response.raise_for_status()
                return response.json()
            except httpx.HTTPStatusError as e:
                if e.response.status_code == 429:  # Rate limited
                    wait_time = (attempt + 1) * 2
                    logger.warning(f"Rate limited, waiting {wait_time}s before retry")
                    await asyncio.sleep(wait_time)
                elif e.response.status_code == 404:
                    logger.debug(f"Resource not found: {url}")
                    return None
                else:
                    logger.error(f"HTTP error {e.response.status_code}: {url}")
                    if attempt == self.max_retries - 1:
                        raise
            except httpx.RequestError as e:
                logger.error(f"Request error: {e}")
                if attempt == self.max_retries - 1:
                    raise
                await asyncio.sleep((attempt + 1) * 2)

        return None

    async def search_trait(self, trait_name: str) -> list[dict]:
        """
        Search for traits matching the given name.

        Args:
            trait_name: The trait to search for (e.g., "Type 2 Diabetes").

        Returns:
            List of matching trait entries.
        """
        encoded_trait = quote(trait_name)
        url = f"{GWAS_CATALOG_API}/efoTraits/search/findByEfoTrait?efoTrait={encoded_trait}"

        logger.info(f"Searching for trait: {trait_name}")
        result = await self._request_with_retry(url)

        if not result:
            # Try alternative search endpoint
            url = f"{GWAS_CATALOG_API}/efoTraits/search?query={encoded_trait}"
            result = await self._request_with_retry(url)

        if result and "_embedded" in result:
            traits = result["_embedded"].get("efoTraits", [])
            logger.info(f"Found {len(traits)} matching traits")
            return traits

        return []

    async def get_associations_for_trait(
        self, trait_name: str, p_value_threshold: float = 5e-8
    ) -> list[Variant]:
        """
        Get GWAS associations (lead variants) for a trait.

        Args:
            trait_name: The trait to search for.
            p_value_threshold: P-value threshold for significance.

        Returns:
            List of lead variants associated with the trait.
        """
        encoded_trait = quote(trait_name)
        variants = []

        # Search for associations with the trait
        url = f"{GWAS_CATALOG_API}/associations/search/findByEfoTrait?efoTrait={encoded_trait}&size=500"

        logger.info(f"Fetching associations for trait: {trait_name}")
        result = await self._request_with_retry(url)

        if not result or "_embedded" not in result:
            # Try broader search via studies
            logger.info("Trying alternative search via studies...")
            variants = await self._search_via_studies(trait_name)
            return variants

        associations = result["_embedded"].get("associations", [])
        logger.info(f"Found {len(associations)} associations")

        for assoc in associations:
            await asyncio.sleep(self.rate_limit_delay)

            # Extract p-value
            p_value = None
            if "pvalue" in assoc:
                try:
                    p_value = float(assoc["pvalue"])
                    if p_value > p_value_threshold:
                        continue
                except (ValueError, TypeError):
                    pass

            # Get SNPs from the association
            snps = assoc.get("snps", [])
            for snp in snps:
                rsid = snp.get("rsId")
                if not rsid:
                    continue

                # Get genomic context
                locations = snp.get("locations", [])
                for loc in locations:
                    chrom = loc.get("chromosomeName")
                    pos = loc.get("chromosomePosition")

                    if chrom and pos:
                        # Get alleles from risk allele if available
                        risk_alleles = assoc.get("riskAlleles", [])
                        ref_allele = "N"
                        alt_allele = "N"

                        if risk_alleles:
                            risk_allele_name = risk_alleles[0].get("riskAlleleName", "")
                            if "-" in risk_allele_name:
                                parts = risk_allele_name.split("-")
                                if len(parts) >= 2:
                                    alt_allele = parts[-1]

                        variant = Variant(
                            rsid=rsid,
                            chromosome=str(chrom),
                            position=int(pos),
                            ref_allele=ref_allele,
                            alt_allele=alt_allele,
                            trait=trait_name,
                            p_value=p_value,
                        )
                        variants.append(variant)
                        break

        # Deduplicate by rsid
        seen_rsids = set()
        unique_variants = []
        for v in variants:
            if v.rsid not in seen_rsids:
                seen_rsids.add(v.rsid)
                unique_variants.append(v)

        logger.info(f"Retrieved {len(unique_variants)} unique lead variants")
        return unique_variants

    async def _search_via_studies(self, trait_name: str) -> list[Variant]:
        """Alternative search via studies endpoint."""
        encoded_trait = quote(trait_name)
        variants = []

        # Search studies
        url = f"{GWAS_CATALOG_API}/studies/search?query={encoded_trait}&size=100"
        result = await self._request_with_retry(url)

        if not result or "_embedded" not in result:
            return variants

        studies = result["_embedded"].get("studies", [])
        logger.info(f"Found {len(studies)} studies for trait")

        for study in studies[:20]:  # Limit to first 20 studies
            study_id = study.get("accessionId")
            if not study_id:
                continue

            await asyncio.sleep(self.rate_limit_delay)

            # Get associations for this study
            assoc_url = f"{GWAS_CATALOG_API}/studies/{study_id}/associations"
            assoc_result = await self._request_with_retry(assoc_url)

            if assoc_result and "_embedded" in assoc_result:
                associations = assoc_result["_embedded"].get("associations", [])

                for assoc in associations:
                    snps = assoc.get("snps", [])
                    for snp in snps:
                        rsid = snp.get("rsId")
                        if not rsid:
                            continue

                        locations = snp.get("locations", [])
                        for loc in locations:
                            chrom = loc.get("chromosomeName")
                            pos = loc.get("chromosomePosition")

                            if chrom and pos:
                                variant = Variant(
                                    rsid=rsid,
                                    chromosome=str(chrom),
                                    position=int(pos),
                                    ref_allele="N",
                                    alt_allele="N",
                                    trait=trait_name,
                                )
                                variants.append(variant)
                                break

        # Deduplicate
        seen_rsids = set()
        unique_variants = []
        for v in variants:
            if v.rsid not in seen_rsids:
                seen_rsids.add(v.rsid)
                unique_variants.append(v)

        return unique_variants

    async def get_variant_details(self, rsid: str) -> Optional[Variant]:
        """
        Get detailed information for a specific variant.

        Args:
            rsid: The rsID of the variant.

        Returns:
            Variant object with details, or None if not found.
        """
        url = f"{GWAS_CATALOG_API}/singleNucleotidePolymorphisms/{rsid}"
        result = await self._request_with_retry(url)

        if not result:
            return None

        locations = result.get("locations", [])
        if not locations:
            return None

        loc = locations[0]
        chrom = loc.get("chromosomeName")
        pos = loc.get("chromosomePosition")

        if not chrom or not pos:
            return None

        # Get functional class for allele info
        functional_class = result.get("functionalClass", "")

        return Variant(
            rsid=rsid,
            chromosome=str(chrom),
            position=int(pos),
            ref_allele="N",  # Will be filled by Ensembl
            alt_allele="N",  # Will be filled by Ensembl
        )

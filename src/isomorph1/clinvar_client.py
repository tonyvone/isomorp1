"""
ClinVar client for cross-referencing variants.

This module queries ClinVar to get clinical significance annotations
and identify potential Novel Discoveries (VUS with high functional scores).
"""

import asyncio
import logging
from typing import Optional
import xml.etree.ElementTree as ET

import httpx

from .models import (
    Variant,
    ScoredVariant,
    DiscoveryResult,
    ClinVarSignificance,
)

logger = logging.getLogger(__name__)

# NCBI E-utilities base URL
NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# High impact threshold for novel discovery flagging
HIGH_IMPACT_THRESHOLD = 0.15


class ClinVarClient:
    """Client for ClinVar database queries."""

    def __init__(
        self,
        api_key: Optional[str] = None,
        timeout: float = 30.0,
        max_retries: int = 3,
        rate_limit_delay: float = 0.34,  # NCBI allows ~3 requests/sec without key
    ):
        """
        Initialize the ClinVar client.

        Args:
            api_key: NCBI API key for higher rate limits.
            timeout: Request timeout in seconds.
            max_retries: Maximum number of retries.
            rate_limit_delay: Delay between requests.
        """
        self.api_key = api_key
        self.timeout = timeout
        self.max_retries = max_retries
        self.rate_limit_delay = rate_limit_delay
        self._client: Optional[httpx.AsyncClient] = None

    async def __aenter__(self):
        self._client = httpx.AsyncClient(
            timeout=httpx.Timeout(self.timeout),
        )
        return self

    async def __aexit__(self, exc_type, exc_val, exc_tb):
        if self._client:
            await self._client.aclose()

    def _add_api_key(self, params: dict) -> dict:
        """Add API key to request parameters if available."""
        if self.api_key:
            params["api_key"] = self.api_key
        return params

    async def _request_with_retry(self, url: str, params: dict) -> Optional[str]:
        """Make a request with retry logic."""
        params = self._add_api_key(params)

        for attempt in range(self.max_retries):
            try:
                await asyncio.sleep(self.rate_limit_delay)
                response = await self._client.get(url, params=params)
                response.raise_for_status()
                return response.text
            except httpx.HTTPStatusError as e:
                if e.response.status_code == 429:
                    wait_time = (attempt + 1) * 3
                    logger.warning(f"Rate limited, waiting {wait_time}s")
                    await asyncio.sleep(wait_time)
                elif e.response.status_code == 404:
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

    def _parse_significance(self, sig_string: str) -> ClinVarSignificance:
        """Parse ClinVar significance string to enum."""
        sig_lower = sig_string.lower()

        if "pathogenic" in sig_lower and "likely" in sig_lower:
            return ClinVarSignificance.LIKELY_PATHOGENIC
        elif "pathogenic" in sig_lower:
            return ClinVarSignificance.PATHOGENIC
        elif "benign" in sig_lower and "likely" in sig_lower:
            return ClinVarSignificance.LIKELY_BENIGN
        elif "benign" in sig_lower:
            return ClinVarSignificance.BENIGN
        elif "uncertain" in sig_lower or "unknown significance" in sig_lower:
            return ClinVarSignificance.UNCERTAIN
        elif "conflicting" in sig_lower:
            return ClinVarSignificance.CONFLICTING
        elif "not provided" in sig_lower:
            return ClinVarSignificance.NOT_PROVIDED
        else:
            return ClinVarSignificance.UNKNOWN

    async def search_by_rsid(self, rsid: str) -> Optional[dict]:
        """
        Search ClinVar by rsID.

        Args:
            rsid: The variant rsID.

        Returns:
            Dictionary with ClinVar annotation or None.
        """
        # Remove 'rs' prefix if present
        rsid_clean = rsid.replace("rs", "")

        # Search ClinVar
        search_url = f"{NCBI_EUTILS_BASE}/esearch.fcgi"
        search_params = {
            "db": "clinvar",
            "term": f"rs{rsid_clean}[Variant ID]",
            "retmode": "json",
        }

        search_result = await self._request_with_retry(search_url, search_params)
        if not search_result:
            return None

        try:
            import json
            search_data = json.loads(search_result)
            id_list = search_data.get("esearchresult", {}).get("idlist", [])

            if not id_list:
                return None

            # Fetch summary for the first result
            summary_url = f"{NCBI_EUTILS_BASE}/esummary.fcgi"
            summary_params = {
                "db": "clinvar",
                "id": id_list[0],
                "retmode": "json",
            }

            summary_result = await self._request_with_retry(summary_url, summary_params)
            if not summary_result:
                return None

            summary_data = json.loads(summary_result)
            result = summary_data.get("result", {})

            if id_list[0] in result:
                doc = result[id_list[0]]
                return {
                    "clinvar_id": doc.get("uid"),
                    "significance": doc.get("clinical_significance", {}).get("description", ""),
                    "condition": doc.get("trait_set", [{}])[0].get("trait_name", "") if doc.get("trait_set") else "",
                    "review_status": doc.get("clinical_significance", {}).get("review_status", ""),
                }

        except Exception as e:
            logger.error(f"Error parsing ClinVar response: {e}")

        return None

    async def search_by_position(
        self,
        chromosome: str,
        position: int,
        ref: str,
        alt: str,
    ) -> Optional[dict]:
        """
        Search ClinVar by genomic position.

        Args:
            chromosome: Chromosome name.
            position: Genomic position.
            ref: Reference allele.
            alt: Alternate allele.

        Returns:
            Dictionary with ClinVar annotation or None.
        """
        # Format: chr:pos:ref:alt
        chrom_clean = chromosome.replace("chr", "")

        search_url = f"{NCBI_EUTILS_BASE}/esearch.fcgi"
        search_params = {
            "db": "clinvar",
            "term": f"{chrom_clean}[Chromosome] AND {position}[Base Position]",
            "retmode": "json",
        }

        search_result = await self._request_with_retry(search_url, search_params)
        if not search_result:
            return None

        try:
            import json
            search_data = json.loads(search_result)
            id_list = search_data.get("esearchresult", {}).get("idlist", [])

            if not id_list:
                return None

            # Check each result for matching alleles
            for clinvar_id in id_list[:5]:  # Check first 5
                summary_url = f"{NCBI_EUTILS_BASE}/esummary.fcgi"
                summary_params = {
                    "db": "clinvar",
                    "id": clinvar_id,
                    "retmode": "json",
                }

                summary_result = await self._request_with_retry(summary_url, summary_params)
                if not summary_result:
                    continue

                summary_data = json.loads(summary_result)
                result = summary_data.get("result", {})

                if clinvar_id in result:
                    doc = result[clinvar_id]
                    # Return first match
                    return {
                        "clinvar_id": doc.get("uid"),
                        "significance": doc.get("clinical_significance", {}).get("description", ""),
                        "condition": doc.get("trait_set", [{}])[0].get("trait_name", "") if doc.get("trait_set") else "",
                        "review_status": doc.get("clinical_significance", {}).get("review_status", ""),
                    }

        except Exception as e:
            logger.error(f"Error parsing ClinVar position search: {e}")

        return None

    async def annotate_variant(self, variant: Variant) -> tuple[ClinVarSignificance, Optional[str], Optional[str]]:
        """
        Get ClinVar annotation for a variant.

        Args:
            variant: The variant to annotate.

        Returns:
            Tuple of (significance, clinvar_id, condition).
        """
        # Try rsID search first
        result = await self.search_by_rsid(variant.rsid)

        # If no result, try position search
        if not result and variant.ref_allele != "N" and variant.alt_allele != "N":
            result = await self.search_by_position(
                variant.chromosome,
                variant.position,
                variant.ref_allele,
                variant.alt_allele,
            )

        if result:
            significance = self._parse_significance(result.get("significance", ""))
            return (
                significance,
                result.get("clinvar_id"),
                result.get("condition"),
            )

        return ClinVarSignificance.UNKNOWN, None, None

    async def annotate_scored_variants(
        self,
        scored_variants: list[ScoredVariant],
        high_impact_threshold: float = HIGH_IMPACT_THRESHOLD,
    ) -> list[DiscoveryResult]:
        """
        Annotate scored variants with ClinVar data and identify Novel Discoveries.

        A "Novel Discovery" is a variant that:
        1. Has "Unknown Significance" (VUS) in ClinVar OR is not in ClinVar
        2. Has a high functional score from AlphaGenome

        Args:
            scored_variants: List of scored variants.
            high_impact_threshold: Threshold for high-impact classification.

        Returns:
            List of DiscoveryResults with ClinVar annotations.
        """
        results = []

        for scored in scored_variants:
            # Get ClinVar annotation
            significance, clinvar_id, condition = await self.annotate_variant(
                scored.variant
            )

            # Determine if this is a Novel Discovery
            is_novel = False
            notes = []

            is_high_impact = scored.isomorphic_delta >= high_impact_threshold

            if is_high_impact:
                notes.append(f"High AlphaGenome delta: {scored.isomorphic_delta:.4f}")

                # Check for CAGE shift
                if abs(scored.scores.cage_delta) >= 0.05:
                    notes.append(f"CAGE shift: {scored.scores.cage_delta:+.4f}")

                # Check for ATAC shift (chromatin accessibility)
                if abs(scored.scores.atac_delta) >= 0.05:
                    notes.append(f"ATAC shift: {scored.scores.atac_delta:+.4f}")

                # Check for splice site disruption
                if abs(scored.scores.splice_delta) >= 0.05:
                    notes.append(f"Splice disruption: {scored.scores.splice_delta:+.4f}")

                # Novel Discovery criteria
                if significance in (
                    ClinVarSignificance.UNCERTAIN,
                    ClinVarSignificance.UNKNOWN,
                    ClinVarSignificance.NOT_PROVIDED,
                ):
                    is_novel = True
                    if significance == ClinVarSignificance.UNCERTAIN:
                        notes.append("ClinVar VUS with high functional evidence")
                    else:
                        notes.append("Novel functional hit not in ClinVar")

            result = DiscoveryResult(
                scored_variant=scored,
                clinvar_significance=significance,
                clinvar_id=clinvar_id,
                clinvar_condition=condition,
                is_novel_discovery=is_novel,
                discovery_notes=" | ".join(notes),
            )
            results.append(result)

        # Log summary
        novel_count = sum(1 for r in results if r.is_novel_discovery)
        logger.info(
            f"Annotated {len(results)} variants, "
            f"identified {novel_count} potential Novel Discoveries"
        )

        return results

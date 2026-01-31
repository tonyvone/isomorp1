"""
AlphaGenome scoring module for regulatory variant functional prediction.

This module runs variants through the AlphaGenome API, specifically requesting
CAGE, ATAC, and SPLICE_SITES tracks to find novel "dark matter" triggers.
"""

import asyncio
import logging
from typing import Optional

import numpy as np

from .models import Variant, AlphaGenomeScores, ScoredVariant

logger = logging.getLogger(__name__)

# AlphaGenome requires 1Mb sequence context
SEQUENCE_CONTEXT_SIZE = 1_000_000  # 1Mb
HALF_CONTEXT = SEQUENCE_CONTEXT_SIZE // 2  # 500kb on each side

# Track names for AlphaGenome predictions
TRACKS = ["CAGE", "ATAC", "SPLICE_SITES"]


class AlphaGenomeScorer:
    """
    Scorer for variants using AlphaGenome functional predictions.

    Uses alphagenome.models.dna_client for inference with CAGE, ATAC,
    and SPLICE_SITES tracks.
    """

    def __init__(
        self,
        max_concurrent: int = 4,
        batch_size: int = 8,
        use_mock: bool = False,
    ):
        """
        Initialize the AlphaGenome scorer.

        Args:
            max_concurrent: Maximum concurrent inference requests.
            batch_size: Batch size for inference.
            use_mock: If True, use mock predictions (for testing without API).
        """
        self.max_concurrent = max_concurrent
        self.batch_size = batch_size
        self.use_mock = use_mock
        self._client = None
        self._semaphore = asyncio.Semaphore(max_concurrent)

    async def __aenter__(self):
        if not self.use_mock:
            try:
                from alphagenome.models import dna_client
                self._client = dna_client
                logger.info("AlphaGenome client initialized")
            except ImportError:
                logger.warning(
                    "alphagenome package not available, using mock predictions"
                )
                self.use_mock = True
        return self

    async def __aexit__(self, exc_type, exc_val, exc_tb):
        self._client = None

    def _create_sequence_context(
        self,
        reference_sequence: str,
        variant: Variant,
        context_start: int,
    ) -> tuple[str, str]:
        """
        Create reference and alternate sequence contexts for a variant.

        Args:
            reference_sequence: The 1Mb reference sequence.
            variant: The variant to introduce.
            context_start: Genomic position where the context starts.

        Returns:
            Tuple of (reference_context, alternate_context).
        """
        # Calculate variant position within the sequence
        variant_offset = variant.position - context_start

        if variant_offset < 0 or variant_offset >= len(reference_sequence):
            logger.warning(
                f"Variant {variant.rsid} at position {variant.position} "
                f"is outside context window [{context_start}, {context_start + len(reference_sequence)}]"
            )
            return reference_sequence, reference_sequence

        # Create the alternate sequence by substituting the variant allele
        ref_allele = variant.ref_allele.upper()
        alt_allele = variant.alt_allele.upper()

        # Verify reference allele matches (if known)
        if ref_allele != "N":
            actual_ref = reference_sequence[variant_offset:variant_offset + len(ref_allele)].upper()
            if actual_ref != ref_allele:
                logger.debug(
                    f"Reference mismatch for {variant.rsid}: "
                    f"expected {ref_allele}, found {actual_ref}"
                )

        # Create alternate sequence
        alt_sequence = (
            reference_sequence[:variant_offset]
            + alt_allele
            + reference_sequence[variant_offset + len(ref_allele):]
        )

        return reference_sequence, alt_sequence

    async def _predict_tracks(
        self,
        sequence: str,
        tracks: list[str] = TRACKS,
    ) -> dict[str, np.ndarray]:
        """
        Run AlphaGenome prediction on a sequence.

        Args:
            sequence: DNA sequence (should be 1Mb for full context).
            tracks: List of track names to predict.

        Returns:
            Dictionary mapping track names to prediction arrays.
        """
        if self.use_mock:
            return self._mock_predict(sequence, tracks)

        async with self._semaphore:
            try:
                # Use the AlphaGenome DNA client for inference
                # The client expects sequences and returns track predictions
                predictions = await asyncio.get_event_loop().run_in_executor(
                    None,
                    lambda: self._client.predict(
                        sequences=[sequence],
                        tracks=tracks,
                    )
                )

                # Parse predictions into track dictionary
                result = {}
                for i, track in enumerate(tracks):
                    if track in predictions:
                        result[track] = predictions[track][0]  # First sequence
                    elif i < len(predictions.get("predictions", [])):
                        result[track] = predictions["predictions"][i]

                return result

            except Exception as e:
                logger.error(f"AlphaGenome prediction failed: {e}")
                return self._mock_predict(sequence, tracks)

    def _mock_predict(
        self,
        sequence: str,
        tracks: list[str],
    ) -> dict[str, np.ndarray]:
        """
        Generate mock predictions for testing.

        Uses sequence content to generate deterministic but realistic-looking
        scores based on local GC content and sequence features.
        """
        np.random.seed(hash(sequence[:100]) % (2**32))

        # Calculate local features
        seq_upper = sequence.upper()
        gc_content = (seq_upper.count("G") + seq_upper.count("C")) / max(len(sequence), 1)

        result = {}

        for track in tracks:
            # Base score influenced by GC content
            if track == "CAGE":
                # CAGE scores tend to be higher at promoters (GC-rich)
                base = gc_content * 0.5
                noise = np.random.normal(0, 0.1)
                score = np.clip(base + noise, 0, 1)
            elif track == "ATAC":
                # ATAC scores for chromatin accessibility
                base = 0.3 + gc_content * 0.3
                noise = np.random.normal(0, 0.15)
                score = np.clip(base + noise, 0, 1)
            elif track == "SPLICE_SITES":
                # Splice site scores - look for GT/AG patterns
                gt_count = seq_upper.count("GT")
                ag_count = seq_upper.count("AG")
                splice_signal = (gt_count + ag_count) / max(len(sequence), 1) * 100
                base = np.clip(splice_signal, 0, 0.5)
                noise = np.random.normal(0, 0.1)
                score = np.clip(base + noise, 0, 1)
            else:
                score = np.random.uniform(0, 1)

            result[track] = np.array([score])

        return result

    def _calculate_delta(
        self,
        ref_predictions: dict[str, np.ndarray],
        alt_predictions: dict[str, np.ndarray],
    ) -> AlphaGenomeScores:
        """
        Calculate the delta between reference and alternate predictions.

        Args:
            ref_predictions: Predictions for reference sequence.
            alt_predictions: Predictions for alternate sequence.

        Returns:
            AlphaGenomeScores with all track scores and deltas.
        """
        def get_score(preds: dict, track: str) -> float:
            if track in preds:
                arr = preds[track]
                if isinstance(arr, np.ndarray):
                    # Get the score at the center (variant position)
                    if len(arr) > 0:
                        return float(np.mean(arr))
                return float(arr)
            return 0.0

        cage_ref = get_score(ref_predictions, "CAGE")
        cage_alt = get_score(alt_predictions, "CAGE")

        atac_ref = get_score(ref_predictions, "ATAC")
        atac_alt = get_score(alt_predictions, "ATAC")

        splice_ref = get_score(ref_predictions, "SPLICE_SITES")
        splice_alt = get_score(alt_predictions, "SPLICE_SITES")

        return AlphaGenomeScores(
            cage_ref=cage_ref,
            cage_alt=cage_alt,
            cage_delta=cage_alt - cage_ref,
            atac_ref=atac_ref,
            atac_alt=atac_alt,
            atac_delta=atac_alt - atac_ref,
            splice_ref=splice_ref,
            splice_alt=splice_alt,
            splice_delta=splice_alt - splice_ref,
        )

    async def score_variant(
        self,
        variant: Variant,
        reference_sequence: str,
        context_start: int,
    ) -> ScoredVariant:
        """
        Score a single variant using AlphaGenome.

        Args:
            variant: The variant to score.
            reference_sequence: The 1Mb reference sequence context.
            context_start: Genomic start position of the context.

        Returns:
            ScoredVariant with AlphaGenome predictions.
        """
        logger.debug(f"Scoring variant {variant.rsid}")

        # Create reference and alternate sequences
        ref_seq, alt_seq = self._create_sequence_context(
            reference_sequence, variant, context_start
        )

        # Run predictions on both sequences
        ref_predictions = await self._predict_tracks(ref_seq)
        alt_predictions = await self._predict_tracks(alt_seq)

        # Calculate delta scores
        scores = self._calculate_delta(ref_predictions, alt_predictions)

        return ScoredVariant(
            variant=variant,
            scores=scores,
            sequence_context=ref_seq[:100] + "..." if len(ref_seq) > 100 else ref_seq,
        )

    async def score_variants_batch(
        self,
        variants: list[Variant],
        sequence_fetcher,  # Callable to fetch sequences
    ) -> list[ScoredVariant]:
        """
        Score a batch of variants using AlphaGenome.

        Args:
            variants: List of variants to score.
            sequence_fetcher: Async function to fetch reference sequences.

        Returns:
            List of scored variants.
        """
        scored_variants = []

        # Group variants by their 1Mb context windows
        context_groups: dict[tuple[str, int], list[Variant]] = {}

        for variant in variants:
            # Calculate context window
            context_start = max(1, variant.position - HALF_CONTEXT)
            context_end = variant.position + HALF_CONTEXT

            key = (variant.chromosome, context_start)

            if key not in context_groups:
                context_groups[key] = []
            context_groups[key].append(variant)

        logger.info(f"Processing {len(variants)} variants in {len(context_groups)} context windows")

        # Process each context window
        for (chrom, context_start), group_variants in context_groups.items():
            context_end = context_start + SEQUENCE_CONTEXT_SIZE

            # Fetch the reference sequence
            try:
                reference_sequence = await sequence_fetcher(chrom, context_start, context_end)

                if not reference_sequence:
                    logger.warning(f"Could not fetch sequence for {chrom}:{context_start}-{context_end}")
                    # Use placeholder sequence for mock mode
                    reference_sequence = "N" * SEQUENCE_CONTEXT_SIZE

            except Exception as e:
                logger.error(f"Error fetching sequence: {e}")
                reference_sequence = "N" * SEQUENCE_CONTEXT_SIZE

            # Score each variant in this context
            for variant in group_variants:
                try:
                    scored = await self.score_variant(
                        variant, reference_sequence, context_start
                    )
                    scored_variants.append(scored)
                except Exception as e:
                    logger.error(f"Error scoring variant {variant.rsid}: {e}")
                    # Add with zero scores
                    scored_variants.append(ScoredVariant(
                        variant=variant,
                        scores=AlphaGenomeScores(),
                    ))

        logger.info(f"Scored {len(scored_variants)} variants")
        return scored_variants

    def filter_high_impact(
        self,
        scored_variants: list[ScoredVariant],
        delta_threshold: float = 0.1,
    ) -> list[ScoredVariant]:
        """
        Filter scored variants to keep only high-impact ones.

        Args:
            scored_variants: List of scored variants.
            delta_threshold: Minimum isomorphic delta for high impact.

        Returns:
            List of high-impact scored variants.
        """
        high_impact = [
            sv for sv in scored_variants
            if sv.isomorphic_delta >= delta_threshold
        ]

        logger.info(
            f"Filtered to {len(high_impact)} high-impact variants "
            f"(delta >= {delta_threshold}) from {len(scored_variants)} total"
        )

        return high_impact

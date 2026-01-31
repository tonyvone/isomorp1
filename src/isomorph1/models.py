"""
Data models for Isomorph-1 variant discovery.
"""

from dataclasses import dataclass, field
from typing import Optional
from enum import Enum


class ClinVarSignificance(Enum):
    """ClinVar clinical significance classifications."""
    BENIGN = "benign"
    LIKELY_BENIGN = "likely_benign"
    UNCERTAIN = "uncertain_significance"  # VUS
    LIKELY_PATHOGENIC = "likely_pathogenic"
    PATHOGENIC = "pathogenic"
    NOT_PROVIDED = "not_provided"
    CONFLICTING = "conflicting"
    UNKNOWN = "unknown"


@dataclass
class Variant:
    """Represents a genomic variant."""
    rsid: str
    chromosome: str
    position: int
    ref_allele: str
    alt_allele: str
    trait: Optional[str] = None
    p_value: Optional[float] = None
    r2_with_lead: Optional[float] = None
    lead_variant_rsid: Optional[str] = None

    @property
    def variant_id(self) -> str:
        """Generate a unique variant identifier."""
        return f"{self.chromosome}:{self.position}:{self.ref_allele}>{self.alt_allele}"

    def __hash__(self):
        return hash((self.chromosome, self.position, self.ref_allele, self.alt_allele))

    def __eq__(self, other):
        if not isinstance(other, Variant):
            return False
        return (self.chromosome == other.chromosome and
                self.position == other.position and
                self.ref_allele == other.ref_allele and
                self.alt_allele == other.alt_allele)


@dataclass
class AlphaGenomeScores:
    """AlphaGenome functional prediction scores."""
    cage_ref: float = 0.0
    cage_alt: float = 0.0
    cage_delta: float = 0.0

    atac_ref: float = 0.0
    atac_alt: float = 0.0
    atac_delta: float = 0.0

    splice_ref: float = 0.0
    splice_alt: float = 0.0
    splice_delta: float = 0.0

    @property
    def isomorphic_delta(self) -> float:
        """
        Calculate the Isomorphic Delta - the magnitude of predicted change
        between the Reference and Variant sequence across all tracks.
        """
        return abs(self.cage_delta) + abs(self.atac_delta) + abs(self.splice_delta)

    @property
    def max_delta(self) -> float:
        """Return the maximum absolute delta across all tracks."""
        return max(abs(self.cage_delta), abs(self.atac_delta), abs(self.splice_delta))


@dataclass
class ScoredVariant:
    """A variant with AlphaGenome functional scores."""
    variant: Variant
    scores: AlphaGenomeScores
    sequence_context: Optional[str] = None

    @property
    def isomorphic_delta(self) -> float:
        return self.scores.isomorphic_delta


@dataclass
class DiscoveryResult:
    """
    A discovery result combining variant, scores, and ClinVar annotation.
    """
    scored_variant: ScoredVariant
    clinvar_significance: ClinVarSignificance = ClinVarSignificance.UNKNOWN
    clinvar_id: Optional[str] = None
    clinvar_condition: Optional[str] = None
    is_novel_discovery: bool = False
    discovery_notes: str = ""

    @property
    def variant(self) -> Variant:
        return self.scored_variant.variant

    @property
    def scores(self) -> AlphaGenomeScores:
        return self.scored_variant.scores

    @property
    def isomorphic_delta(self) -> float:
        return self.scored_variant.isomorphic_delta

    def to_dict(self) -> dict:
        """Convert to dictionary for CSV export."""
        v = self.variant
        s = self.scores
        return {
            "rsid": v.rsid,
            "chromosome": v.chromosome,
            "position": v.position,
            "ref_allele": v.ref_allele,
            "alt_allele": v.alt_allele,
            "trait": v.trait or "",
            "lead_variant_rsid": v.lead_variant_rsid or v.rsid,
            "r2_with_lead": v.r2_with_lead or 1.0,
            "p_value": v.p_value or "",
            "cage_ref": s.cage_ref,
            "cage_alt": s.cage_alt,
            "cage_delta": s.cage_delta,
            "atac_ref": s.atac_ref,
            "atac_alt": s.atac_alt,
            "atac_delta": s.atac_delta,
            "splice_ref": s.splice_ref,
            "splice_alt": s.splice_alt,
            "splice_delta": s.splice_delta,
            "isomorphic_delta": self.isomorphic_delta,
            "clinvar_significance": self.clinvar_significance.value,
            "clinvar_id": self.clinvar_id or "",
            "clinvar_condition": self.clinvar_condition or "",
            "is_novel_discovery": self.is_novel_discovery,
            "discovery_notes": self.discovery_notes,
        }

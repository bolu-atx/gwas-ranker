from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Variant:
    """A single genetic variant with coordinates and alleles."""

    chrom: str
    pos: int  # 1-based
    ref: str
    alt: str
    rsid: str | None = None

    # hg38 coordinates populated after liftover
    hg38_chrom: str | None = None
    hg38_pos: int | None = None

    @property
    def coordinate_str(self) -> str:
        return f"{self.chrom}:{self.pos}"

    @property
    def hg38_coordinate_str(self) -> str | None:
        if self.hg38_chrom and self.hg38_pos:
            return f"{self.hg38_chrom}:{self.hg38_pos}"
        return None

    @property
    def variant_id(self) -> str:
        return self.rsid or self.coordinate_str


@dataclass
class LDProxy:
    """An LD proxy variant with r² to its lead SNP."""

    variant: Variant
    r2: float


@dataclass
class LDProxySet:
    """A lead SNP and its LD proxies."""

    lead: Variant
    proxies: list[LDProxy] = field(default_factory=list)

    @property
    def all_variants(self) -> list[Variant]:
        return [self.lead] + [p.variant for p in self.proxies]


@dataclass
class VariantScore:
    """Flattened AlphaGenome scores for a single variant."""

    variant: Variant
    scores: dict[str, float] = field(default_factory=dict)
    # keys are like "RNA_SEQ:GENE_NAME:metric"


@dataclass
class PipelineResult:
    """Final output of the pipeline."""

    scored_variants: list[VariantScore] = field(default_factory=list)
    ld_sets: list[LDProxySet] = field(default_factory=list)

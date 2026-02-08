from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

from variant_genie.config import PipelineConfig
from variant_genie.models import LDProxySet, Variant, VariantScore
from variant_genie.pipeline.step_base import PipelineStep
from variant_genie.services.alphagenome_client import AlphaGenomeClient

logger = logging.getLogger(__name__)


class AlphaGenomeScoreStep(PipelineStep):
    """Step 4: Score all variants with AlphaGenome."""

    name = "alphagenome_score"

    def run(self, config: PipelineConfig, context: dict[str, Any]) -> dict[str, Any]:
        ld_sets: list[LDProxySet] = context["ld_sets"]
        cache_dir = Path(config.output.output_dir) / "scores_cache"
        client = AlphaGenomeClient(config.alphagenome, cache_dir)

        # Collect all unique variants to score
        all_variants: list[Variant] = []
        seen: set[str] = set()
        for ld_set in ld_sets:
            for variant in ld_set.all_variants:
                key = f"{variant.hg38_chrom or variant.chrom}:{variant.hg38_pos or variant.pos}"
                if key not in seen:
                    seen.add(key)
                    all_variants.append(variant)

        logger.info("Scoring %d unique variants with AlphaGenome", len(all_variants))

        scored: list[VariantScore] = []
        for i, variant in enumerate(all_variants, 1):
            logger.info("Scoring variant %d/%d: %s", i, len(all_variants), variant.variant_id)
            try:
                score = client.score_variant(variant)
                scored.append(score)
            except Exception:
                logger.exception(
                    "Failed to score %s after retries, skipping", variant.variant_id
                )

        logger.info("Successfully scored %d / %d variants", len(scored), len(all_variants))
        context["scored_variants"] = scored
        return context

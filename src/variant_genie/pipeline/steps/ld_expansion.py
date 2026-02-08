from __future__ import annotations

import logging
import tempfile
from pathlib import Path
from typing import Any

from variant_genie.config import PipelineConfig
from variant_genie.models import LDProxySet, Variant
from variant_genie.pipeline.step_base import PipelineStep
from variant_genie.services.plink import PLINKService

logger = logging.getLogger(__name__)


class LDExpansionStep(PipelineStep):
    """Step 2: Expand lead SNPs to LD proxies via PLINK2."""

    name = "ld_expansion"

    def run(self, config: PipelineConfig, context: dict[str, Any]) -> dict[str, Any]:
        variants: list[Variant] = context["variants"]
        plink_svc = PLINKService(config.reference_data, config.ld)
        work_dir = Path(config.output.output_dir) / ".plink_work"
        work_dir.mkdir(parents=True, exist_ok=True)

        ld_sets: list[LDProxySet] = []
        for variant in variants:
            logger.info("LD expansion for %s", variant.variant_id)
            ld_set = plink_svc.get_ld_proxies(variant, work_dir)
            ld_sets.append(ld_set)
            total_proxies = len(ld_set.proxies)
            logger.info(
                "%s: %d proxies (r² ≥ %.2f)",
                variant.variant_id, total_proxies, config.ld.r2_threshold,
            )

        context["ld_sets"] = ld_sets
        return context

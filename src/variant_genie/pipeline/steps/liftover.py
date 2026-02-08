from __future__ import annotations

import logging
from typing import Any

from variant_genie.config import PipelineConfig
from variant_genie.models import LDProxySet
from variant_genie.pipeline.step_base import PipelineStep
from variant_genie.services.liftover_svc import LiftoverService

logger = logging.getLogger(__name__)


class LiftoverStep(PipelineStep):
    """Step 3: Lift coordinates from hg19 to hg38."""

    name = "liftover"

    def run(self, config: PipelineConfig, context: dict[str, Any]) -> dict[str, Any]:
        ld_sets: list[LDProxySet] = context["ld_sets"]
        lifter = LiftoverService()
        on_unmapped = config.liftover.on_unmapped

        lifted_sets: list[LDProxySet] = []
        for ld_set in ld_sets:
            try:
                lifted = lifter.lift_ld_set(ld_set, on_unmapped=on_unmapped)
                lifted_sets.append(lifted)
                lead_coord = lifted.lead.hg38_coordinate_str or "UNMAPPED"
                logger.info(
                    "%s → %s (hg38), %d proxies lifted",
                    lifted.lead.variant_id, lead_coord, len(lifted.proxies),
                )
            except ValueError:
                logger.exception("Liftover failed for %s", ld_set.lead.variant_id)
                if on_unmapped == "error":
                    raise

        context["ld_sets"] = lifted_sets
        return context

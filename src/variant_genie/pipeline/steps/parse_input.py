from __future__ import annotations

import logging
from typing import Any

from variant_genie.config import PipelineConfig
from variant_genie.models import Variant
from variant_genie.pipeline.step_base import PipelineStep
from variant_genie.services.snp_resolver import SNPResolver

logger = logging.getLogger(__name__)


class ParseInputStep(PipelineStep):
    """Step 1: Parse SNP list and resolve rsIDs to hg19 coordinates."""

    name = "parse_input"

    def run(self, config: PipelineConfig, context: dict[str, Any]) -> dict[str, Any]:
        snp_file = config.input.snp_file
        logger.info("Reading SNP list from %s", snp_file)

        identifiers = _read_snp_file(snp_file)
        logger.info("Found %d SNP identifiers", len(identifiers))

        resolver = SNPResolver(config.reference_data.kg_phase3_dir)
        variants: list[Variant] = []

        for ident in identifiers:
            try:
                variant = resolver.resolve(ident)
                variants.append(variant)
                logger.info("Resolved %s → %s", ident, variant.coordinate_str)
            except Exception:
                logger.exception("Failed to resolve %s, skipping", ident)

        logger.info("Resolved %d / %d variants", len(variants), len(identifiers))
        context["variants"] = variants
        return context


def _read_snp_file(path) -> list[str]:
    """Read a file of SNP identifiers, one per line."""
    identifiers = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                # Take first whitespace-delimited field
                identifiers.append(line.split()[0])
    return identifiers

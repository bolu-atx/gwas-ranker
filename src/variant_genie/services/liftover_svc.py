from __future__ import annotations

import logging

from liftover import get_lifter

from variant_genie.models import LDProxySet, Variant

logger = logging.getLogger(__name__)


class LiftoverService:
    """Lift variant coordinates from hg19 to hg38 using the liftover library."""

    def __init__(self):
        self._lifter = get_lifter("hg19", "hg38")

    def lift_variant(self, variant: Variant) -> bool:
        """Lift a single variant's coordinates to hg38. Returns True if successful."""
        chrom = variant.chrom
        pos = variant.pos

        # liftover library uses 0-based coordinates
        results = self._lifter[chrom][pos - 1]

        if not results:
            return False

        hg38_chrom, hg38_pos = results[0]  # take first mapping
        variant.hg38_chrom = hg38_chrom
        variant.hg38_pos = hg38_pos + 1  # back to 1-based
        return True

    def lift_ld_set(self, ld_set: LDProxySet, on_unmapped: str = "skip") -> LDProxySet:
        """Lift all variants in an LDProxySet to hg38."""
        if not self.lift_variant(ld_set.lead):
            msg = f"Lead variant {ld_set.lead.variant_id} could not be lifted to hg38"
            if on_unmapped == "error":
                raise ValueError(msg)
            logger.warning(msg)

        kept_proxies = []
        for proxy in ld_set.proxies:
            if self.lift_variant(proxy.variant):
                kept_proxies.append(proxy)
            else:
                msg = f"Proxy {proxy.variant.variant_id} could not be lifted to hg38"
                if on_unmapped == "error":
                    raise ValueError(msg)
                logger.warning(msg)

        ld_set.proxies = kept_proxies
        return ld_set

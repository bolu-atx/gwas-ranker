from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

from tenacity import retry, stop_after_attempt, wait_exponential

from variant_genie.config import AlphaGenomeConfig
from variant_genie.models import Variant, VariantScore

logger = logging.getLogger(__name__)


class AlphaGenomeClient:
    """Wrapper around the AlphaGenome SDK for variant scoring."""

    def __init__(self, config: AlphaGenomeConfig, cache_dir: Path):
        self.config = config
        self.cache_dir = cache_dir
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self._model = None

    def _get_model(self) -> Any:
        if self._model is None:
            try:
                from alphagenome import AlphaGenome
                self._model = AlphaGenome(api_key=self.config.api_key)
            except ImportError:
                raise ImportError(
                    "alphagenome package not installed. "
                    "Install with: uv pip install alphagenome"
                )
        return self._model

    def score_variant(self, variant: Variant) -> VariantScore:
        """Score a variant with AlphaGenome, using disk cache."""
        cache_key = self._cache_key(variant)
        cache_file = self.cache_dir / f"{cache_key}.json"

        if cache_file.exists():
            logger.debug("Cache hit for %s", variant.variant_id)
            scores = json.loads(cache_file.read_text())
            return VariantScore(variant=variant, scores=scores)

        scores = self._score_with_retry(variant)
        cache_file.write_text(json.dumps(scores))
        return VariantScore(variant=variant, scores=scores)

    @retry(
        stop=stop_after_attempt(5),
        wait=wait_exponential(multiplier=1.0, min=1, max=60),
        reraise=True,
    )
    def _score_with_retry(self, variant: Variant) -> dict[str, float]:
        """Call AlphaGenome API with retry logic."""
        model = self._get_model()

        chrom = variant.hg38_chrom or variant.chrom
        pos = variant.hg38_pos or variant.pos

        logger.info("Scoring %s at %s:%d", variant.variant_id, chrom, pos)

        try:
            from alphagenome import variant_scorers

            result = model.score_variant(
                chrom=chrom,
                pos=pos,
                ref=variant.ref,
                alt=variant.alt,
                sequence_length=self.config.sequence_length_bp,
                variant_scorers=variant_scorers.RECOMMENDED_VARIANT_SCORERS,
            )
        except Exception:
            logger.exception("AlphaGenome API error for %s", variant.variant_id)
            raise

        return self._flatten_scores(result)

    @staticmethod
    def _flatten_scores(result: Any) -> dict[str, float]:
        """Flatten AlphaGenome AnnData result into a dict of scores."""
        scores: dict[str, float] = {}

        # result is an AnnData object from score_variant
        # obs contains variant info, var contains score columns
        try:
            import numpy as np

            if hasattr(result, "to_df"):
                df = result.to_df()
                for col in df.columns:
                    val = df[col].iloc[0]
                    if isinstance(val, (int, float, np.floating, np.integer)):
                        scores[col] = float(val)
            elif hasattr(result, "X"):
                import pandas as pd

                var_names = list(result.var_names) if hasattr(result, "var_names") else []
                for i, name in enumerate(var_names):
                    val = result.X[0, i]
                    if isinstance(val, (int, float, np.floating, np.integer)):
                        scores[name] = float(val)
        except Exception:
            logger.exception("Error flattening AlphaGenome scores")

        return scores

    @staticmethod
    def _cache_key(variant: Variant) -> str:
        chrom = variant.hg38_chrom or variant.chrom
        pos = variant.hg38_pos or variant.pos
        return f"{chrom}_{pos}_{variant.ref}_{variant.alt}"

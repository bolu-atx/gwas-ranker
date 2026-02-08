from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import pandas as pd

from variant_genie.config import PipelineConfig
from variant_genie.models import LDProxySet, VariantScore
from variant_genie.pipeline.step_base import PipelineStep

logger = logging.getLogger(__name__)


class AggregateStep(PipelineStep):
    """Step 5: Aggregate scores and produce ranked output tables."""

    name = "aggregate"

    def run(self, config: PipelineConfig, context: dict[str, Any]) -> dict[str, Any]:
        scored_variants: list[VariantScore] = context.get("scored_variants", [])
        ld_sets: list[LDProxySet] = context.get("ld_sets", [])
        output_dir = Path(config.output.output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        # Build the main ranked variant table
        variant_table = self._build_variant_table(scored_variants, ld_sets)

        # Build per-SNP-per-gene summary
        gene_table = self._build_gene_table(scored_variants, ld_sets)

        # Write outputs
        formats = config.output.formats
        if "csv" in formats:
            variant_table.to_csv(output_dir / "ranked_variants.csv", index=False)
            gene_table.to_csv(output_dir / "gene_summary.csv", index=False)
            logger.info("Wrote CSV outputs to %s", output_dir)

        if "tsv" in formats:
            variant_table.to_csv(
                output_dir / "ranked_variants.tsv", sep="\t", index=False,
            )
            gene_table.to_csv(
                output_dir / "gene_summary.tsv", sep="\t", index=False,
            )
            logger.info("Wrote TSV outputs to %s", output_dir)

        if "anndata" in formats:
            self._write_anndata(scored_variants, output_dir)

        context["output_dir"] = str(output_dir)
        context["variant_count"] = len(variant_table)
        return context

    @staticmethod
    def _build_variant_table(
        scored: list[VariantScore], ld_sets: list[LDProxySet]
    ) -> pd.DataFrame:
        """Build a ranked table of all scored variants."""
        # Map variant to its lead SNP and r²
        variant_to_lead: dict[str, str] = {}
        variant_to_r2: dict[str, float] = {}
        for ld_set in ld_sets:
            lead_id = ld_set.lead.variant_id
            variant_to_lead[lead_id] = lead_id
            variant_to_r2[lead_id] = 1.0
            for proxy in ld_set.proxies:
                proxy_id = proxy.variant.variant_id
                variant_to_lead[proxy_id] = lead_id
                variant_to_r2[proxy_id] = proxy.r2

        rows = []
        for sv in scored:
            v = sv.variant
            # Compute a summary score: max absolute score across all modalities
            all_scores = list(sv.scores.values())
            max_score = max((abs(s) for s in all_scores), default=0.0)

            row = {
                "variant_id": v.variant_id,
                "rsid": v.rsid or "",
                "chrom_hg19": v.chrom,
                "pos_hg19": v.pos,
                "chrom_hg38": v.hg38_chrom or "",
                "pos_hg38": v.hg38_pos or "",
                "ref": v.ref,
                "alt": v.alt,
                "lead_snp": variant_to_lead.get(v.variant_id, ""),
                "r2_to_lead": variant_to_r2.get(v.variant_id, ""),
                "max_abs_score": max_score,
            }
            # Add individual scores
            row.update(sv.scores)
            rows.append(row)

        df = pd.DataFrame(rows)
        if not df.empty:
            df = df.sort_values("max_abs_score", ascending=False).reset_index(drop=True)
            df.insert(0, "rank", range(1, len(df) + 1))
        return df

    @staticmethod
    def _build_gene_table(
        scored: list[VariantScore], ld_sets: list[LDProxySet]
    ) -> pd.DataFrame:
        """Build per-SNP-per-gene summary from score column names."""
        # Try to extract gene names from score keys (format: MODALITY:GENE:metric)
        variant_to_lead: dict[str, str] = {}
        for ld_set in ld_sets:
            lead_id = ld_set.lead.variant_id
            variant_to_lead[lead_id] = lead_id
            for proxy in ld_set.proxies:
                variant_to_lead[proxy.variant.variant_id] = lead_id

        rows = []
        for sv in scored:
            gene_scores: dict[str, dict[str, float]] = {}
            for key, value in sv.scores.items():
                parts = key.split(":")
                if len(parts) >= 2:
                    gene = parts[1] if len(parts) >= 3 else parts[0]
                    modality = parts[0]
                    metric = parts[2] if len(parts) >= 3 else parts[1]
                    if gene not in gene_scores:
                        gene_scores[gene] = {}
                    gene_scores[gene][f"{modality}:{metric}"] = value

            for gene, scores in gene_scores.items():
                rows.append({
                    "variant_id": sv.variant.variant_id,
                    "lead_snp": variant_to_lead.get(sv.variant.variant_id, ""),
                    "gene": gene,
                    "max_abs_score": max((abs(s) for s in scores.values()), default=0.0),
                    **scores,
                })

        df = pd.DataFrame(rows)
        if not df.empty:
            df = df.sort_values("max_abs_score", ascending=False).reset_index(drop=True)
        return df

    @staticmethod
    def _write_anndata(scored: list[VariantScore], output_dir: Path) -> None:
        """Write combined AnnData object."""
        try:
            import anndata
            import numpy as np

            if not scored:
                logger.warning("No scored variants for AnnData output")
                return

            # Collect all unique score column names
            all_keys: set[str] = set()
            for sv in scored:
                all_keys.update(sv.scores.keys())
            all_keys_sorted = sorted(all_keys)

            # Build matrix
            n_variants = len(scored)
            n_scores = len(all_keys_sorted)
            X = np.zeros((n_variants, n_scores), dtype=np.float32)

            obs_data = []
            for i, sv in enumerate(scored):
                v = sv.variant
                obs_data.append({
                    "variant_id": v.variant_id,
                    "rsid": v.rsid or "",
                    "chrom": v.hg38_chrom or v.chrom,
                    "pos": v.hg38_pos or v.pos,
                    "ref": v.ref,
                    "alt": v.alt,
                })
                for j, key in enumerate(all_keys_sorted):
                    X[i, j] = sv.scores.get(key, 0.0)

            obs = pd.DataFrame(obs_data)
            var = pd.DataFrame({"score_name": all_keys_sorted}, index=all_keys_sorted)

            adata = anndata.AnnData(X=X, obs=obs, var=var)
            out_path = output_dir / "scored_variants.h5ad"
            adata.write_h5ad(out_path)
            logger.info("Wrote AnnData to %s", out_path)

        except ImportError:
            logger.warning("anndata not available, skipping .h5ad output")

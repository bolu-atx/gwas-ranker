from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from variant_genie.config import (
    AlphaGenomeConfig,
    InputConfig,
    LDConfig,
    LiftoverConfig,
    OutputConfig,
    PipelineConfig,
    ReferenceDataConfig,
)
from variant_genie.models import LDProxy, LDProxySet, Variant, VariantScore
from variant_genie.pipeline.checkpointer import Checkpointer
from variant_genie.pipeline.steps.aggregate import AggregateStep
from variant_genie.pipeline.steps.parse_input import ParseInputStep, _read_snp_file


@pytest.fixture
def mock_config(tmp_path: Path) -> PipelineConfig:
    kg_dir = tmp_path / "1kg"
    kg_dir.mkdir()
    snp_file = tmp_path / "snps.txt"
    snp_file.write_text("rs12345\nchr1:100\n")
    out_dir = tmp_path / "results"
    out_dir.mkdir()

    return PipelineConfig(
        input=InputConfig(snp_file=snp_file),
        reference_data=ReferenceDataConfig(kg_phase3_dir=kg_dir),
        ld=LDConfig(),
        liftover=LiftoverConfig(),
        alphagenome=AlphaGenomeConfig(api_key="test"),
        output=OutputConfig(output_dir=out_dir, formats=["csv"]),
    )


class TestReadSNPFile:
    def test_reads_identifiers(self, tmp_path: Path):
        f = tmp_path / "snps.txt"
        f.write_text("# comment\nrs12345\nrs6789\nchr1:100\n\n")
        result = _read_snp_file(f)
        assert result == ["rs12345", "rs6789", "chr1:100"]

    def test_handles_whitespace(self, tmp_path: Path):
        f = tmp_path / "snps.txt"
        f.write_text("rs12345 some extra info\nrs6789\t0.5\n")
        result = _read_snp_file(f)
        assert result == ["rs12345", "rs6789"]


class TestParseInputStep:
    @patch("variant_genie.pipeline.steps.parse_input.SNPResolver")
    def test_resolves_variants(self, mock_resolver_cls, mock_config):
        mock_resolver = MagicMock()
        mock_resolver_cls.return_value = mock_resolver
        mock_resolver.resolve.side_effect = [
            Variant(chrom="chr1", pos=100, ref="A", alt="G", rsid="rs12345"),
            Variant(chrom="chr1", pos=200, ref="C", alt="T"),
        ]

        step = ParseInputStep()
        context = step.run(mock_config, {})

        assert len(context["variants"]) == 2
        assert context["variants"][0].rsid == "rs12345"

    @patch("variant_genie.pipeline.steps.parse_input.SNPResolver")
    def test_skips_failed_resolution(self, mock_resolver_cls, mock_config):
        mock_resolver = MagicMock()
        mock_resolver_cls.return_value = mock_resolver
        mock_resolver.resolve.side_effect = [
            Variant(chrom="chr1", pos=100, ref="A", alt="G", rsid="rs12345"),
            ValueError("bad SNP"),
        ]

        step = ParseInputStep()
        context = step.run(mock_config, {})
        assert len(context["variants"]) == 1


class TestAggregateStep:
    def test_produces_csv(self, mock_config, sample_variant_score, sample_ld_set):
        step = AggregateStep()
        context = {
            "scored_variants": [sample_variant_score],
            "ld_sets": [sample_ld_set],
        }
        result = step.run(mock_config, context)

        csv_path = mock_config.output.output_dir / "ranked_variants.csv"
        assert csv_path.exists()
        content = csv_path.read_text()
        assert "rs12345" in content

    def test_empty_scores(self, mock_config):
        step = AggregateStep()
        context = {"scored_variants": [], "ld_sets": []}
        result = step.run(mock_config, context)
        assert result["variant_count"] == 0


class TestCheckpointer:
    def test_save_and_load(self, tmp_path: Path, sample_variant):
        cp = Checkpointer(tmp_path)
        context = {"variants": [sample_variant]}
        cp.save("test_step", context)

        assert cp.has_checkpoint("test_step")
        loaded = cp.load("test_step")
        assert len(loaded["variants"]) == 1
        assert loaded["variants"][0].rsid == "rs12345"

    def test_save_and_load_ld_set(self, tmp_path: Path, sample_ld_set):
        cp = Checkpointer(tmp_path)
        context = {"ld_sets": [sample_ld_set]}
        cp.save("test_step", context)

        loaded = cp.load("test_step")
        assert len(loaded["ld_sets"]) == 1
        assert len(loaded["ld_sets"][0].proxies) == 2
        assert loaded["ld_sets"][0].proxies[0].r2 == 0.95

    def test_save_and_load_variant_score(self, tmp_path: Path, sample_variant_score):
        cp = Checkpointer(tmp_path)
        context = {"scored_variants": [sample_variant_score]}
        cp.save("test_step", context)

        loaded = cp.load("test_step")
        assert len(loaded["scored_variants"]) == 1
        assert loaded["scored_variants"][0].scores["RNA_SEQ:GENE1:log2fc"] == 1.5

    def test_clear(self, tmp_path: Path, sample_variant):
        cp = Checkpointer(tmp_path)
        cp.save("test_step", {"variants": [sample_variant]})
        assert cp.has_checkpoint("test_step")
        cp.clear()
        assert not cp.has_checkpoint("test_step")

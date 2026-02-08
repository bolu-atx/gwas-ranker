from __future__ import annotations

import os
from pathlib import Path

import pytest

from variant_genie.config import (
    AlphaGenomeConfig,
    InputConfig,
    LDConfig,
    LiftoverConfig,
    OutputConfig,
    PipelineConfig,
    ReferenceDataConfig,
    load_config,
)


class TestAlphaGenomeConfig:
    def test_sequence_length_kb(self):
        cfg = AlphaGenomeConfig(sequence_length="500KB")
        assert cfg.sequence_length_bp == 500_000

    def test_sequence_length_mb(self):
        cfg = AlphaGenomeConfig(sequence_length="1MB")
        assert cfg.sequence_length_bp == 1_000_000

    def test_sequence_length_raw(self):
        cfg = AlphaGenomeConfig(sequence_length="100000")
        assert cfg.sequence_length_bp == 100_000


class TestLDConfig:
    def test_defaults(self):
        cfg = LDConfig()
        assert cfg.population == "EUR"
        assert cfg.r2_threshold == 0.8
        assert cfg.window_kb == 500


class TestPipelineConfig:
    def test_env_var_resolution(self, tmp_path: Path, monkeypatch):
        monkeypatch.setenv("TEST_AG_KEY", "my-secret-key")
        # Create a minimal valid config
        kg_dir = tmp_path / "1kg"
        kg_dir.mkdir()
        snp_file = tmp_path / "snps.txt"
        snp_file.write_text("rs12345\n")

        config = PipelineConfig(
            input=InputConfig(snp_file=snp_file),
            reference_data=ReferenceDataConfig(kg_phase3_dir=kg_dir),
            alphagenome=AlphaGenomeConfig(api_key="${TEST_AG_KEY}"),
        )
        assert config.alphagenome.api_key == "my-secret-key"

    def test_load_config_invalid_path(self, tmp_path: Path):
        fake = tmp_path / "nonexistent.yaml"
        with pytest.raises(FileNotFoundError):
            load_config(fake)

    def test_kg_dir_validation(self, tmp_path: Path):
        snp_file = tmp_path / "snps.txt"
        snp_file.write_text("rs12345\n")
        with pytest.raises(Exception):
            PipelineConfig(
                input=InputConfig(snp_file=snp_file),
                reference_data=ReferenceDataConfig(kg_phase3_dir=Path("/nonexistent/path")),
            )

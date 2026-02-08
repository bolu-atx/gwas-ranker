from __future__ import annotations

import os
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, field_validator, model_validator


class InputConfig(BaseModel):
    snp_file: Path
    format: Literal["auto", "rsid", "coordinate"] = "auto"


class ReferenceDataConfig(BaseModel):
    plink2_binary: str = "plink2"
    kg_phase3_dir: Path

    @field_validator("kg_phase3_dir")
    @classmethod
    def validate_kg_dir(cls, v: Path) -> Path:
        if not v.exists():
            raise ValueError(f"1KG Phase 3 directory does not exist: {v}")
        return v


class LDConfig(BaseModel):
    population: str = "EUR"
    r2_threshold: float = 0.8
    window_kb: int = 500


class LiftoverConfig(BaseModel):
    on_unmapped: Literal["skip", "error"] = "skip"


class AlphaGenomeConfig(BaseModel):
    api_key: str = ""
    sequence_length: str = "500KB"
    modalities: list[str] = [
        "RNA_SEQ", "CAGE", "ATAC", "DNASE", "CHIP_HISTONE", "CHIP_TF",
        "SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS",
        "CONTACT_MAPS", "PROCAP",
    ]
    max_retries: int = 5
    retry_base_delay: float = 1.0

    @property
    def sequence_length_bp(self) -> int:
        sl = self.sequence_length.upper().strip()
        if sl.endswith("KB"):
            return int(sl[:-2]) * 1000
        if sl.endswith("MB"):
            return int(sl[:-2]) * 1_000_000
        return int(sl)


class OutputConfig(BaseModel):
    output_dir: Path = Path("./results")
    formats: list[Literal["csv", "tsv", "anndata"]] = ["csv", "tsv", "anndata"]


class PipelineConfig(BaseModel):
    input: InputConfig
    reference_data: ReferenceDataConfig
    ld: LDConfig = LDConfig()
    liftover: LiftoverConfig = LiftoverConfig()
    alphagenome: AlphaGenomeConfig = AlphaGenomeConfig()
    output: OutputConfig = OutputConfig()

    @model_validator(mode="after")
    def resolve_env_vars(self) -> PipelineConfig:
        if self.alphagenome.api_key.startswith("${") and self.alphagenome.api_key.endswith("}"):
            env_var = self.alphagenome.api_key[2:-1]
            self.alphagenome.api_key = os.environ.get(env_var, "")
        return self


def load_config(path: Path) -> PipelineConfig:
    """Load and validate pipeline config from a YAML file."""
    with open(path) as f:
        raw = yaml.safe_load(f)
    return PipelineConfig.model_validate(raw)

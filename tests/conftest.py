from __future__ import annotations

from pathlib import Path

import pytest

from variant_genie.models import LDProxy, LDProxySet, Variant, VariantScore

FIXTURES_DIR = Path(__file__).parent / "fixtures"


@pytest.fixture
def sample_variant() -> Variant:
    return Variant(
        chrom="chr1",
        pos=12345678,
        ref="A",
        alt="G",
        rsid="rs12345",
    )


@pytest.fixture
def sample_variant_lifted() -> Variant:
    return Variant(
        chrom="chr1",
        pos=12345678,
        ref="A",
        alt="G",
        rsid="rs12345",
        hg38_chrom="chr1",
        hg38_pos=12345900,
    )


@pytest.fixture
def sample_ld_set(sample_variant: Variant) -> LDProxySet:
    proxy1 = Variant(chrom="chr1", pos=12345700, ref="C", alt="T", rsid="rs99999")
    proxy2 = Variant(chrom="chr1", pos=12345800, ref="G", alt="A", rsid="rs88888")
    return LDProxySet(
        lead=sample_variant,
        proxies=[
            LDProxy(variant=proxy1, r2=0.95),
            LDProxy(variant=proxy2, r2=0.85),
        ],
    )


@pytest.fixture
def sample_variant_score(sample_variant_lifted: Variant) -> VariantScore:
    return VariantScore(
        variant=sample_variant_lifted,
        scores={
            "RNA_SEQ:GENE1:log2fc": 1.5,
            "RNA_SEQ:GENE2:log2fc": -0.3,
            "CAGE:GENE1:log2fc": 0.8,
            "ATAC:peak1:log2fc": 2.1,
        },
    )


@pytest.fixture
def tmp_output_dir(tmp_path: Path) -> Path:
    out = tmp_path / "results"
    out.mkdir()
    return out

from __future__ import annotations

from variant_genie.models import LDProxy, LDProxySet, Variant, VariantScore


class TestVariant:
    def test_coordinate_str(self):
        v = Variant(chrom="chr1", pos=100, ref="A", alt="G")
        assert v.coordinate_str == "chr1:100"

    def test_variant_id_with_rsid(self):
        v = Variant(chrom="chr1", pos=100, ref="A", alt="G", rsid="rs123")
        assert v.variant_id == "rs123"

    def test_variant_id_without_rsid(self):
        v = Variant(chrom="chr1", pos=100, ref="A", alt="G")
        assert v.variant_id == "chr1:100"

    def test_hg38_coordinate_str(self):
        v = Variant(
            chrom="chr1", pos=100, ref="A", alt="G",
            hg38_chrom="chr1", hg38_pos=200,
        )
        assert v.hg38_coordinate_str == "chr1:200"

    def test_hg38_coordinate_str_none(self):
        v = Variant(chrom="chr1", pos=100, ref="A", alt="G")
        assert v.hg38_coordinate_str is None


class TestLDProxySet:
    def test_all_variants(self, sample_ld_set: LDProxySet):
        all_v = sample_ld_set.all_variants
        assert len(all_v) == 3
        assert all_v[0] is sample_ld_set.lead

    def test_empty_proxies(self, sample_variant):
        ld_set = LDProxySet(lead=sample_variant)
        assert len(ld_set.all_variants) == 1


class TestVariantScore:
    def test_scores(self, sample_variant_score: VariantScore):
        assert "RNA_SEQ:GENE1:log2fc" in sample_variant_score.scores
        assert sample_variant_score.scores["RNA_SEQ:GENE1:log2fc"] == 1.5

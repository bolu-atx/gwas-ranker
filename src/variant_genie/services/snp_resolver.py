from __future__ import annotations

import csv
import logging
from pathlib import Path

import requests

from variant_genie.models import Variant

logger = logging.getLogger(__name__)


class SNPResolver:
    """Resolve rsIDs to genomic coordinates using 1KG pvar files, with NCBI fallback."""

    def __init__(self, kg_phase3_dir: Path):
        self.kg_phase3_dir = kg_phase3_dir
        self._pvar_index: dict[str, Variant] | None = None

    def _build_pvar_index(self) -> dict[str, Variant]:
        """Build an rsID → Variant index from all per-chromosome pvar files."""
        index: dict[str, Variant] = {}
        pvar_files = sorted(self.kg_phase3_dir.glob("*.pvar"))
        if not pvar_files:
            logger.warning("No .pvar files found in %s", self.kg_phase3_dir)
            return index

        for pvar_path in pvar_files:
            logger.info("Indexing %s", pvar_path.name)
            with open(pvar_path) as f:
                # skip comment headers
                for line in f:
                    if not line.startswith("#"):
                        break
                else:
                    continue

                # process remaining lines (tab-separated: CHROM POS ID REF ALT ...)
                # first non-comment line is either a header or data
                if line.startswith("CHROM") or line.startswith("#CHROM"):
                    pass  # skip header
                else:
                    self._index_pvar_line(line, index)

                for line in f:
                    self._index_pvar_line(line, index)

        logger.info("Indexed %d rsIDs from pvar files", len(index))
        return index

    @staticmethod
    def _index_pvar_line(line: str, index: dict[str, Variant]) -> None:
        parts = line.strip().split("\t")
        if len(parts) < 5:
            return
        chrom, pos, rsid, ref, alt = parts[0], parts[1], parts[2], parts[3], parts[4]
        if rsid.startswith("rs"):
            chrom_str = chrom if chrom.startswith("chr") else f"chr{chrom}"
            index[rsid] = Variant(
                chrom=chrom_str,
                pos=int(pos),
                ref=ref,
                alt=alt,
                rsid=rsid,
            )

    @property
    def pvar_index(self) -> dict[str, Variant]:
        if self._pvar_index is None:
            self._pvar_index = self._build_pvar_index()
        return self._pvar_index

    def resolve(self, identifier: str) -> Variant:
        """Resolve a single SNP identifier (rsID or chr:pos) to a Variant."""
        if identifier.startswith("rs"):
            return self._resolve_rsid(identifier)
        return self._parse_coordinate(identifier)

    def _resolve_rsid(self, rsid: str) -> Variant:
        # Try 1KG pvar index first
        if rsid in self.pvar_index:
            return self.pvar_index[rsid]

        # Fall back to NCBI E-utilities
        logger.info("rsID %s not in 1KG pvar, querying NCBI", rsid)
        return self._ncbi_resolve(rsid)

    @staticmethod
    def _ncbi_resolve(rsid: str) -> Variant:
        """Resolve rsID via NCBI E-utilities dbSNP REST API."""
        snp_id = rsid.lstrip("rs")
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        params = {"db": "snp", "id": snp_id, "rettype": "json", "retmode": "text"}
        resp = requests.get(url, params=params, timeout=30)
        resp.raise_for_status()

        data = resp.json()
        # Navigate the dbSNP JSON response
        refsnp = data.get("primary_snapshot_data", {})
        placements = refsnp.get("placements_with_allele", [])

        for placement in placements:
            assembly = placement.get("placement_annot", {}).get("seq_id_traits_by_assembly", [])
            for asm in assembly:
                if "GRCh37" in asm.get("assembly_name", ""):
                    alleles = placement.get("alleles", [])
                    spdi = alleles[0].get("allele", {}).get("spdi", {})
                    seq_id = spdi.get("seq_id", "")
                    position = spdi.get("position", 0)
                    deleted = spdi.get("deleted_sequence", "")
                    inserted = spdi.get("inserted_sequence", "")

                    # Map NC accession to chromosome
                    chrom = _accession_to_chrom(seq_id)
                    return Variant(
                        chrom=chrom,
                        pos=position + 1,  # SPDI is 0-based
                        ref=deleted,
                        alt=inserted,
                        rsid=rsid,
                    )

        raise ValueError(f"Could not resolve {rsid} via NCBI")

    @staticmethod
    def _parse_coordinate(coord: str) -> Variant:
        """Parse chr:pos or chr:pos:ref:alt format."""
        parts = coord.split(":")
        if len(parts) < 2:
            raise ValueError(f"Invalid coordinate format: {coord}")

        chrom = parts[0] if parts[0].startswith("chr") else f"chr{parts[0]}"
        pos = int(parts[1])
        ref = parts[2] if len(parts) > 2 else ""
        alt = parts[3] if len(parts) > 3 else ""

        return Variant(chrom=chrom, pos=pos, ref=ref, alt=alt)


def _accession_to_chrom(accession: str) -> str:
    """Convert NCBI accession (NC_000001.10) to chr name."""
    # NC_000001 → chr1, NC_000023 → chrX, NC_000024 → chrY
    mapping = {f"NC_{str(i).zfill(6)}": f"chr{i}" for i in range(1, 23)}
    mapping["NC_000023"] = "chrX"
    mapping["NC_000024"] = "chrY"

    prefix = accession.split(".")[0]
    return mapping.get(prefix, accession)

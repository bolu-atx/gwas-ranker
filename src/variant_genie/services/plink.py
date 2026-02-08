from __future__ import annotations

import logging
import subprocess
import tempfile
from pathlib import Path

from variant_genie.config import LDConfig, ReferenceDataConfig
from variant_genie.models import LDProxy, LDProxySet, Variant

logger = logging.getLogger(__name__)


class PLINKService:
    """Wrapper around PLINK2 for LD proxy expansion."""

    def __init__(self, ref_config: ReferenceDataConfig, ld_config: LDConfig):
        self.plink2 = ref_config.plink2_binary
        self.kg_dir = ref_config.kg_phase3_dir
        self.ld_config = ld_config

    def get_ld_proxies(self, lead: Variant, work_dir: Path) -> LDProxySet:
        """Run PLINK2 LD calculation for a single lead variant."""
        chrom_num = lead.chrom.replace("chr", "")
        pfile_prefix = self._find_pfile(chrom_num)
        if pfile_prefix is None:
            logger.warning("No pfile found for %s, returning lead only", lead.chrom)
            return LDProxySet(lead=lead)

        keep_file = self._make_population_keep_file(pfile_prefix, work_dir)
        out_prefix = work_dir / f"ld_{lead.variant_id}"

        snp_id = lead.rsid or f"{chrom_num}:{lead.pos}"

        cmd = [
            self.plink2,
            "--pfile", str(pfile_prefix),
            "--ld-snp", snp_id,
            "--ld-window-kb", str(self.ld_config.window_kb),
            "--ld-window-r2", str(self.ld_config.r2_threshold),
            "--r2",
            "--out", str(out_prefix),
        ]

        if keep_file:
            cmd.extend(["--keep", str(keep_file)])

        logger.info("Running PLINK2: %s", " ".join(cmd))
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)

        if result.returncode != 0:
            logger.error("PLINK2 failed for %s: %s", lead.variant_id, result.stderr)
            return LDProxySet(lead=lead)

        return self._parse_ld_output(lead, out_prefix)

    def _find_pfile(self, chrom_num: str) -> Path | None:
        """Find the pgen/pvar/psam file prefix for a chromosome."""
        # Try common naming patterns
        for pattern in [
            f"*chr{chrom_num}.*",
            f"*_chr{chrom_num}.*",
            f"*chr{chrom_num}_*",
        ]:
            pgen_files = list(self.kg_dir.glob(pattern.replace(".*", ".pgen")))
            if pgen_files:
                return pgen_files[0].with_suffix("")

        # Try just checking for any file containing the chrom number
        for f in self.kg_dir.glob("*.pgen"):
            if f"chr{chrom_num}" in f.name or f"_{chrom_num}." in f.name:
                return f.with_suffix("")

        return None

    def _make_population_keep_file(self, pfile_prefix: Path, work_dir: Path) -> Path | None:
        """Create a --keep file for population filtering from the psam."""
        psam_path = pfile_prefix.with_suffix(".psam")
        if not psam_path.exists():
            return None

        keep_path = work_dir / f"keep_{self.ld_config.population}.txt"
        if keep_path.exists():
            return keep_path

        kept = 0
        with open(psam_path) as fin, open(keep_path, "w") as fout:
            header = None
            for line in fin:
                if line.startswith("#"):
                    # parse header
                    cols = line.lstrip("#").strip().split("\t")
                    header = {c: i for i, c in enumerate(cols)}
                    continue
                if header is None:
                    # Tab-separated, first line is header without #
                    cols = line.strip().split("\t")
                    header = {c: i for i, c in enumerate(cols)}
                    continue

                parts = line.strip().split("\t")
                pop_col = header.get("SuperPop", header.get("Population", header.get("POP")))
                if pop_col is not None and parts[pop_col] == self.ld_config.population:
                    # PLINK --keep format: FID IID
                    fid_col = header.get("FID", header.get("#FID", 0))
                    iid_col = header.get("IID", 1)
                    if isinstance(fid_col, str):
                        fid_col = header[fid_col]
                    if isinstance(iid_col, str):
                        iid_col = header[iid_col]
                    fout.write(f"{parts[fid_col]}\t{parts[iid_col]}\n")
                    kept += 1

        logger.info("Kept %d samples for population %s", kept, self.ld_config.population)
        return keep_path if kept > 0 else None

    def _parse_ld_output(self, lead: Variant, out_prefix: Path) -> LDProxySet:
        """Parse PLINK2 .ld output file into an LDProxySet."""
        ld_file = out_prefix.with_suffix(".ld")
        if not ld_file.exists():
            # Try .vcor file (newer PLINK2 format)
            ld_file = out_prefix.with_suffix(".vcor")
        if not ld_file.exists():
            logger.warning("No LD output file found for %s", lead.variant_id)
            return LDProxySet(lead=lead)

        proxies: list[LDProxy] = []
        with open(ld_file) as f:
            header_line = f.readline().strip()
            headers = header_line.split()

            for line in f:
                fields = line.strip().split()
                if len(fields) < len(headers):
                    continue

                row = dict(zip(headers, fields))

                # PLINK2 .ld columns: CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2
                snp_b = row.get("SNP_B", row.get("ID_B", ""))
                chrom_b = row.get("CHR_B", row.get("#CHR_B", ""))
                pos_b = int(row.get("BP_B", row.get("POS_B", 0)))
                r2 = float(row.get("R2", row.get("UNPHASED_R2", 0)))

                chrom_str = chrom_b if chrom_b.startswith("chr") else f"chr{chrom_b}"
                proxy_variant = Variant(
                    chrom=chrom_str,
                    pos=pos_b,
                    ref="",  # will be filled from pvar if needed
                    alt="",
                    rsid=snp_b if snp_b.startswith("rs") else None,
                )
                proxies.append(LDProxy(variant=proxy_variant, r2=r2))

        logger.info("Found %d LD proxies for %s", len(proxies), lead.variant_id)
        return LDProxySet(lead=lead, proxies=proxies)

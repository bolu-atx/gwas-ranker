from __future__ import annotations

import logging
import sys
from pathlib import Path

import click
from rich.console import Console
from rich.logging import RichHandler
from rich.table import Table

from variant_genie.config import load_config
from variant_genie.pipeline.orchestrator import PipelineOrchestrator

console = Console()


def setup_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(message)s",
        handlers=[RichHandler(console=console, show_path=False)],
    )


@click.group()
@click.version_option(package_name="variant-genie")
def cli() -> None:
    """variant-genie: GWAS variant prioritization via AlphaGenome."""


@cli.command()
@click.option("--config", "config_path", required=True, type=click.Path(exists=True, path_type=Path))
@click.option("--no-resume", is_flag=True, default=False, help="Force a fresh run, ignoring checkpoints.")
@click.option("--verbose", "-v", is_flag=True, default=False)
def run(config_path: Path, no_resume: bool, verbose: bool) -> None:
    """Run the full variant prioritization pipeline."""
    setup_logging(verbose)
    try:
        config = load_config(config_path)
    except Exception as e:
        console.print(f"[red]Config error: {e}[/red]")
        sys.exit(1)

    orchestrator = PipelineOrchestrator(config, resume=not no_resume)
    try:
        result = orchestrator.run()
        console.print(f"\nOutput written to: {result.get('output_dir', config.output.output_dir)}")
    except Exception as e:
        console.print(f"[red]Pipeline error: {e}[/red]")
        sys.exit(1)


@cli.command()
@click.option("--config", "config_path", required=True, type=click.Path(exists=True, path_type=Path))
def validate(config_path: Path) -> None:
    """Validate a pipeline configuration file."""
    try:
        config = load_config(config_path)
        console.print("[green]Configuration is valid.[/green]")

        table = Table(title="Configuration Summary")
        table.add_column("Setting", style="cyan")
        table.add_column("Value", style="white")

        table.add_row("SNP file", str(config.input.snp_file))
        table.add_row("Input format", config.input.format)
        table.add_row("1KG directory", str(config.reference_data.kg_phase3_dir))
        table.add_row("PLINK2 binary", config.reference_data.plink2_binary)
        table.add_row("LD population", config.ld.population)
        table.add_row("LD r² threshold", str(config.ld.r2_threshold))
        table.add_row("LD window", f"{config.ld.window_kb} kb")
        table.add_row("Liftover on unmapped", config.liftover.on_unmapped)
        table.add_row("AlphaGenome seq length", config.alphagenome.sequence_length)
        table.add_row("AlphaGenome modalities", str(len(config.alphagenome.modalities)))
        table.add_row("Output directory", str(config.output.output_dir))
        table.add_row("Output formats", ", ".join(config.output.formats))

        console.print(table)

    except Exception as e:
        console.print(f"[red]Validation error: {e}[/red]")
        sys.exit(1)


@cli.command()
@click.option("--output-dir", required=True, type=click.Path(path_type=Path))
def status(output_dir: Path) -> None:
    """Check the status of a pipeline run."""
    checkpoint_dir = output_dir / ".checkpoints"
    if not checkpoint_dir.exists():
        console.print("[yellow]No pipeline run found in this directory.[/yellow]")
        return

    steps = ["parse_input", "ld_expansion", "liftover", "alphagenome_score", "aggregate"]

    table = Table(title="Pipeline Status")
    table.add_column("Step", style="cyan")
    table.add_column("Status", style="white")

    for step in steps:
        checkpoint_file = checkpoint_dir / f"{step}.json"
        if checkpoint_file.exists():
            table.add_row(step, "[green]completed[/green]")
        else:
            table.add_row(step, "[dim]pending[/dim]")

    console.print(table)

    # Check for output files
    output_files = list(output_dir.glob("ranked_variants.*"))
    if output_files:
        console.print(f"\n[green]Output files found:[/green]")
        for f in sorted(output_dir.iterdir()):
            if f.name.startswith("."):
                continue
            console.print(f"  {f.name}")

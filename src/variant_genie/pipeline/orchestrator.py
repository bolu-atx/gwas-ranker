from __future__ import annotations

import logging
from typing import Any

from rich.console import Console
from rich.progress import Progress, SpinnerColumn, TextColumn

from variant_genie.config import PipelineConfig
from variant_genie.pipeline.checkpointer import Checkpointer
from variant_genie.pipeline.step_base import PipelineStep
from variant_genie.pipeline.steps.aggregate import AggregateStep
from variant_genie.pipeline.steps.alphagenome_score import AlphaGenomeScoreStep
from variant_genie.pipeline.steps.ld_expansion import LDExpansionStep
from variant_genie.pipeline.steps.liftover import LiftoverStep
from variant_genie.pipeline.steps.parse_input import ParseInputStep

logger = logging.getLogger(__name__)

STEPS: list[PipelineStep] = [
    ParseInputStep(),
    LDExpansionStep(),
    LiftoverStep(),
    AlphaGenomeScoreStep(),
    AggregateStep(),
]


class PipelineOrchestrator:
    """Runs pipeline steps in sequence with checkpoint/resume support."""

    def __init__(self, config: PipelineConfig, resume: bool = True):
        self.config = config
        self.checkpointer = Checkpointer(config.output.output_dir)
        self.resume = resume
        self.console = Console()

    def run(self) -> dict[str, Any]:
        if not self.resume:
            self.checkpointer.clear()

        context: dict[str, Any] = {}

        # Find the last completed checkpoint to resume from
        start_idx = 0
        if self.resume:
            for i, step in enumerate(STEPS):
                if self.checkpointer.has_checkpoint(step.name):
                    context = self.checkpointer.load(step.name)
                    start_idx = i + 1
                    logger.info("Resuming from after step: %s", step.name)

        if start_idx > 0:
            self.console.print(
                f"[yellow]Resuming pipeline from step {start_idx + 1}/{len(STEPS)}: "
                f"{STEPS[start_idx].name}[/yellow]"
            )
        else:
            self.console.print("[green]Starting pipeline from scratch[/green]")

        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            console=self.console,
        ) as progress:
            for i, step in enumerate(STEPS[start_idx:], start=start_idx):
                task = progress.add_task(
                    f"Step {i + 1}/{len(STEPS)}: {step.name}", total=None,
                )
                try:
                    context = step.run(self.config, context)
                    self.checkpointer.save(step.name, context)
                    progress.update(task, completed=True)
                except Exception:
                    logger.exception("Pipeline failed at step: %s", step.name)
                    self.console.print(
                        f"[red]Pipeline failed at step {i + 1}: {step.name}[/red]"
                    )
                    self.console.print(
                        "[yellow]Re-run to resume from this step.[/yellow]"
                    )
                    raise

        self.console.print("[green]Pipeline complete![/green]")
        return context

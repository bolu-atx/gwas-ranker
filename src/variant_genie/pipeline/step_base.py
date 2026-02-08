from __future__ import annotations

from abc import ABC, abstractmethod
from typing import Any

from variant_genie.config import PipelineConfig


class PipelineStep(ABC):
    """Abstract base class for pipeline steps."""

    name: str = ""

    @abstractmethod
    def run(self, config: PipelineConfig, context: dict[str, Any]) -> dict[str, Any]:
        """Execute the step, returning updated context.

        Args:
            config: Pipeline configuration.
            context: Shared pipeline context (accumulated outputs from prior steps).

        Returns:
            Updated context dict with this step's outputs added.
        """
        ...

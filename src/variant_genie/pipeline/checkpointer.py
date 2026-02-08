from __future__ import annotations

import json
import logging
from dataclasses import asdict
from pathlib import Path
from typing import Any

from variant_genie.models import LDProxy, LDProxySet, Variant, VariantScore

logger = logging.getLogger(__name__)


class Checkpointer:
    """Manages pipeline checkpoint state as JSON files."""

    def __init__(self, output_dir: Path):
        self.checkpoint_dir = output_dir / ".checkpoints"
        self.checkpoint_dir.mkdir(parents=True, exist_ok=True)

    def _step_file(self, step_name: str) -> Path:
        return self.checkpoint_dir / f"{step_name}.json"

    def has_checkpoint(self, step_name: str) -> bool:
        return self._step_file(step_name).exists()

    def save(self, step_name: str, context: dict[str, Any]) -> None:
        """Save a checkpoint after a step completes."""
        serializable = self._serialize_context(context)
        path = self._step_file(step_name)
        path.write_text(json.dumps(serializable, indent=2))
        logger.info("Checkpoint saved: %s", path)

    def load(self, step_name: str) -> dict[str, Any]:
        """Load checkpoint data for a step."""
        path = self._step_file(step_name)
        raw = json.loads(path.read_text())
        return self._deserialize_context(raw)

    def clear(self) -> None:
        """Remove all checkpoints."""
        for f in self.checkpoint_dir.glob("*.json"):
            f.unlink()
        logger.info("All checkpoints cleared")

    @staticmethod
    def _serialize_context(context: dict[str, Any]) -> dict[str, Any]:
        """Convert context objects to JSON-serializable dicts."""
        out: dict[str, Any] = {}
        for key, value in context.items():
            if isinstance(value, list):
                out[key] = [_serialize_obj(item) for item in value]
            else:
                out[key] = _serialize_obj(value)
        return out

    @staticmethod
    def _deserialize_context(raw: dict[str, Any]) -> dict[str, Any]:
        """Reconstruct context objects from JSON dicts."""
        context: dict[str, Any] = {}
        for key, value in raw.items():
            if key == "variants" and isinstance(value, list):
                context[key] = [_deserialize_variant(v) for v in value]
            elif key == "ld_sets" and isinstance(value, list):
                context[key] = [_deserialize_ld_set(s) for s in value]
            elif key == "scored_variants" and isinstance(value, list):
                context[key] = [_deserialize_variant_score(s) for s in value]
            else:
                context[key] = value
        return context


def _serialize_obj(obj: Any) -> Any:
    if isinstance(obj, Variant):
        return {"_type": "Variant", **asdict(obj)}
    if isinstance(obj, LDProxySet):
        return {
            "_type": "LDProxySet",
            "lead": _serialize_obj(obj.lead),
            "proxies": [
                {"variant": _serialize_obj(p.variant), "r2": p.r2}
                for p in obj.proxies
            ],
        }
    if isinstance(obj, VariantScore):
        return {
            "_type": "VariantScore",
            "variant": _serialize_obj(obj.variant),
            "scores": obj.scores,
        }
    return obj


def _deserialize_variant(d: dict) -> Variant:
    d = {k: v for k, v in d.items() if k != "_type"}
    return Variant(**d)


def _deserialize_ld_set(d: dict) -> LDProxySet:
    lead = _deserialize_variant(d["lead"])
    proxies = [
        LDProxy(variant=_deserialize_variant(p["variant"]), r2=p["r2"])
        for p in d.get("proxies", [])
    ]
    return LDProxySet(lead=lead, proxies=proxies)


def _deserialize_variant_score(d: dict) -> VariantScore:
    return VariantScore(
        variant=_deserialize_variant(d["variant"]),
        scores=d.get("scores", {}),
    )

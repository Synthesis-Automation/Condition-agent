"""Discover browser-safe model choices from the local Codex installation."""

from __future__ import annotations

from dataclasses import dataclass
import json
import os
from pathlib import Path
import re
import subprocess
from typing import Any

from chem_coworker.scientific_workspace.core.process_utils import hidden_process_options
from chem_coworker.scientific_workspace.runtime.research_profiles import REASONING_EFFORTS


@dataclass(frozen=True)
class ModelChoice:
    """A visible model and the reasoning levels understood by the chat runtime."""

    id: str
    label: str
    reasoning_efforts: tuple[str, ...]
    default_reasoning_effort: str | None


def _catalog(home: Path, executable: str | Path) -> list[Any]:
    # Prefer the account's cached catalog, including an explicitly empty list.
    try:
        cache = json.loads((home / "models_cache.json").read_bytes())
        if isinstance(cache, dict) and isinstance(cache.get("models"), list):
            return cache["models"]
    except (OSError, ValueError, RecursionError):
        pass

    # The bundled catalog requires no model call or online refresh.
    try:
        result = subprocess.run(
            [str(executable), "debug", "models", "--bundled"],
            stdin=subprocess.DEVNULL, capture_output=True, check=True, timeout=4,
            **hidden_process_options(),
        )
        bundled = json.loads(result.stdout)
        if isinstance(bundled, dict) and isinstance(bundled.get("models"), list):
            return bundled["models"]
    except (OSError, ValueError, RecursionError, subprocess.SubprocessError):
        pass
    return []


def _configured_model(home: Path) -> str | None:
    try:
        try:
            import tomllib
        except ImportError:  # Python 3.10
            import tomli as tomllib
        config = tomllib.loads((home / "config.toml").read_text(encoding="utf-8-sig"))
    except (ImportError, OSError, ValueError, RecursionError):
        return None

    model = config.get("model")
    if "profile" in config:
        profiles, name = config.get("profiles"), config["profile"]
        if not isinstance(profiles, dict) or not isinstance(name, str):
            return None
        profile = profiles.get(name)
        if not isinstance(profile, dict):
            return None
        model = profile.get("model", model)
    return model if isinstance(model, str) else None


def discover_models(executable: str | Path) -> tuple[tuple[ModelChoice, ...], str | None]:
    """Return local options and a visible configured ID, without claiming provider access."""
    codex_home = os.environ.get("CODEX_HOME")
    home = Path(codex_home) if codex_home else Path.home() / ".codex"
    choices: dict[str, ModelChoice] = {}
    for item in _catalog(home, executable):
        if not isinstance(item, dict) or item.get("visibility") != "list":
            continue
        slug = item.get("slug")
        if not isinstance(slug, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._:-]{0,127}", slug):
            continue
        if slug in choices:
            continue
        label = item.get("display_name")
        if not (isinstance(label, str) and label.strip() and len(label) <= 128 and label.isprintable()):
            label = slug
        levels = item.get("supported_reasoning_levels")
        supported = []
        if isinstance(levels, list):
            supported = [level.get("effort") for level in levels if isinstance(level, dict)]
        efforts = tuple(level for level in REASONING_EFFORTS if level in supported)
        default = item.get("default_reasoning_level")
        choices[slug] = ModelChoice(slug, label.strip(), efforts, default if default in efforts else None)

    configured = _configured_model(home)
    return tuple(choices.values()), configured if configured in choices else None

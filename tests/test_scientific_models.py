"""Offline tests for local Codex model discovery in scientific chat."""

import json
from pathlib import Path
import subprocess
from unittest.mock import patch

import pytest

from app.web_api.scientific_models import ModelChoice, discover_models


@pytest.fixture
def home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Keep local Codex login and model metadata out of these fixtures."""
    monkeypatch.setenv("CODEX_HOME", str(tmp_path))
    return tmp_path


def test_cache_exposes_only_visible_choices_and_supported_levels(home: Path) -> None:
    cache = {
        "identity": "private",
        "models": [
            {
                "slug": "one-v1.2", "display_name": "One", "visibility": "list",
                "default_reasoning_level": "medium",
                "supported_reasoning_levels": [
                    {"effort": "xhigh"}, {"effort": "medium"}, {"effort": "medium"},
                    {"effort": "future"}, None,
                ],
                "model_messages": "private",
            },
            {"slug": "two", "visibility": "list", "default_reasoning_level": "high"},
            {"slug": "two", "visibility": "list", "display_name": "duplicate"},
            {"slug": "hidden", "visibility": "hide"},
            {"slug": "missing-visibility"},
            {"slug": "--option", "visibility": "list"},
            {"slug": "two bad", "visibility": "list"},
            {"slug": [], "visibility": "list"},
            None,
        ],
    }
    (home / "models_cache.json").write_text(json.dumps(cache), encoding="utf-8")
    (home / "config.toml").write_text(
        'model = "two"\nprofile = "chat"\n[profiles.chat]\nmodel = "one-v1.2"\n',
        encoding="utf-8",
    )
    with patch("app.web_api.scientific_models.subprocess.run") as run:
        assert discover_models("codex") == ((
            ModelChoice("one-v1.2", "One", ("medium", "xhigh"), "medium"),
            ModelChoice("two", "two", (), None),
        ), "one-v1.2")
        run.assert_not_called()


def test_missing_cache_uses_only_offline_catalog(home: Path) -> None:
    (home / "config.toml").write_text('model = "one"', encoding="utf-8")
    catalog = b'{"models":[{"slug":"one","visibility":"list"}]}'
    with patch("app.web_api.scientific_models.subprocess.run") as run:
        run.return_value = subprocess.CompletedProcess([], 0, stdout=catalog)
        assert discover_models(Path("native-codex")) == ((ModelChoice("one", "one", (), None),), "one")
        assert run.call_args.args[0] == ["native-codex", "debug", "models", "--bundled"]
        assert run.call_args.kwargs["timeout"] > 0


@pytest.mark.parametrize("config", ['model = "unlisted"', 'model = [', 'profile = "absent"'])
def test_unknown_configuration_never_guesses_first_model(home: Path, config: str) -> None:
    (home / "config.toml").write_text(config, encoding="utf-8")
    (home / "models_cache.json").write_text(
        '{"models":[{"slug":"one","visibility":"list","priority":1}]}', encoding="utf-8",
    )
    choices, configured = discover_models("codex")
    assert choices and configured is None


def test_explicit_empty_cache_and_unavailable_catalog_are_safe(home: Path) -> None:
    path = home / "models_cache.json"
    path.write_text('{"models":[]}', encoding="utf-8")
    with patch("app.web_api.scientific_models.subprocess.run") as run:
        assert discover_models("codex") == ((), None)
        run.assert_not_called()
        path.write_text("invalid", encoding="utf-8")
        run.side_effect = subprocess.TimeoutExpired("codex", 4)
        assert discover_models("codex") == ((), None)

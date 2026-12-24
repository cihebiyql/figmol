"""Built-in and user-defined publication figure template catalog."""

from __future__ import annotations

import logging
from pathlib import Path

from figmol.spec.models import TemplateRecipe

logger = logging.getLogger(__name__)
BUILTIN_RECIPES_DIR = Path(__file__).parent / "recipes"


def get_user_templates_dir() -> Path:
    d = Path.home() / ".figmol" / "templates"
    d.mkdir(parents=True, exist_ok=True)
    return d


class TemplateCatalog:
    """Loads built-in T1–T8 publication recipes plus user-saved custom YAML templates."""

    def __init__(self, user_dir: Path | None = None) -> None:
        self.user_dir = user_dir or get_user_templates_dir()

    def list_recipes(self) -> list[TemplateRecipe]:
        by_id: dict[str, TemplateRecipe] = {}
        for folder in (BUILTIN_RECIPES_DIR, self.user_dir):
            if not folder.exists():
                continue
            for p in sorted(folder.glob("*.yaml")):
                try:
                    r = TemplateRecipe.from_yaml(p.read_text(encoding="utf-8"))
                    by_id[r.id] = r
                except Exception as exc:
                    logger.warning("Skipping invalid template YAML %s: %s", p, exc)
        return list(by_id.values())

    def get(self, template_id: str) -> TemplateRecipe:
        target = template_id.strip()
        recipes = self.list_recipes()
        for r in recipes:
            if r.id == target or r.id.lower() == target.lower() or r.id.lower().startswith(target.lower() + "_"):
                return r
        available = [r.id for r in recipes]
        raise KeyError(f"Unknown template '{template_id}'. Available: {', '.join(available)}")

    def save_custom(self, recipe: TemplateRecipe) -> Path:
        safe_id = "".join(c if c.isalnum() or c in "-_" else "_" for c in recipe.id).strip("_")
        if not safe_id:
            raise ValueError("Template id must contain alphanumeric characters.")
        recipe.id = safe_id
        self.user_dir.mkdir(parents=True, exist_ok=True)
        out = self.user_dir / f"{safe_id}.yaml"
        return recipe.save(out)

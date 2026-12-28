"""Count graph-equivalent query groups in a release without changing the library."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from condition_recommender.corpus_io import file_sha256
from condition_recommender.processed_release import resolve_processed_release
from core_retrosynthesis.generic_library import load_generic_library

from .scope_merge import MERGE_VERSION, group_templates
from .scope_search import pin


def inventory(root: Path) -> None:
    """This descriptive pass omits source replay. Counts are an upper bound on removals."""
    release = resolve_processed_release()
    path = release.artifact("retro_library")
    library = load_generic_library(path)
    by_operator = defaultdict(list)
    for template in library.templates:
        by_operator[template.operator_id].append(template)
    sizes: Counter[int] = Counter()
    before = Counter(t.abstraction_level for t in library.templates)
    after: Counter[str] = Counter()
    for i, members in enumerate(sorted(by_operator.values(), key=len, reverse=True)):
        for group in group_templates(tuple(members)):
            sizes[len(group)] += 1
            after[group[0].abstraction_level] += 1
        if i % 2000 == 0:
            print(i, "operators, groups so far", sum(sizes.values()), flush=True)
    stats = dict(version=MERGE_VERSION, release=release.manifest["release_id"],
                 sha256=file_sha256(path), original=len(library.templates),
                 graph_groups=sum(sizes.values()), group_sizes={str(k): v for k, v in sizes.items()},
                 original_by_level=dict(before), groups_by_level=dict(after), replayed=False)
    pin(root / "inventory.json", stats)
    print("Release templates and query groups", len(library.templates), sum(sizes.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    inventory(parser.parse_args().root)

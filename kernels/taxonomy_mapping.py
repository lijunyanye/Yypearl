"""Project a newer NCBI TaxID onto the ranked tree in an older taxdump."""

from array import array
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache


# Official NCBI example: https://cami-challenge.org/file-formats/#taxonomic-profiling
RANK_HEADER = "@Ranks:acellular root,cellular root,other entries|realm,domain|kingdom|phylum|class|order|family|genus|species|strain"
LEVELS = tuple(tuple(group.split(",")) for group in RANK_HEADER.removeprefix("@Ranks:").split("|"))
RANK_NAMES = [""] + [rank for group in LEVELS for rank in group]
RANK_CODES = {rank: i for i, rank in enumerate(RANK_NAMES)}
LEVEL_OF = {rank: i for i, group in enumerate(LEVELS) for rank in group}
ROOT_RANKS = {10239: "acellular root", 131567: "cellular root", 2787854: "other entries"}
TREE_MEMBERS = ("nodes.dmp", "names.dmp")
HISTORY_MEMBERS = ("merged.dmp", "delnodes.dmp")
HISTORY_MODES = ("verified_history", "conservative_no_history")


def source_history_members(mode):
    if mode not in HISTORY_MODES:
        raise ValueError(f"Unknown source_history_mode: {mode!r}")
    return HISTORY_MEMBERS if mode == "verified_history" else ()


def taxonomy(path):
    parents = array("I")
    ranks = bytearray()
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.split("\t|", 3)
            node, parent = int(fields[0]), int(fields[1])
            rank = fields[2].strip()
            rank = ROOT_RANKS.get(node, "domain" if rank == "superkingdom" else rank)
            if node >= len(parents):
                extra = node + 65536 - len(parents)
                parents.extend(array("I", [0]) * extra)
                ranks.extend(bytes(extra))
            parents[node] = parent
            ranks[node] = RANK_CODES.get(rank, 0)
    if len(parents) < 2 or parents[1] != 1:
        raise ValueError(f"Missing NCBI root in {path}")
    return parents, ranks


def lineage(node, parents, ranks):
    result = []
    while 0 < node < len(parents) and parents[node]:
        if ranks[node]:
            result.append((node, RANK_NAMES[ranks[node]]))
        if parents[node] == node:
            break
        node = parents[node]
    return result


def _dump_ids(path, width):
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.split("|")
            yield tuple(int(item) for item in fields[:width])


def _current(node, merged):
    visited = set()
    while node in merged:
        if node in visited:
            raise ValueError(f"Cycle in merged.dmp at {node}")
        visited.add(node)
        node = merged[node]
    return node


def _at_rank(node, rank, tree):
    parents, ranks = tree
    return 0 < node < len(parents) and parents[node] and ranks[node] == RANK_CODES[rank]


def genus(path):
    return next((taxid for taxid, rank in path if rank == "genus"), None)


@dataclass(frozen=True)
class Mapping:
    target: int | None
    rank: str
    reason: str
    source_genus: int | None
    target_genus: int | None
    lineage_changed: bool
    species_lost: bool
    target_history: str


class TaxonomyMap:
    def __init__(self, source_dir, target_dir, source_history_mode="verified_history"):
        self.source_history_mode = source_history_mode
        source_history = source_history_members(source_history_mode)
        for directory, members in ((source_dir, TREE_MEMBERS + source_history),
                                   (target_dir, TREE_MEMBERS + HISTORY_MEMBERS)):
            for member in members:
                if not (directory / member).is_file():
                    raise FileNotFoundError(f"Required taxdump member: {directory / member}")
        self.source = taxonomy(source_dir / "nodes.dmp")
        self.target = taxonomy(target_dir / "nodes.dmp")
        self.source_merged = dict(_dump_ids(source_dir / "merged.dmp", 2)) if source_history else {}
        self.target_merged = dict(_dump_ids(target_dir / "merged.dmp", 2))
        self.target_deleted = {node for node, in _dump_ids(target_dir / "delnodes.dmp", 1)}
        self.reverse = defaultdict(list)
        for old in self.source_merged:
            self.reverse[_current(old, self.source_merged)].append(old)

    def _match(self, node, rank):
        if _at_rank(node, rank, self.target):
            return node, "same_id"
        if self.source_history_mode == "conservative_no_history":
            return None, "no_same_rank_id"
        options = [old for old in self.reverse.get(node, ()) if _at_rank(old, rank, self.target)]
        if len(options) == 1:
            return options[0], "reverse_merge"
        return None, "ambiguous_reverse" if options else "no_same_rank_match"

    def genus_transition(self, node):
        target, reason = self._match(node, "genus")
        old_path = lineage(node, *self.source)
        new_path = lineage(target, *self.target) if target else []
        old_parent = old_path[1][0] if len(old_path) > 1 else None
        new_parent = new_path[1][0] if len(new_path) > 1 else None
        return {"source_genus": node, "target_genus": target, "mapping": reason,
                "source_ranked_parent": old_parent, "target_ranked_parent": new_parent,
                "id_or_parent_changed": node != target or old_parent != new_parent}

    @lru_cache(maxsize=65536)
    def map_species(self, node):
        source_path = lineage(node, *self.source)
        target, rank, reason = None, "", "invalid_source_species"
        if source_path and source_path[0] == (node, "species"):
            target, reason = self._match(node, "species")
            if target is not None:
                rank = "species"
            else:
                for ancestor, ancestor_rank in source_path[1:]:
                    candidate, via = self._match(ancestor, ancestor_rank)
                    if candidate is not None:
                        target, rank = candidate, ancestor_rank
                        reason += "_ancestor_" + via
                        break
        target_path = lineage(target, *self.target) if target else []
        history = ("deleted" if node in self.target_deleted else
                   "merged" if node in self.target_merged else
                   "active" if node < len(self.target[0]) and self.target[0][node] else "absent")
        return Mapping(target, rank, reason, genus(source_path), genus(target_path),
                       source_path != target_path, rank != "species", history)

    def length_species(self, node):
        """A declared length-table species can predate both trees."""
        if _at_rank(node, "species", self.target):
            return node, "target_species"
        if self.source_history_mode == "conservative_no_history":
            return None, "no_same_rank_id"
        source_id = _current(node, self.source_merged)
        if _at_rank(source_id, "species", self.source):
            result = self.map_species(source_id)
            return (result.target if result.rank == "species" else None), result.reason
        target_id = _current(node, self.target_merged)
        if _at_rank(target_id, "species", self.target):
            return target_id, "target_merge"
        return None, "no_target_species"

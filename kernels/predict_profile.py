"""Convert one blinded, species-level Bracken table to a CAMI III profile.

Genome-equivalent weights are estimated fragment counts divided by genome
length in bp. Their common scaling factor cancels in relative abundances.
The all-domain denominator comprises species with a resolved genome length.
"""

import argparse
import csv
import filecmp
import gzip
import hashlib
import io
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from taxonomy_mapping import HISTORY_MODES, LEVEL_OF, RANK_CODES, RANK_HEADER, RANK_NAMES, TaxonomyMap, lineage, taxonomy

BACTERIA = 2


def viral_reference_lengths(path):
    """One observation per latest complete, full RefSeq viral assembly."""
    by_species = defaultdict(list)
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            columns = line.lstrip("# ").rstrip().split("\t")
            if columns[0] == "assembly_accession":
                break
        else:
            raise ValueError("Missing RefSeq assembly summary header")
        for row in csv.DictReader(handle, delimiter="\t", fieldnames=columns):
            length = row["genome_size_ungapped"]
            if (row["version_status"] == "latest" and row["assembly_level"] == "Complete Genome"
                    and row["genome_rep"] == "Full" and length.isdecimal() and int(length) > 0):
                by_species[int(row["species_taxid"])].append(int(length))
    if not by_species:
        raise ValueError("No eligible viral reference assemblies")
    return by_species


def read_size_entries(path, viral_path):
    opener = gzip.open if path.suffix == ".gz" else open
    sizes = {}
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if "species_taxid" in line and "expected_ungapped_length" in line:
                columns = line.lstrip("# ").strip().split("\t")
                break
        else:
            raise ValueError("Missing NCBI genome size columns")
        reader = csv.DictReader(handle, delimiter="\t", fieldnames=columns)
        for row in reader:
            node = int(row["species_taxid"])
            value = row["expected_ungapped_length"].strip()
            if not value.isdecimal() or int(value) == 0:
                continue
            if node in sizes:
                raise ValueError(f"Duplicate NCBI size entry for species {node}")
            n = (row.get("number_of_genomes") or "").strip()
            sizes[node] = (int(value), "species_reference", int(n) if n.isdecimal() else "")
    if viral_path is not None:
        for node, lengths in viral_reference_lengths(viral_path).items():
            if node in sizes:
                continue
            sizes[node] = (median(lengths), "viral_refseq_median", len(lengths))
    return sizes


def index_sizes(entries, tree, mapping=None):
    candidates = defaultdict(list)
    log = [("input_taxid", "target_species", "mapping", "length_bp", "source", "use")]
    for node, record in entries.items():
        dest, reason = mapping.length_species(node) if mapping else (node, "same_id")
        path = lineage(dest, *tree) if dest else []
        if not path or path[0] != (dest, "species"):
            log.append((node, "", reason, record[0], record[1], "no_target_species"))
        elif record[1] == "viral_refseq_median" and (10239, "acellular root") not in path:
            log.append((node, dest, reason, record[0], record[1], "outside_virus_lineage"))
        else:
            candidates[dest].append((node, record, reason))
    sizes = {}
    for dest, group in candidates.items():
        # An exact species record wins within its source. Do not count aliases twice.
        best = min((record[1] != "species_reference", node != dest) for node, record, _ in group)
        chosen = [record for node, record, _ in group if (record[1] != "species_reference", node != dest) == best]
        # Distinct old estimates may refer to overlapping genomes. Do not invent their combined assembly count.
        sizes[dest] = chosen[0] if len(chosen) == 1 else (median([r[0] for r in chosen]), chosen[0][1], "")
        for node, record, reason in group:
            selected = (record[1] != "species_reference", node != dest) == best
            log.append((node, dest, reason, record[0], record[1], "used" if selected else "superseded"))
    if not sizes:
        raise ValueError("No positive species lengths matched the supplied taxonomy")
    return sizes, ancestor_lengths(sizes, tree), log


def ancestor_lengths(sizes, tree):
    ancestors = defaultdict(list)
    for node, (length, _, _) in sizes.items():
        for ancestor, rank in lineage(node, *tree):
            if 1 <= LEVEL_OF[rank] < LEVEL_OF["species"]:
                ancestors[ancestor].append(length)
    return {node: (median(values), len(values)) for node, values in ancestors.items()}


def apply_length_candidates(args, tree, sizes, log):
    if args.taxonomy_id.removeprefix("CAMI ") != "NCBI 2026-07-01":
        raise ValueError("Candidate lengths require the pinned CAMI NCBI 2026-07-01 target")
    node_path = args.target_taxonomy / "nodes.dmp"
    if args.profile_inputs:
        record = json.loads(args.profile_inputs.read_text(encoding="utf-8"))["target_taxonomy/nodes.dmp"]
        if not Path(record["path"]).samefile(node_path):
            raise ValueError("Profile input digest belongs to another target nodes.dmp")
        digest = record["sha256"]
    else:
        digest_hash = hashlib.sha256()
        with node_path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest_hash.update(chunk)
        digest = digest_hash.hexdigest()
    seen, replaced, additions = set(), set(), []
    with args.candidate_length_table.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            node = int(row["target_taxid"])
            path = lineage(node, *tree)
            length, assembly_n = float(row["length_bp"]), int(row["reference_assembly_n"])
            method = row["length_method"]
            if (node in seen or not path or path[0] != (node, "species") or (BACTERIA, "domain") not in path
                    or not math.isfinite(length) or length <= 0 or assembly_n <= 0
                    or method not in ("qualified_refseq_median", "index_representative")
                    or row["target_taxonomy_id"] != "CAMI NCBI 2026-07-01"
                    or row["target_tree_nodes_sha256"].lower() != digest.lower()):
                raise ValueError(f"Invalid or mismatched candidate length for target TaxID {node}")
            seen.add(node)
            use = args.length_strategy == "reestimate" or node not in sizes
            if use:
                if node in sizes:
                    replaced.add(node)
                sizes[node] = (length, method, assembly_n)
            additions.append((node, node, "target_species_candidate", length, method,
                              "used" if use else "original_preferred", row["index_accession"],
                              row["assembly_accessions_sha256"]))
    if not seen:
        raise ValueError("Empty candidate length table")
    audit = [(*log[0], "index_accession", "assembly_accessions_sha256")]
    for node, dest, reason, length, origin, use in log[1:]:
        if dest in replaced and use == "used":
            use = "superseded_by_candidate"
        audit.append((node, dest, reason, length, origin, use, "", ""))
    return audit + additions


def read_sizes(path, viral_path, parents, ranks):
    return index_sizes(read_size_entries(path, viral_path), (parents, ranks))[:2]


def read_species(path):
    rows = {}
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            node = int(row["taxonomy_id"])
            count = int(row["new_est_reads"])
            if row["taxonomy_lvl"] != "S" or count < 0 or node in rows:
                raise ValueError(f"Invalid species abundance entry for {node}")
            rows[node] = (row["name"], count)
    return rows


def read_names(path, needed):
    names = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            number, label, _, kind, *_ = line.split("\t|")
            if kind.strip() == "scientific name" and int(number) in needed:
                names[int(number)] = label.strip()
    missing = needed - names.keys()
    if missing:
        raise ValueError(f"Missing scientific names in names.dmp for {sorted(missing)[:10]}")
    return names


def length_for(node, path, sizes, ancestor_sizes):
    if not path or path[0] != (node, "species"):
        return None, "", "", 0, "", "unresolved_taxonomy"
    if node in sizes:
        length, method, assembly_n = sizes[node]
        return length, node, "species", 1, assembly_n, method
    for ancestor, rank in path:
        if ancestor in ancestor_sizes:
            length, n = ancestor_sizes[ancestor]
            return length, ancestor, rank, n, "", "lineage_median"
    return None, "", "", 0, "", "unresolved_length"


def cami_units(weights):
    """Quantise at the leaves so rounded parent/child totals stay consistent."""
    total = math.fsum(weights.values())
    if not total:
        return {}
    units = 100_000_000
    exact = {node: weight * units / total for node, weight in weights.items()}
    result = {node: int(value) for node, value in exact.items()}
    remaining = units - sum(result.values())
    remainders = sorted(exact, key=lambda node: (result[node] - exact[node], node))
    for node in remainders[:remaining]:
        result[node] += 1
    return result


def tsv_text(rows):
    text = io.StringIO(newline="")
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerows(rows)
    return text.getvalue()


def fraction(numerator, denominator):
    return 100 * numerator / denominator if denominator else None


def json_text(obj):
    return json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n"


def fallback_metrics(provenance):
    output = {}
    for scope in ("all", "bacteria"):
        records = [r for r in provenance if scope == "all" or r[9]]
        weighted = [r for r in records if r[8] != ""]
        mass = sum(float(r[8]) for r in weighted)
        fragments = sum(r[2] for r in records)
        groups = {}
        for group in ("all_fallback", "genus", "family_or_higher"):
            selected = [r for r in weighted if r[4] == "lineage_median" and
                        (group == "all_fallback" or (r[6] == "genus") == (group == "genus"))]
            groups[group] = {
                "source_species": len(selected), "estimated_fragments": sum(r[2] for r in selected),
                "fragment_pct": fraction(sum(r[2] for r in selected), fragments),
                "genome_equivalent_pct": fraction(sum(float(r[8]) for r in selected), mass),
            }
        output[scope] = {"source_species": len(records), "estimated_fragments": fragments,
                         "resolved_length_species": len(weighted), "genome_equivalents": mass,
                         "groups": groups}
    return output


def predict(args):
    mapping = None
    if args.source_taxonomy or args.target_taxonomy:
        if not args.source_taxonomy or not args.target_taxonomy:
            raise ValueError("Source and target taxonomy directories must be supplied together")
        for path in (args.nodes, args.names):
            member = args.source_taxonomy / path.name
            if not path.samefile(member) and not filecmp.cmp(path, member, shallow=False):
                raise ValueError(f"Taxdump source does not match the classifier: {path}")
        mapping = TaxonomyMap(args.source_taxonomy, args.target_taxonomy, args.source_history_mode)
    tree = mapping.target if mapping else taxonomy(args.nodes)
    parents, ranks = tree
    entries = read_size_entries(args.sizes, args.viral_sizes)
    sizes, ancestor_sizes, length_map = index_sizes(entries, tree, mapping)
    if args.length_strategy == "reestimate" and not args.candidate_length_table:
        raise ValueError("Full re-estimation requires a candidate length table")
    if args.candidate_length_table:
        if not mapping or args.length_strategy == "uncorrected":
            raise ValueError("Candidate lengths require production taxonomy and a length-corrected arm")
        length_map = apply_length_candidates(args, tree, sizes, length_map)
        if args.length_strategy == "reestimate":
            ancestor_sizes = ancestor_lengths(sizes, tree)
    species = read_species(args.bracken)
    conversions = {node: mapping.map_species(node) for node in species} if mapping else {}
    paths = {node: lineage(m.target, *tree) if m.target else [] for node, m in conversions.items()} if mapping else {
        node: lineage(node, *tree) for node in species}
    nodes = {ancestor for path in paths.values() for ancestor, _ in path}
    names = read_names(args.target_taxonomy / "names.dmp" if mapping else args.names, nodes)
    weights = {}
    uncorrected = args.length_strategy == "uncorrected"
    weight_field = "estimated_fragment_weight" if uncorrected else "genome_equivalents"
    provenance = [("taxid", "name", "estimated_fragments", "length_bp", "length_method",
                   "length_source_taxid", "length_source_rank", "reference_species_n",
                   "genome_equivalents", "bacterial", "reference_assembly_n")]
    unresolved = Counter()
    native_sizes = native_ancestors = None
    for node, (name, count) in sorted(species.items()):
        path = paths[node]
        dest = conversions[node].target if mapping else node
        if uncorrected:
            length, source, rank, ref_n, assembly_n, method = None, "", "", 0, "", "no_length_correction"
            if not path:
                unresolved["unresolved_taxonomy"] += count
        elif mapping and conversions[node].species_lost:
            # Use the source species' own length where available. Its contribution can
            # remain at a target ancestor without importing a species ID into that tree.
            if native_sizes is None:
                native_sizes, native_ancestors, _ = index_sizes(entries, mapping.source)
            native_path = lineage(node, *mapping.source)
            if node in native_sizes or not path:
                length, source, rank, ref_n, assembly_n, method = length_for(
                    node, native_path, native_sizes, native_ancestors)
            else:
                length, source, rank, ref_n, assembly_n, method = length_for(
                    node, [(node, "species"), *path], {}, ancestor_sizes)
            if not dest:
                unresolved["unresolved_taxonomy"] += count
        else:
            length, source, rank, ref_n, assembly_n, method = length_for(dest, path, sizes, ancestor_sizes)
        weight = count if uncorrected else (count / length if length else None)
        if weight:
            weights[node] = weight
        if not uncorrected and length is None and not (mapping and not dest):
            unresolved[method] += count
        bacterial = (BACTERIA, "domain") in (path if path or not mapping else lineage(node, *mapping.source))
        provenance.append((node, name, count, length if length else "", method, source, rank,
                           ref_n, format(weight, ".16g") if weight is not None and not uncorrected else "",
                           int(bacterial), assembly_n))

    tables = {"species_lengths.tsv": tsv_text(provenance)}
    fallback = fallback_metrics(provenance[1:])
    fallback["weight_basis"] = weight_field
    fallback["length_strategy"] = args.length_strategy
    fallback["candidate_length_table"] = str(args.candidate_length_table) if args.candidate_length_table else None
    fallback["discarded_fragments"] = {key: unresolved[key] for key in ("unresolved_taxonomy", "unresolved_length")}
    tables["fallback_summary.json"] = json_text(fallback)
    all_units = cami_units(weights)
    if not all_units:
        raise ValueError("No positive species genome equivalents available for the profile")
    cami_lines = [
        f"@SampleID:{args.sample_id}\n", "@Version:0.9.2\n",
        *([] if mapping else [f"@TaxonomyID:{args.taxonomy_id}\n"]),
        RANK_HEADER + "\n",
        "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE\n",
    ]
    for scope in ("all", "bacteria"):
        fragments, equivalents, rounded = Counter(), Counter(), Counter()
        selected_weights = []
        for node, weight in weights.items():
            path = paths[node]
            if scope == "bacteria" and (BACTERIA, "domain") not in (
                    path if path or not mapping else lineage(node, *mapping.source)):
                continue
            selected_weights.append(weight)
            for ancestor, _ in path:
                fragments[ancestor] += species[node][1]
                equivalents[ancestor] += weight
                rounded[ancestor] += all_units[node]
        denominator = math.fsum(selected_weights)
        rows = [("taxid", "rank", "name", "abundance_pct", "estimated_fragments",
                 weight_field)]
        order = sorted(equivalents, key=lambda node: (
            LEVEL_OF[RANK_NAMES[ranks[node]]], -equivalents[node], node))
        for node in order:
            rank = RANK_NAMES[ranks[node]]
            percent = 100.0 * equivalents[node] / denominator
            if percent > 100 and not math.isclose(percent, 100, rel_tol=1e-12):
                raise ValueError(f"{scope} {rank} TaxID {node} exceeds its denominator: {percent}%")
            rows.append((node, rank, names[node],
                         format(percent, ".15g"),
                         fragments[node], format(equivalents[node], ".16g")))
            if scope != "all":
                continue
            ids = [""] * (LEVEL_OF[rank] + 1)
            labels = [""] * len(ids)
            for ancestor, ancestor_rank in lineage(node, parents, ranks):
                level = LEVEL_OF[ancestor_rank]
                ids[level] = str(ancestor)
                labels[level] = names[ancestor]
            pct = f"{rounded[node] // 1000000}.{rounded[node] % 1000000:06d}"
            cami_lines.append("\t".join((str(node), rank, "|".join(ids), "|".join(labels), pct)) + "\n")
        totals = Counter()
        for node, amount in rounded.items():
            totals[LEVEL_OF[RANK_NAMES[ranks[node]]]] += amount
        expected_species_units = sum(all_units[n] for n in weights if paths[n] and paths[n][0][1] == "species")
        if scope == "all" and (totals[LEVEL_OF["species"]] != expected_species_units or
                               any(total > 100_000_000 for total in totals.values())):
            raise ValueError(f"Invalid abundance sums at the CAMI hierarchy levels: {dict(totals)}")
        tables[f"profile_{scope}.tsv"] = tsv_text(rows)
    tables["profile_cami.profile"] = "".join(cami_lines)
    if mapping:
        tables["length_taxonomy.tsv"] = tsv_text(length_map)
        tables.update(mapping_report(args, mapping, conversions, species, weights, weight_field))

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for filename, content in tables.items():
        dest = args.output_dir / filename
        if dest.exists() and dest.read_bytes() != content.encode("utf-8"):
            raise FileExistsError(f"Refusing to replace a previous prediction: {dest}")
    for filename, content in tables.items():
        dest = args.output_dir / filename
        if not dest.exists():
            with dest.open("xb") as handle:
                handle.write(content.encode("utf-8"))
    print(f"Resolved {len(weights)} positive-weight species; "
          f"excluded {sum(unresolved.values())} estimated fragments with unresolved lengths/taxonomy.")


def mapping_report(args, mapping, conversions, species, weights, weight_field):
    total = math.fsum(weights.values())
    genus_weights = Counter()
    changes = Counter()
    non_same_id = {node for node, m in conversions.items() if m.reason != "same_id"}
    audit = [("source_taxid", "source_genus", "target_taxid", "target_rank", "target_genus",
              "mapping", "target_history", "ranked_lineage_changed", "species_lost", "genus_changed",
              "estimated_fragments", weight_field, "whole_sample_pct", "non_same_id_species")]
    for node, m in sorted(conversions.items()):
        weight = weights.get(node)
        if m.source_genus:
            genus_weights[m.source_genus] += weight or 0
        genus_changed = m.source_genus != m.target_genus
        for field, condition in (("affected", m.lineage_changed or not m.target), ("species_lost", m.species_lost),
                                 ("genus_changed", genus_changed), ("unmapped", m.target is None)):
            if condition:
                changes[field] += weight or 0
        audit.append((node, m.source_genus, m.target, m.rank, m.target_genus, m.reason, m.target_history,
                      int(m.lineage_changed), int(m.species_lost), int(genus_changed), species[node][1],
                      weight, fraction(weight, total) if weight is not None else None, int(node in non_same_id)))
    top = [n for n, w in sorted(genus_weights.items(), key=lambda x: (-x[1], x[0])) if w > 0][:20]
    genus_changes = [mapping.genus_transition(n) for n in top]
    changed = {m.source_genus for n, m in conversions.items() if n in weights and m.source_genus != m.target_genus}
    affected_top = [n for n in top if n in changed]
    unknown = sum(species[n][1] for n in species if n not in weights)
    missing_non_same = sum(species[n][1] for n in non_same_id if n not in weights)
    measured_pct = fraction(math.fsum(weights.get(n, 0) for n in sorted(non_same_id)), total)
    # Unweighted non-identical species could account for arbitrarily much of the missing mass.
    # Missing mass exclusively from unchanged IDs can only lower the measured proportion.
    upper_bound = 100.0 if missing_non_same else measured_pct
    summary = {"sample_id": args.sample_id, "target_taxonomy_id": args.taxonomy_id,
               "source_history_mode": mapping.source_history_mode, "non_same_id_species": len(non_same_id),
               "non_same_id_fragments_without_weight": missing_non_same,
               "source_taxonomy": str(args.source_taxonomy), "target_taxonomy": str(args.target_taxonomy),
               "profile_header": "CAMI III NCBI example omits @TaxonomyID",
               "abundance_denominator": f"all resolved {weight_field}, including unmapped mass",
               "estimated_fragments_without_weight": unknown, "whole_sample_pct": {
                   key: fraction(changes[key], total) for key in ("affected", "species_lost", "genus_changed", "unmapped")},
               "source_top20_genera": genus_changes, "top20_with_changed_species_genus": affected_top,
               "sample_mapping_exceeds_1pct_or_top20_changed": changes["affected"] > 0.01 * total or
                   bool(affected_top) or any(r["id_or_parent_changed"] for r in genus_changes)}
    summary["threshold_scope"] = "sample descriptive only; development-donor decision requires the prescribed donors"
    summary["whole_sample_pct"].update(non_same_id_weighted=measured_pct, non_same_id_upper_bound=upper_bound)
    return {"taxonomy_mapping.tsv": tsv_text(audit), "taxonomy_summary.json": json_text(summary)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("bracken", "sizes", "nodes", "names", "output-dir"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--viral-sizes", type=Path, help="RefSeq viral assembly_summary.txt")
    parser.add_argument("--source-taxonomy", type=Path, help="Source taxdump paired with the classifier")
    parser.add_argument("--source-history-mode", choices=HISTORY_MODES, default="verified_history")
    parser.add_argument("--target-taxonomy", type=Path, help="Official CAMI target taxdump")
    parser.add_argument("--candidate-length-table", type=Path, help="Optional qualified target-species length estimates")
    parser.add_argument("--length-strategy", choices=("supplement", "reestimate", "uncorrected"), default="supplement")
    parser.add_argument("--profile-inputs", type=Path, help="Validated input digests recorded by run_record.py")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--taxonomy-id", required=True, help="Identifier of the taxonomy snapshot used for this prediction")
    options = parser.parse_args()
    if not options.taxonomy_id.strip() or any(c in options.taxonomy_id for c in '\r\n\t'):
        parser.error("taxonomy id must be a single nonempty header value")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", options.sample_id):
        parser.error("sample id must contain only letters, numbers, underscores, dots or hyphens")
    predict(options)

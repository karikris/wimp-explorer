"""Search the official v5 model inventory and resolve it against December loci."""

import json
import re
import sqlite3
from contextlib import closing


def known_models(path, terms):
    ids = ["Zm" + key[2:] for key in terms if re.fullmatch(r"zm00001eb[0-9]{6}", key)]
    if not ids:
        return []
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as db:
        slots = ",".join("?" for _ in ids)
        return [r[0] for r in db.execute(f"SELECT v5_gene_id FROM wimp_maize_v5_models WHERE v5_gene_id IN ({slots})", ids)]  # noqa: S608 -- only parameter placeholders are generated, identifiers are bound


def resolve(db, term):
    """Resolve a complete official model or an explicitly selected crosswalk edge."""
    match = re.fullmatch(r"Zm00001eb([0-9]{6})(?:@([^@]+))?", term.strip(), re.I)
    if not match:
        return None
    v5, selected = "Zm00001eb" + match[1], match[2]
    model = db.execute("SELECT * FROM wimp_maize_v5_models WHERE v5_gene_id=?", (v5,)).fetchone()
    if model is None:
        return None
    edges = db.execute(
        """SELECT e.*,g.description,g.names_json FROM wimp_maize_v4_v5 e
           JOIN ann_gene g ON g.gene_id=e.v4_gene_id WHERE e.v5_gene_id=? ORDER BY e.v4_gene_id""", (v5,)
    ).fetchall()
    candidates = []
    for edge in edges or [None]:
        locus = edge["v4_gene_id"] if edge else None
        if selected and (not locus or selected.casefold() != locus.casefold()):
            continue
        status = edge["mapping_status"] if edge else "reference_only"
        explicit = locus and (selected or status != "approved")
        candidates.append(dict(
            gene_id=locus or v5, species="Zm", v5_gene_id=v5, resolved_wimp_id=locus,
            selection_id=f"{v5}@{locus}" if explicit else v5, mapping_status=status,
            mapping_sources=[name for key, name in (("pan_genes", "Pan-genes"), ("maizemine", "MaizeMine"))
                             if edge and edge[key]],
            protein_exact=bool(edge["protein_exact"]) if edge and edge["protein_exact"] is not None else None,
            description=edge["description"] if edge else model["full_name"] or model["accepted_symbol"] or "",
            names=json.loads(edge["names_json"] if edge else model["raw_symbols"]),
            method="assembly_lookup", match_source="RefGen_5", match_field="id", match_type="exact symbol",
            match_term=v5, orthologue_anchor=locus or v5,
        ))
        if not edge:
            candidates[-1].update(symbol=model["accepted_symbol"], gene_name=model["full_name"],
                                  symbol_source="RefGen_5" if model["accepted_symbol"] else None,
                                  gene_name_source="RefGen_5" if model["full_name"] else None,
                                  swiss_prot_name=None, mercator_family=None)
    if not candidates:
        return dict(input=term, status="unknown", candidates=[])
    single = len(candidates) == 1
    mapping = candidates[0]["mapping_status"] if single else "ambiguous"
    status = "resolved" if single and (selected or mapping == "approved") else (
        "reference_only" if mapping == "reference_only" else "ambiguous"
    )
    return dict(
        input=term, status=status, candidates=candidates,
        mapping_status="explicit_selection" if selected else mapping,
        resolved_wimp_ids=[candidates[0]["gene_id"]] if status == "resolved" else [],
        v5_gene_ids=[v5], mapping_sources=candidates[0]["mapping_sources"] if single else [],
    )


def resolve_file(path, term):
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        return resolve(db, term)


def canonical_links(path, rows):
    ids = {
        c["gene_id"]
        for r in rows
        if r["status"] == "resolved" and "mapping_status" not in r
        for c in r["candidates"]
        if c["species"] == "Zm"
    }
    if not ids:
        return rows
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as db:
        placeholders = ",".join("?" for _ in ids)
        pairs = dict(
            db.execute(
                f"SELECT v4_gene_id,v5_gene_id FROM wimp_maize_v4_v5 WHERE auto_lookup=1 AND v4_gene_id IN ({placeholders})",  # noqa: S608 -- only parameter placeholders are generated, identifiers are bound
                list(ids),
            )
        )
    for r in rows:
        if r["status"] == "resolved" and "mapping_status" not in r:
            found = [
                {"v4_gene_id": g, "v5_gene_id": pairs[g]}
                for g in dict.fromkeys(c["gene_id"] for c in r["candidates"])
                if g in pairs
            ]
            if found:
                r.update(
                    verified_maize_pairs=found,
                    v5_gene_ids=[p["v5_gene_id"] for p in found],
                    mapping_sources=["Pan-genes", "MaizeMine"],
                )
    return rows


def coalesce(rows):
    results, seen = [], {}
    for row in rows:
        ids = row.get(
            "resolved_wimp_ids",
            list(dict.fromkeys(r["gene_id"] for r in row["candidates"])) if row["status"] == "resolved" else [],
        )
        route = dict(
            requested_id=row["input"].split("@", 1)[0]
            if row.get("mapping_status") == "explicit_selection"
            else row["input"],
            selection_id=row["input"],
            resolved_wimp_ids=ids,
            v5_gene_ids=row.get("v5_gene_ids", []),
            verified_maize_pairs=row.get("verified_maize_pairs", []),
            mapping_status=row.get("mapping_status", "canonical" if row["status"] == "resolved" else row["status"]),
            mapping_sources=row.get("mapping_sources", []),
        )
        if row["status"] == "resolved":
            route["matched_symbol"] = None
            for candidate in row["candidates"]:
                if candidate.get("method") == "curated_symbol":
                    route["matched_symbol"] = candidate.get("matched_symbol", row["input"])
                    break
                if candidate.get("match_type") == "exact symbol" and candidate.get("match_field") in (
                    "symbol", "arabidopsis_symbol"
                ):
                    route["matched_symbol"] = candidate["match_term"]
                    break
        g = tuple(sorted(set(ids))) if ids and row["status"] == "resolved" else None
        if g in seen:
            seen[g]["lookup_provenance"].append(route)
        else:
            result = dict(row, lookup_provenance=[route])
            if g:
                seen[g] = result
            results.append(result)
    return results


def export_routes(routes, input_order=()):
    if len(routes) > 1 and input_order:
        order = {key: i for i, key in enumerate(dict.fromkeys(input_order))}
        routes = sorted(routes, key=lambda r: order.get(r["selection_id"], len(order)))

    def distinct(field):
        return list(dict.fromkeys(x for r in routes for x in r[field]))

    return dict(
        requested_identifiers=list(dict.fromkeys(r["requested_id"] for r in routes)),
        resolved_wimp_ids=distinct("resolved_wimp_ids"),
        v5_gene_ids=distinct("v5_gene_ids"),
        mapping_status=list(dict.fromkeys(r["mapping_status"] for r in routes)),
        lookup_provenance=routes,
    )

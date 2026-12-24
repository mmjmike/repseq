"""Discovery and preparation of AIRR Rearrangement datasets."""

from collections import Counter, defaultdict
from hashlib import sha256
from io import StringIO
import json
import os
from pathlib import Path
import re
from stat import S_ISREG
from tempfile import TemporaryDirectory
from urllib.parse import quote
import warnings
import zlib

import pandas as pd
import yaml

from .common_functions import print_progress_bar, run_parallel_calculation
from .io import _infer_locus, _new_vdjtools_metadata, _open_clonoset_text


_IDS = ("sample_id", "repertoire_id", "sample_processing_id", "data_processing_id")
_KEYS = (*_IDS, "locus", "inferred_locus", "rearrangement_type")
_COUNTS = ("duplicate_count", "consensus_count", "umi_count")
_CALLS = ("v_call", "d_call", "j_call", "c_call")
_SIGNATURE = {"sequence_id", "v_call", "j_call"}
_REQUIRED_AIRR = (
    "sequence_id", "sequence", "rev_comp", "productive", "v_call", "d_call", "j_call",
    "sequence_alignment", "germline_alignment", "junction", "junction_aa",
    "v_cigar", "d_cigar", "j_cigar",
)
_TYPES = {
    "read": "reads", "reads": "reads",
    "umi": "umis", "umis": "umis", "consensus": "umis",
    "clonotype": "clonotypes", "clonotypes": "clonotypes",
}
_INVENTORY_COLUMNS = [
    "sample_id", "repertoire_id", "chain", "filename", "rearrangement_type",
    "sample_processing_id", "data_processing_id", "row_count", "count_fields",
    "chain_source", "sample_id_source", "repertoire_id_source",
    "rearrangement_type_source", "metadata_source", "metadata_filename",
    "airr_info", "airr_repertoire", "airr_sample", "airr_data_processing",
    "row_filters", "warnings",
]
_READ_OPTIONS = dict(sep="\t", dtype=str, keep_default_na=False, na_values=[""])
_CHUNK_SIZE = 100_000
_PREPARATION_RECORD = ".repseq_airr_preparation.json"
_PREPARATION_VERSION = 1


def _objects(value):
    if isinstance(value, dict):
        return [value]
    return [item for item in value if isinstance(item, dict)] if isinstance(value, list) else []


def _identifier(value):
    return "" if isinstance(value, (dict, list)) or pd.isna(value) else str(value).strip()


def _load_metadata(paths, verbose):
    repertoires = defaultdict(list)
    exported = {}
    printed = set()
    for path in paths:
        try:
            with _open_clonoset_text(path) as handle:
                suffixes = [suffix.lower() for suffix in path.suffixes]
                document = json.load(handle) if ".json" in suffixes else yaml.safe_load(handle)
        except (OSError, EOFError, UnicodeError, ValueError, yaml.YAMLError, zlib.error) as error:
            warnings.warn(f"Could not read AIRR metadata candidate {path}: {error}", stacklevel=3)
            continue
        if not isinstance(document, dict) or "Repertoire" not in document:
            continue
        for row in _objects(document.get("repseq_clonosets")):
            filename = row.get("filename")
            if isinstance(filename, str):
                exported[path.parent / filename] = row
        for repertoire in _objects(document["Repertoire"]):
            repertoire_id = _identifier(repertoire.get("repertoire_id"))
            if repertoire_id:
                repertoires[repertoire_id].append((repertoire, path, document.get("Info")))
            for study in _objects(repertoire.get("study")):
                description = tuple(
                    str(study[field]) for field in (
                        "study_title", "study_description", "study_design_description",
                    ) if study.get(field)
                )
                if verbose and description and description not in printed:
                    printed.add(description)
                    print("\n".join(description))
    return repertoires, exported


def _stem(path):
    return re.sub(r"(?:\.airr)?\.(?:tsv|txt)(?:\.(?:gz|bz2|xz))?$", "", path.name,
                  flags=re.IGNORECASE)


def _filename_has_id(stem, value):
    return bool(re.search(rf"(?<![a-zA-Z0-9]){re.escape(value)}(?![a-zA-Z0-9])", stem))


def _processing_names_file(processing, path):
    files = processing.get("data_processing_files") or []
    if isinstance(files, (dict, str)):
        files = [files]
    for item in files:
        name = item.get("file_name") if isinstance(item, dict) else item
        if isinstance(name, str) and Path(name).name == path.name:
            return True
    return False


def _repertoire_names_file(repertoire, path):
    return any(_processing_names_file(entry, path)
               for entry in _objects(repertoire.get("data_processing")))


def _select_metadata(index, path, identifiers):
    sample_id, repertoire_id, sample_processing_id, data_processing_id = identifiers
    constraints = (
        ("sample", "sample_processing_id", sample_processing_id),
        ("sample", "sample_id", sample_id),
        ("data_processing", "data_processing_id", data_processing_id),
    )
    source = "TSV"
    if not repertoire_id:
        matches = set(index)
        linked_by_id = False
        for field, key, value in constraints:
            if value:
                linked = {
                    rid for rid in matches for rep, _, _ in index[rid]
                    if any(_identifier(item.get(key)) == value for item in _objects(rep.get(field)))
                }
                if linked:
                    matches, linked_by_id = linked, True
        source = "linked AIRR identifiers" if linked_by_id else "filename"
        if not linked_by_id and len(index) == 1:
            source = "sole metadata repertoire"
        if len(matches) > 1 or source == "sole metadata repertoire":
            named = {rid for rid in matches if any(
                _repertoire_names_file(rep, path) for rep, _, _ in index[rid]
            )}
            stem = _stem(path)
            named = named or {rid for rid in matches if _filename_has_id(stem, rid)}
            if not named:
                named = {
                    rid for rid in matches for rep, _, _ in index[rid]
                    if any(_filename_has_id(stem, value)
                           for sample in _objects(rep.get("sample"))
                           if (value := _identifier(sample.get("sample_id"))))
                }
            if named:
                matches, source = named, "metadata filename match"
        if len(matches) == 1:
            repertoire_id = next(iter(matches))
        else:
            source = "filename"
    candidates = index.get(repertoire_id, [])
    for field, key, value in constraints:
        if value:
            matches = [
                entry for entry in candidates
                if any(_identifier(item.get(key)) == value for item in _objects(entry[0].get(field)))
            ]
            candidates = matches or candidates
    named = [entry for entry in candidates if _repertoire_names_file(entry[0], path)]
    candidates = named or candidates
    nearby = [entry for entry in candidates if entry[1].parent == path.parent]
    candidates = nearby or candidates
    if candidates and all(entry[0] == candidates[0][0] for entry in candidates):
        return repertoire_id, source, candidates[0], None
    issue = "ambiguous repertoire metadata" if candidates else "no linked repertoire metadata"
    return repertoire_id, source, ({}, None, None), issue


def _select_entry(entries, constraints, label, issues):
    candidates = _objects(entries)
    for key, value in constraints:
        if value:
            exact = [entry for entry in candidates if _identifier(entry.get(key)) == value]
            candidates = exact or [entry for entry in candidates if not _identifier(entry.get(key))]
    if len(candidates) == 1:
        return candidates[0]
    if candidates:
        issues.append(f"ambiguous {label} metadata")
    elif entries or any(value for _, value in constraints):
        issues.append(f"no matching {label} metadata")
    return {}


def _flatten(value, prefix, output):
    for key, item in value.items():
        column = f"{prefix}_{key}" if prefix else key
        if isinstance(item, dict):
            _flatten(item, column, output)
        else:
            output[column] = item


def _partition_keys(chunk):
    keys = chunk.reindex(columns=[column for column in _KEYS if column != "inferred_locus"])
    keys = keys.astype("string").fillna("")
    for column in keys:
        keys[column] = keys[column].str.strip()
    missing = keys["locus"].eq("")
    keys["inferred_locus"] = ""
    if missing.any():
        calls = chunk.loc[missing, chunk.columns.intersection(_CALLS)].replace(r"^\s*$", None, regex=True)
        inferred = _infer_locus(calls)
        if inferred is not None:
            keys.loc[missing, "inferred_locus"] = inferred.fillna("")
    return keys


def _inspect_file(path):
    stats = defaultdict(Counter)
    with _open_clonoset_text(path) as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        if not _SIGNATURE.issubset(header):
            return stats
        columns = set(header).intersection((*_KEYS, *_COUNTS, *_CALLS))
        for chunk in pd.read_csv(handle, header=None, names=header, usecols=columns,
                                 chunksize=_CHUNK_SIZE, **_READ_OPTIONS):
            keys = _partition_keys(chunk)
            for column in _COUNTS:
                keys[column] = (
                    chunk[column].fillna("").str.strip().ne("") if column in chunk else False
                )
            counts = keys.groupby(list(_KEYS), sort=False).agg(
                row_count=("locus", "size"), **{column: (column, "sum") for column in _COUNTS},
            )
            for key, count in zip(counts.index, counts.to_dict("records")):
                stats[key].update(count)
    return stats


def _inspect_candidate(path):
    try:
        return _inspect_file(path), None
    except (OSError, EOFError, UnicodeError, ValueError, zlib.error) as error:
        return {}, str(error)


def _inventory_record(path, key, stats, metadata):
    sample_id, repertoire_id, sample_processing_id, data_processing_id, locus, gene_locus, kind = key
    repertoire_id, repertoire_source, entry, issue = _select_metadata(metadata, path, key[:len(_IDS)])
    repertoire, metadata_filename, info = entry
    issues = [issue] if issue else []
    sample_entries = _objects(repertoire.get("sample"))
    sample_source = "TSV" if sample_id else "AIRR metadata"
    if not sample_id and not sample_processing_id and len(sample_entries) > 1:
        named = [item for item in sample_entries
                 if (value := _identifier(item.get("sample_id"))) and _filename_has_id(_stem(path), value)]
        if named:
            sample_entries, sample_source = named, "metadata filename match"
    sample = _select_entry(
        sample_entries,
        (("sample_processing_id", sample_processing_id), ("sample_id", sample_id)),
        "sample", issues,
    )
    processing_entries = _objects(repertoire.get("data_processing"))
    if not data_processing_id:
        named = [item for item in processing_entries if _processing_names_file(item, path)]
        processing_entries = named or processing_entries
    processing = _select_entry(processing_entries, (("data_processing_id", data_processing_id),),
                               "data processing", issues)
    sample_processing_id = sample_processing_id or _identifier(sample.get("sample_processing_id"))
    data_processing_id = data_processing_id or _identifier(processing.get("data_processing_id"))
    chain, chain_source = locus.upper(), "locus"
    if not chain:
        targets = {_identifier(target.get("pcr_target_locus")).upper()
                   for target in _objects(sample.get("pcr_target"))}
        targets.discard("")
        if gene_locus:
            chain, chain_source = gene_locus, "gene calls"
        elif len(targets) == 1:
            chain, chain_source = next(iter(targets)), "pcr_target_locus"
        else:
            chain, chain_source = "unknown", None
            issues.append("unknown locus")

    stem = _stem(path)
    sample_id = sample_id or _identifier(sample.get("sample_id"))
    if not sample_id and sample_processing_id:
        sample_id, sample_source = sample_processing_id, "sample_processing_id"
    elif not sample_id:
        sample_source = "repertoire_id" if repertoire_id else "filename"
        sample_id = repertoire_id or re.sub(
            r"(?:[._-](?:IG[HKL]|TR[ABDG]|reads?|umis?|consensus|clonotypes?))+$",
            "", stem, flags=re.IGNORECASE,
        ) or stem
    repertoire_id = repertoire_id or sample_id

    type_source = "TSV"
    rearrangement_type = _TYPES.get(kind.casefold())
    if kind and not rearrangement_type:
        issues.append(f"unrecognized rearrangement_type {kind!r}")
    if not rearrangement_type:
        declared_type = processing.get("rearrangement_type") or repertoire.get("rearrangement_type")
        rearrangement_type = _TYPES.get(_identifier(declared_type).casefold())
        type_source = "AIRR metadata"
    if not rearrangement_type:
        labels = {_TYPES[token] for token in re.split(r"[._-]", stem.casefold()) if token in _TYPES}
        if len(labels) == 1:
            rearrangement_type, type_source = next(iter(labels)), "filename"
        else:
            rearrangement_type = "umis" if stats["umi_count"] else "reads"
            type_source = "count fields" if rearrangement_type == "umis" else "default"
            issues.append("row granularity is uncertain")
    record = {
        "sample_id": sample_id, "repertoire_id": repertoire_id, "chain": chain,
        "filename": str(path), "rearrangement_type": rearrangement_type,
        "sample_processing_id": sample_processing_id or None,
        "data_processing_id": data_processing_id or None,
        "row_count": stats["row_count"], "count_fields": tuple(c for c in _COUNTS if stats[c]),
        "chain_source": chain_source, "sample_id_source": sample_source,
        "repertoire_id_source": repertoire_source, "rearrangement_type_source": type_source,
        "metadata_source": (
            metadata_filename.name.lower().removesuffix(".gz").rsplit(".", 1)[-1]
            if metadata_filename else None
        ),
        "metadata_filename": str(metadata_filename) if metadata_filename else None,
        "airr_info": info, "airr_repertoire": repertoire or None, "airr_sample": sample or None,
        "airr_data_processing": processing or None, "row_filters": (key,), "warnings": tuple(issues),
    }
    flattened = {}
    for field, value in repertoire.items():
        if field not in {"repertoire_id", "study", "subject", "sample", "data_processing"}:
            flattened[f"repertoire_{field}"] = value
    for prefix, value in (("study", repertoire.get("study")), ("subject", repertoire.get("subject")),
                          ("sample", sample), ("data_processing", processing)):
        if isinstance(value, dict):
            _flatten(value, prefix, flattened)
    for column, value in flattened.items():
        record.setdefault(column, value)
    return record


def scan_airr_dataset(folder, *, verbose=True, cpu=None):
    """Recursively inventory AIRR Rearrangement tables and print linked study descriptions.

    Returns a DataFrame with one row per sample, repertoire, locus, processing
    result, rearrangement type and source file. It includes flattened AIRR metadata,
    the original metadata objects, identifier provenance, warnings and the exact
    row filters used by :func:`prepare_airr_dataset`. Type inference from filenames
    or count fields is heuristic. Inspect `rearrangement_type_source` and
    `warnings` before preparing datasets with ambiguous input. Set `verbose=False`
    to hide progress and study descriptions. Set `cpu=1` for a sequential
    scan. By default, the worker count is limited by the number of candidates
    and available CPU cores.
    """
    folder = Path(folder).resolve()
    if not folder.is_dir():
        raise NotADirectoryError(folder)
    paths = sorted(path for path in folder.rglob("*") if path.is_file())
    metadata_paths = [
        path for path in paths if path.name != _PREPARATION_RECORD and path.name.lower().endswith(
            (".json", ".yaml", ".yml", ".json.gz", ".yaml.gz", ".yml.gz"),
        )
    ]
    tables = [
        path for path in paths if path.name.lower().endswith(
            (".tsv", ".txt", ".tsv.gz", ".txt.gz", ".tsv.bz2", ".txt.bz2", ".tsv.xz", ".txt.xz"),
        )
    ]
    if verbose:
        print(f"Scanning {folder}")
        print(f"Found {len(metadata_paths)} metadata candidates and {len(tables)} table candidates.")
    metadata, exported = _load_metadata(metadata_paths, verbose)
    workers = min(len(tables) or 1, os.cpu_count() or 1) if cpu is None else cpu
    inspections = run_parallel_calculation(
        _inspect_candidate, tables, "Scan AIRR tables", object_name="files",
        verbose=verbose, cpu=workers,
    )
    records = []
    for path, (stats, error) in zip(tables, inspections):
        if error is not None:
            warnings.warn(f"Could not inspect AIRR table candidate {path}: {error}", stacklevel=2)
        groups = {}
        for key, counts in stats.items():
            record = _inventory_record(path, key, counts, metadata)
            group_key = tuple(record[column] for column in (*_IDS, "chain", "rearrangement_type"))
            if group_key in groups:
                existing = groups[group_key]
                existing["row_count"] += record["row_count"]
                for field in ("count_fields", "row_filters", "warnings"):
                    existing[field] = tuple(dict.fromkeys((*existing[field], *record[field])))
                for field in ("chain_source", "sample_id_source", "repertoire_id_source",
                              "rearrangement_type_source"):
                    if record[field] != existing[field]:
                        existing[field] = "mixed"
            else:
                for column, value in exported.get(path, {}).items():
                    record.setdefault(column, value)
                groups[group_key] = record
        records.extend(groups.values())
    if verbose:
        populated = sum(bool(stats) for stats, _ in inspections)
        print(f"Found {len(records)} AIRR inventory entries in {populated} files with rearrangements.")
    frame = pd.DataFrame(records)
    return frame.reindex(columns=[*_INVENTORY_COLUMNS, *frame.columns.difference(_INVENTORY_COLUMNS)])


def _split_sources(inventory, staging, verbose):
    """Read each source once and spool the selected rows to disk."""
    sources = inventory.groupby("filename", sort=False)
    if verbose:
        print_progress_bar(0, sources.ngroups, "Split AIRR sources", "files")
    for done, (filename, rows) in enumerate(sources, 1):
        selection = {}
        for index, row in rows.iterrows():
            for key in row["row_filters"]:
                if key in selection:
                    raise ValueError(f"Overlapping AIRR inventory entries for {filename}")
                selection[key] = index
        written = Counter()
        with _open_clonoset_text(filename) as handle:
            for chunk in pd.read_csv(handle, chunksize=_CHUNK_SIZE, **_READ_OPTIONS):
                keys = _partition_keys(chunk)
                indexes = pd.Series(
                    [selection.get(key) for key in keys[list(_KEYS)].itertuples(index=False, name=None)],
                    index=chunk.index, dtype="Int64",
                )
                for index, subset in chunk.groupby(indexes, sort=False):
                    subset.to_csv(staging / f"{index}.part", mode="a", sep="\t",
                                  header=index not in written, index=False)
                    written[index] += len(subset)
        for index, expected in rows["row_count"].items():
            if written[index] != expected:
                raise ValueError(f"AIRR row counts changed in {filename}. Scan the dataset again.")
        if verbose:
            print_progress_bar(done, sources.ngroups, "Split AIRR sources", "files")


def _with_counts(table, kind):
    for column in _COUNTS:
        if column not in table:
            table[column] = pd.Series(pd.NA, index=table.index, dtype="Int64")
        else:
            counts = table[column].astype("string").str.strip().replace("", pd.NA)
            if not counts.dropna().str.fullmatch(r"[0-9]+(?:\.0+)?").all():
                raise ValueError(f"AIRR {column} values must be nonnegative integers")
            table[column] = counts.str.replace(r"\.0+$", "", regex=True).astype("Int64")
    if kind == "reads":
        no_read_count = table["duplicate_count"].isna() & table["consensus_count"].isna()
        table.loc[no_read_count, "duplicate_count"] = 1
    elif kind == "umis":
        # A UMI/consensus observation can also report how many reads support it.
        table["umi_count"] = table["umi_count"].fillna(1)
    return table


def _sequence_column(table, *columns):
    values = pd.Series(pd.NA, index=table.index, dtype="string")
    for column in columns:
        if column in table:
            values = values.fillna(table[column].astype("string").str.strip().replace("", pd.NA))
    return values


def _collapse(table):
    keys = pd.DataFrame(index=table.index)
    keys["junction"] = _sequence_column(table, "junction", "cdr3")
    keys["sequence"] = _sequence_column(table, "sequence").where(keys["junction"].isna())
    for column in ("v_call", "d_call", "j_call"):
        keys[column] = _sequence_column(table, column)
    known = keys[["junction", "sequence"]].notna().any(axis=1)
    keys["unidentified_row"] = pd.Series(table.index, index=table.index).where(~known)
    groups = keys.groupby(list(keys.columns), dropna=False, sort=False).ngroup()
    representatives = table.loc[~groups.duplicated()].copy()
    representatives.index = groups.loc[representatives.index]
    grouped = table.groupby(groups, sort=False)
    representatives[list(_COUNTS)] = grouped[list(_COUNTS)].sum(min_count=1)
    for column in ("cell_id", "clone_id"):
        if column in table:
            consistent = grouped[column].nunique(dropna=False).le(1)
            representatives[column] = representatives[column].where(consistent)
    return representatives.reset_index(drop=True)


def _airr_table(table, row):
    for column in _REQUIRED_AIRR:
        if column not in table:
            table[column] = pd.NA
    ids = table["sequence_id"].astype("string")
    missing = ids.isna() | ids.duplicated()
    used = set(ids.dropna())
    number = 1
    for index in ids.index[missing]:
        while f"repseq-{number}" in used:
            number += 1
        ids.loc[index] = f"repseq-{number}"
        number += 1
    table["sequence_id"] = ids
    for column in _IDS:
        table[column] = row[column]
    table["locus"] = row["chain"] if row["chain"] != "unknown" else pd.NA
    table["rearrangement_type"] = "clonotypes"
    return table[[*_REQUIRED_AIRR, *table.columns.drop(list(_REQUIRED_AIRR))]]


def _vdjtools_table(table, by_umi):
    # Choose a common count unit for each file when possible.
    counts = table["duplicate_count"].fillna(table["consensus_count"]).fillna(1)
    if by_umi and table["umi_count"].notna().all():
        counts = table["umi_count"]
    elif by_umi and table["umi_count"].notna().any():
        warnings.warn("Incomplete AIRR UMI counts. Using read counts for this clonoset.", stacklevel=3)
    total = counts.sum()
    return pd.DataFrame({
        "count": counts, "freq": counts / total if total else 0.0,
        "cdr3aa": _sequence_column(table, "junction_aa", "cdr3_aa"),
        "cdr3nt": _sequence_column(table, "junction", "cdr3"),
        "v": _sequence_column(table, "v_call"), "d": _sequence_column(table, "d_call"),
        "j": _sequence_column(table, "j_call"),
    })


def _output_name(row, vdjtools, gzip):
    sample, chain, repertoire = (quote(row[column], safe=" ") for column in
                                 ("sample_id", "chain", "repertoire_id"))
    basename = (f"vdjtools.{sample}.{chain}.tsv" if vdjtools
                else f"{sample}.{chain}.{repertoire}.airr.tsv")
    return basename + (".gz" if gzip else "")


def _output_metadata(groups, filenames, output_folder):
    records = []
    for rows, name in zip(groups, filenames):
        record = rows.iloc[0].drop(labels=["row_filters", "filename"]).to_dict()
        for column in rows.columns.difference(_INVENTORY_COLUMNS):
            values = rows[column].dropna()
            if not values.empty:
                record[column] = values.iloc[0]
        sources = tuple(dict.fromkeys(rows["filename"]))
        record["original_filename"] = sources[0] if len(sources) == 1 else sources
        record["source_rearrangement_types"] = tuple(dict.fromkeys(rows["rearrangement_type"]))
        record["filename"] = str(output_folder / name)
        record["rearrangement_type"] = "clonotypes"
        record["rearrangement_type_source"] = "preparation"
        record["warnings"] = tuple(dict.fromkeys(
            issue for issues in rows["warnings"] for issue in issues
        ))
        records.append(record)
    frame = pd.DataFrame(records)
    common = [column for column in _INVENTORY_COLUMNS if column != "row_filters"]
    extra = ["original_filename", "source_rearrangement_types"]
    return frame.reindex(columns=[*common, *extra, *frame.columns.difference([*common, *extra])])


def _airr_metadata_document(inventory, metadata, filenames):
    repertoires = {}
    for _, row in inventory.iterrows():
        original = row["airr_repertoire"] or {}
        repertoire_id = row["repertoire_id"]
        repertoire = repertoires.setdefault(repertoire_id, {"repertoire_id": repertoire_id})
        for field, value in original.items():
            if field not in {"sample", "data_processing"}:
                repertoire.setdefault(field, value)
        for field in ("sample", "data_processing"):
            entries = repertoire.setdefault(field, [])
            for entry in _objects(original.get(field)):
                if entry not in entries:
                    entries.append(entry)
        sample = row["airr_sample"] or {"sample_id": row["sample_id"]}
        if not row["airr_sample"] and pd.notna(row["sample_processing_id"]):
            sample["sample_processing_id"] = row["sample_processing_id"]
        if sample not in repertoire["sample"]:
            repertoire["sample"].append(sample)
        processing_id = row["data_processing_id"]
        if pd.notna(processing_id) and not any(
            _identifier(entry.get("data_processing_id")) == processing_id
            for entry in repertoire["data_processing"]
        ):
            repertoire["data_processing"].append({"data_processing_id": processing_id})
    file_metadata = metadata.assign(filename=filenames)
    document = {
        "Repertoire": list(repertoires.values()),
        "repseq_clonosets": json.loads(file_metadata.to_json(orient="records", date_format="iso")),
    }
    infos = inventory["airr_info"].dropna().tolist()
    if infos and all(info == infos[0] for info in infos):
        document["Info"] = infos[0]
    return document


def _vdjtools_export_metadata(metadata, filenames):
    source_metadata = metadata.drop(columns="filename").rename(
        columns={"original_filename": "filename"},
    )
    return _new_vdjtools_metadata(source_metadata, filenames)


def _file_state(path, *, source=False):
    info = path.stat()
    if not S_ISREG(info.st_mode):
        raise ValueError(f"Expected a regular file: {path}")
    # Publishing with a hard link changes ctime, so only check it for inputs.
    state = [info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns]
    if source:
        state.append(info.st_ctime_ns)
    return state


def _read_preparation_record(folder, request, output_names, clonoset_count):
    try:
        record = json.loads((folder / _PREPARATION_RECORD).read_text(encoding="utf-8"))
        if record["request"] != request:
            return None
        if record["outputs"] != {name: _file_state(folder / name) for name in output_names}:
            return None
        rows = record["clonosets"]
        if _valid_output_counts(rows, clonoset_count):
            return rows
    except (OSError, KeyError, TypeError, ValueError):
        return None
    return None


def _set_output_counts(metadata, rows):
    for index, (count, fields) in enumerate(rows):
        metadata.loc[index, "row_count"] = count
        metadata.at[index, "count_fields"] = tuple(fields)


def _valid_output_counts(rows, expected_count):
    return len(rows) == expected_count and all(
        isinstance(count, int) and count >= 0 and
        isinstance(fields, list) and all(field in _COUNTS for field in fields)
        for count, fields in rows
    )


def _preparation_record(request, folder, output_names, completed):
    return {
        "request": request,
        "outputs": {name: _file_state(folder / name) for name in output_names},
        "clonosets": completed,
    }


def _read_legacy_preparation(folder, request, inventory, metadata, filenames, metadata_name):
    """Match an export made before the preparation record was introduced."""
    try:
        text = (folder / metadata_name).read_text(encoding="utf-8")
        if metadata_name == "metadata.json":
            saved = json.loads(text)
            completed = [(row["row_count"], row["count_fields"]) for row in saved["repseq_clonosets"]]
        else:
            saved = pd.read_csv(StringIO(text), sep="\t", dtype=str, keep_default_na=False)
            completed = [
                (int(count), [field for field in _COUNTS if repr(field) in fields])
                for count, fields in zip(saved["row_count"], saved["count_fields"])
            ]
            # Legacy VDJtools metadata did not identify the selected count unit.
            if any("umi_count" in fields for _, fields in completed):
                return None
        if not _valid_output_counts(completed, len(filenames)):
            return None
        _set_output_counts(metadata, completed)
        if metadata_name == "metadata.json":
            expected = _airr_metadata_document(inventory, metadata, filenames)
            if saved != json.loads(json.dumps(expected, default=str)):
                return None
        elif text != _vdjtools_export_metadata(metadata, filenames).to_csv(sep="\t", index=False):
            return None

        record = _preparation_record(request, folder, [*filenames, metadata_name], completed)
        earliest_output = min(state[3] for state in record["outputs"].values())
        if any(_file_state(Path(name), source=True) != state or state[3] > earliest_output
               for name, state in request["sources"].items()):
            return None
        return record
    except (OSError, KeyError, TypeError, ValueError):
        return None


def prepare_airr_dataset(
    airr_dataset_df, output_folder, *, gzip=False, vdjtools=False, by_umi=True, verbose=True,
):
    """Write one clonotype table per sample, locus and repertoire from a scan.

    The destination must be empty or absent for a new export. If the inventory,
    settings, source files and completed outputs match a previous preparation,
    return the same output inventory without reading rearrangements or rewriting
    files. Older exports can be reused when their metadata and output files
    match. Set `verbose=False` to hide progress messages. When different processing
    results would share a filename, select one result in the inventory before exporting.
    VDJtools filenames also require unique sample and locus combinations.

    Reads and UMIs are collapsed by junction nucleotide sequence and exact V/D/J
    calls, with CDR3 or full sequence as a fallback. Rows without a nucleotide
    sequence stay separate. AIRR count fields are summed independently. Missing
    read counts on read rows and missing UMI counts on UMI rows each contribute
    one observation. Select one source when multiple inputs count the same observations.
    Already collapsed input is kept at its existing granularity.

    Set `gzip=True` to gzip the sequence tables. With `vdjtools=True`, export
    seven VDJtools columns and `metadata.txt`. Use UMIs when counts are available
    for the whole clonoset and `by_umi=True`, otherwise use reads. AIRR output
    includes a rescannable `metadata.json`. Returns one row per output file with
    absolute filenames, metadata and the number of output clonotypes.
    """
    missing = set(_INVENTORY_COLUMNS).difference(airr_dataset_df.columns)
    if missing:
        raise ValueError(f"Expected an AIRR scan inventory. Missing columns: {', '.join(sorted(missing))}")
    output_folder = Path(output_folder).resolve()
    output_folder.mkdir(parents=True, exist_ok=True)
    nonempty = any(output_folder.iterdir())
    record_path = output_folder / _PREPARATION_RECORD
    metadata_name = "metadata.txt" if vdjtools else "metadata.json"
    if nonempty and not (record_path.exists() or (output_folder / metadata_name).is_file()):
        raise FileExistsError(f"AIRR output folder must be empty: {output_folder}")

    inventory = airr_dataset_df.reset_index(drop=True)
    groups = [rows for _, rows in inventory.groupby([*_IDS, "chain"], dropna=False, sort=False)]
    filenames = []
    for rows in groups:
        row = rows.iloc[0]
        kinds = set(rows["rearrangement_type"])
        if kinds.difference(_TYPES.values()):
            raise ValueError(f"Unrecognized AIRR rearrangement types: {kinds}")
        if "clonotypes" in kinds and len(kinds) > 1:
            raise ValueError(f"Select either clonotypes or reads/UMIs for {row['sample_id']} {row['chain']}")
        filenames.append(_output_name(row, vdjtools, gzip))
    conflicts = [name for name, count in Counter(filenames).items() if count > 1]
    if conflicts:
        raise ValueError(f"AIRR output filenames would collide: {', '.join(conflicts)}")

    metadata = _output_metadata(groups, filenames, output_folder)
    output_names = [*filenames, metadata_name]
    sources = {str(name): _file_state(Path(name), source=True) for name in inventory["filename"].unique()}
    inventory_json = inventory.to_json(
        orient="split", date_format="iso", date_unit="ns", double_precision=15, default_handler=str,
    )
    request = {
        "version": _PREPARATION_VERSION,
        "inventory": sha256(inventory_json.encode("utf-8")).hexdigest(),
        "sources": sources,
        "options": [bool(gzip), bool(vdjtools), bool(by_umi)],
    }
    if nonempty:
        if record_path.exists():
            completed = _read_preparation_record(output_folder, request, output_names, len(filenames))
        else:
            legacy = _read_legacy_preparation(
                output_folder, request, inventory, metadata, filenames, metadata_name,
            )
            completed = None if legacy is None else legacy["clonosets"]
            if legacy is not None:
                with TemporaryDirectory(dir=output_folder) as directory:
                    staged_record = Path(directory) / _PREPARATION_RECORD
                    staged_record.write_text(json.dumps(legacy), encoding="utf-8")
                    try:
                        os.link(staged_record, record_path)
                    except FileExistsError:
                        completed = _read_preparation_record(
                            output_folder, request, output_names, len(filenames),
                        )
        if completed is None:
            raise FileExistsError(
                f"AIRR output folder must be empty for a new export. "
                f"The previous preparation does not match the current input or outputs: {output_folder}"
            )
        _set_output_counts(metadata, completed)
        if verbose:
            print(f"AIRR preparation was already run. Using {len(filenames)} existing clonosets in {output_folder}.")
        return metadata

    if verbose:
        format_name = "VDJtools" if vdjtools else "AIRR"
        print(f"Preparing {len(filenames)} {format_name} clonosets from {len(sources)} files in {output_folder}.")
    with TemporaryDirectory(dir=output_folder) as directory:
        staging = Path(directory)
        _split_sources(inventory, staging, verbose)
        completed = []
        if verbose:
            print_progress_bar(0, len(filenames), "Write clonosets", "files")
        for rows, name in zip(groups, filenames):
            tables = [
                _with_counts(pd.read_csv(staging / f"{source}.part", **_READ_OPTIONS), kind)
                for source, kind in rows["rearrangement_type"].items()
            ]
            table = pd.concat(tables, ignore_index=True)
            if rows.iloc[0]["rearrangement_type"] != "clonotypes":
                table = _collapse(table)
            completed.append((len(table), [column for column in _COUNTS if table[column].notna().any()]))
            table = _vdjtools_table(table, by_umi) if vdjtools else _airr_table(table, rows.iloc[0])
            table.to_csv(staging / name, sep="\t", index=False)
            if verbose:
                print_progress_bar(len(completed), len(filenames), "Write clonosets", "files")
        _set_output_counts(metadata, completed)
        if vdjtools:
            _vdjtools_export_metadata(metadata, filenames).to_csv(
                staging / metadata_name, sep="\t", index=False,
            )
        else:
            document = _airr_metadata_document(inventory, metadata, filenames)
            (staging / metadata_name).write_text(
                json.dumps(document, indent=2, ensure_ascii=False, default=str), encoding="utf-8",
            )
        if any(_file_state(Path(name), source=True) != state for name, state in sources.items()):
            raise ValueError("An AIRR source file changed during preparation. Scan the dataset again.")
        record = _preparation_record(request, staging, output_names, completed)
        (staging / _PREPARATION_RECORD).write_text(json.dumps(record), encoding="utf-8")
        published = []
        try:
            for name in [*output_names, _PREPARATION_RECORD]:
                destination = output_folder / name
                os.link(staging / name, destination)
                published.append(destination)
        except BaseException:
            for destination in published:
                destination.unlink()
            raise
    if verbose:
        print(f"Saved {len(filenames)} clonosets and {metadata_name} in {output_folder}.")
    return metadata

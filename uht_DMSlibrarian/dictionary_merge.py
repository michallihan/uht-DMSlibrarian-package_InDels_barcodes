"""
Utilities for merging two completed dictionary outputs.
"""

import csv
import os
import re
import shutil
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

from . import sensitive_variant_pipeline


CLUSTER_RE = re.compile(r"^(cluster_)(\d+)(.*)$")


def _parse_cluster_name(name: str) -> Optional[Tuple[str, int, str]]:
    match = CLUSTER_RE.match(name)
    if not match:
        return None
    prefix, number, suffix = match.groups()
    return prefix, int(number), suffix


def _rename_cluster_name(name: str, offset: int) -> str:
    parsed = _parse_cluster_name(name)
    if parsed is None:
        raise ValueError(f"Unsupported cluster-style name: {name}")
    prefix, number, suffix = parsed
    return f"{prefix}{number + offset}{suffix}"


def _list_cluster_stems(consensus_dir: str) -> List[str]:
    stems: List[str] = []
    for file_name in sorted(os.listdir(consensus_dir)):
        if file_name.startswith(".") or not file_name.endswith("_consensus.fasta"):
            continue
        stem = Path(file_name).stem
        if _parse_cluster_name(stem) is None:
            raise ValueError(f"Unexpected consensus filename: {file_name}")
        stems.append(stem)
    return stems


def _list_variant_stems(variants_dir: str) -> List[str]:
    stems: List[str] = []
    for file_name in sorted(os.listdir(variants_dir)):
        if file_name.startswith(".") or not file_name.endswith(".vcf"):
            continue
        stem = Path(file_name).stem
        if _parse_cluster_name(stem) is None:
            raise ValueError(f"Unexpected variant filename: {file_name}")
        stems.append(stem)
    return stems


def _max_cluster_number(cluster_stems: Iterable[str]) -> int:
    max_number = 0
    for stem in cluster_stems:
        parsed = _parse_cluster_name(stem)
        if parsed is None:
            continue
        max_number = max(max_number, parsed[1])
    return max_number


def _copy_consensus_files(src_dir: str, dst_dir: str, rename_map: Dict[str, str]) -> None:
    for file_name in sorted(os.listdir(src_dir)):
        if file_name.startswith(".") or not file_name.endswith("_consensus.fasta"):
            continue
        src_path = os.path.join(src_dir, file_name)
        stem = Path(file_name).stem
        dst_stem = rename_map.get(stem, stem)
        dst_path = os.path.join(dst_dir, f"{dst_stem}.fasta")
        shutil.copy2(src_path, dst_path)


def _copy_variant_files(src_dir: str, dst_dir: str, rename_map: Dict[str, str]) -> None:
    for file_name in sorted(os.listdir(src_dir)):
        if file_name.startswith(".") or not file_name.endswith(".vcf"):
            continue
        src_path = os.path.join(src_dir, file_name)
        stem = Path(file_name).stem
        dst_stem = rename_map.get(stem, stem)
        dst_path = os.path.join(dst_dir, f"{dst_stem}.vcf")
        shutil.copy2(src_path, dst_path)


def _discover_csv_files(input_dir: str) -> Set[str]:
    csv_files: Set[str] = set()
    for file_name in os.listdir(input_dir):
        if file_name.startswith(".") or not file_name.endswith(".csv"):
            continue
        csv_files.add(file_name)
    return csv_files


def _rewrite_row_cluster_ids(row: Dict[str, str], rename_map: Dict[str, str]) -> Dict[str, str]:
    updated = dict(row)
    for field_name in ("name", "cluster_name"):
        value = updated.get(field_name)
        if value in rename_map:
            updated[field_name] = rename_map[value]
    return updated


def _merge_csv_pair(
    left_path: Optional[str],
    right_path: Optional[str],
    output_path: str,
    left_rename_map: Dict[str, str],
    right_rename_map: Dict[str, str],
) -> None:
    header: Optional[List[str]] = None

    def _collect_rows(path: str, rename_map: Dict[str, str]) -> Tuple[List[str], List[Dict[str, str]]]:
        with open(path, "r", newline="") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None:
                raise ValueError(f"CSV file has no header: {path}")
            rows = [_rewrite_row_cluster_ids(row, rename_map) for row in reader]
            return list(reader.fieldnames), rows

    left_rows: List[Dict[str, str]] = []
    right_rows: List[Dict[str, str]] = []

    if left_path:
        header, left_rows = _collect_rows(left_path, left_rename_map)
    if right_path:
        right_header, right_rows = _collect_rows(right_path, right_rename_map)
        if header is None:
            header = right_header
        elif header != right_header:
            raise ValueError(
                f"CSV headers do not match for merge: {left_path} vs {right_path}"
            )

    if header is None:
        return

    with open(output_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        for row in left_rows:
            writer.writerow(row)
        for row in right_rows:
            writer.writerow(row)


def merge_dictionary_outputs(input_dir_a: str, input_dir_b: str, output_dir: str) -> bool:
    """
    Merge two completed dictionary outputs into a new output directory.

    Expected structure in each input directory:
    - consensus/
    - variants/
    - combined_variants.vcf
    - optional CSV outputs from the analysis step
    """
    try:
        dir_a = os.path.abspath(input_dir_a)
        dir_b = os.path.abspath(input_dir_b)
        out_dir = os.path.abspath(output_dir)

        if dir_a == dir_b:
            print("ERROR: Input directories must be different")
            return False

        for label, path in (("input_dir_a", dir_a), ("input_dir_b", dir_b)):
            if not os.path.isdir(path):
                print(f"ERROR: {label} is not a directory: {path}")
                return False
            consensus_dir = os.path.join(path, "consensus")
            variants_dir = os.path.join(path, "variants")
            combined_vcf = os.path.join(path, "combined_variants.vcf")
            if not os.path.isdir(consensus_dir):
                print(f"ERROR: Missing consensus directory in {path}")
                return False
            if not os.path.isdir(variants_dir):
                print(f"ERROR: Missing variants directory in {path}")
                return False
            if not os.path.exists(combined_vcf):
                print(f"ERROR: Missing combined_variants.vcf in {path}")
                return False

        if os.path.exists(out_dir):
            existing = [name for name in os.listdir(out_dir) if not name.startswith(".")]
            if existing:
                print(f"ERROR: Output directory already exists and is not empty: {out_dir}")
                return False
        else:
            os.makedirs(out_dir, exist_ok=True)

        a_consensus_stems = _list_cluster_stems(os.path.join(dir_a, "consensus"))
        b_consensus_stems = _list_cluster_stems(os.path.join(dir_b, "consensus"))
        a_variant_stems = _list_variant_stems(os.path.join(dir_a, "variants"))
        b_variant_stems = _list_variant_stems(os.path.join(dir_b, "variants"))

        if not a_consensus_stems:
            print(f"ERROR: No consensus FASTA files found in {os.path.join(dir_a, 'consensus')}")
            return False
        if not b_consensus_stems:
            print(f"ERROR: No consensus FASTA files found in {os.path.join(dir_b, 'consensus')}")
            return False
        if set(a_consensus_stems) != set(a_variant_stems):
            print(f"ERROR: consensus/ and variants/ do not contain the same cluster set in {dir_a}")
            return False
        if set(b_consensus_stems) != set(b_variant_stems):
            print(f"ERROR: consensus/ and variants/ do not contain the same cluster set in {dir_b}")
            return False

        if len(a_consensus_stems) >= len(b_consensus_stems):
            primary_dir, primary_stems = dir_a, a_consensus_stems
            secondary_dir, secondary_stems = dir_b, b_consensus_stems
        else:
            primary_dir, primary_stems = dir_b, b_consensus_stems
            secondary_dir, secondary_stems = dir_a, a_consensus_stems

        primary_max_cluster = _max_cluster_number(primary_stems)
        secondary_rename_map = {
            stem: _rename_cluster_name(stem, primary_max_cluster)
            for stem in secondary_stems
        }

        primary_renamed: Set[str] = set(primary_stems)
        secondary_renamed = set(secondary_rename_map.values())
        collisions = primary_renamed & secondary_renamed
        if collisions:
            print(f"ERROR: Cluster renumbering still produced collisions: {sorted(collisions)[:5]}")
            return False

        output_consensus_dir = os.path.join(out_dir, "consensus")
        output_variants_dir = os.path.join(out_dir, "variants")
        os.makedirs(output_consensus_dir, exist_ok=True)
        os.makedirs(output_variants_dir, exist_ok=True)

        print(f"Merging dictionaries into: {out_dir}")
        print(f"Keeping numbering from larger dictionary: {primary_dir} ({len(primary_stems)} consensus)")
        print(f"Renumbering smaller dictionary: {secondary_dir} ({len(secondary_stems)} consensus)")
        print(f"Cluster offset for renumbered dictionary: +{primary_max_cluster}")

        _copy_consensus_files(
            os.path.join(primary_dir, "consensus"),
            output_consensus_dir,
            rename_map={},
        )
        _copy_consensus_files(
            os.path.join(secondary_dir, "consensus"),
            output_consensus_dir,
            rename_map=secondary_rename_map,
        )

        _copy_variant_files(
            os.path.join(primary_dir, "variants"),
            output_variants_dir,
            rename_map={},
        )
        _copy_variant_files(
            os.path.join(secondary_dir, "variants"),
            output_variants_dir,
            rename_map=secondary_rename_map,
        )

        combined_vcf_path = os.path.join(out_dir, "combined_variants.vcf")
        if not sensitive_variant_pipeline.combine_vcf_files(output_variants_dir, combined_vcf_path):
            print("ERROR: Failed to rebuild merged combined_variants.vcf")
            return False

        csv_names = sorted(_discover_csv_files(dir_a) | _discover_csv_files(dir_b))
        for csv_name in csv_names:
            left_path = os.path.join(dir_a, csv_name) if os.path.exists(os.path.join(dir_a, csv_name)) else None
            right_path = os.path.join(dir_b, csv_name) if os.path.exists(os.path.join(dir_b, csv_name)) else None

            left_map = secondary_rename_map if dir_a == secondary_dir else {}
            right_map = secondary_rename_map if dir_b == secondary_dir else {}

            _merge_csv_pair(
                left_path=left_path,
                right_path=right_path,
                output_path=os.path.join(out_dir, csv_name),
                left_rename_map=left_map,
                right_rename_map=right_map,
            )
            print(f"Merged CSV: {csv_name}")

        print(f"Merged consensus directory: {output_consensus_dir}")
        print(f"Merged variants directory: {output_variants_dir}")
        print(f"Merged combined VCF: {combined_vcf_path}")
        return True

    except Exception as exc:
        print(f"ERROR: Failed to merge dictionaries: {exc}")
        return False

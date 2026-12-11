#!/usr/bin/env python3
"""
Convert combined VCF to detailed CSV with mutations, consensus sequences, and analysis.
Uses streaming approach with progress bar for big datasets.

Supports multi-reference mode: when REFERENCE_ID is present in VCF, uses the correct
reference sequence for each cluster's AA translation.

Generates two output files:
1. Cluster-level CSV (one row per cluster):
   - name, reference_id, reference_length, consensus_protein, mutations, mutation_count,
   - dna_mutations, dna_variant_count, synonymous_count, hamming_distance, event_distance,
   - premature_stop, stop_position, indelsyn, consensus_dna

2. Mutation-level CSV (one row per AA mutation, suffix: _mutations.csv):
   - cluster_name, reference_id, aa_position, ref_aa, alt_aa, mutation,
   - codon_position, ref_codon, alt_codon, mutation_type
"""

import os
import sys
import argparse
import csv
import time
from typing import Dict, List, Optional, Tuple, Set
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from collections import defaultdict

# Import ReferenceManager for multi-reference support
try:
    from .reference_manager import ReferenceManager
except ImportError:
    ReferenceManager = None


class ValidationError(Exception):
    """Raised when input validation fails."""
    pass


def validate_vcf_file(vcf_file: str) -> Tuple[int, Set[str], Set[str], int]:
    """
    Validate VCF file format and extract metadata.

    Returns:
        Tuple of (variant_count, reference_ids set, cluster_names set, entries_without_cluster)

    Raises:
        ValidationError if file is invalid
    """
    if not os.path.exists(vcf_file):
        raise ValidationError(f"VCF file not found: {vcf_file}")

    if os.path.getsize(vcf_file) == 0:
        raise ValidationError(f"VCF file is empty: {vcf_file}")

    variant_count = 0
    reference_ids = set()
    cluster_names = set()
    entries_without_cluster = 0
    has_header = False

    with open(vcf_file, 'r') as f:
        for line_num, line in enumerate(f, 1):
            if line.startswith('##'):
                continue
            elif line.startswith('#CHROM'):
                has_header = True
                continue
            elif line.startswith('#'):
                continue
            else:
                # Data line
                parts = line.strip().split('\t')
                if len(parts) < 8:
                    raise ValidationError(
                        f"VCF line {line_num}: Expected at least 8 columns, got {len(parts)}"
                    )

                # Extract reference ID and cluster name from INFO field
                info = parts[7]
                has_cluster = False
                for item in info.split(';'):
                    if item.startswith('REFERENCE_ID='):
                        reference_ids.add(item.split('=')[1])
                    elif item.startswith('CLUSTER='):
                        cluster_names.add(item.split('=')[1])
                        has_cluster = True

                if not has_cluster:
                    entries_without_cluster += 1

                variant_count += 1

    if not has_header:
        raise ValidationError("VCF file missing #CHROM header line")

    return variant_count, reference_ids, cluster_names, entries_without_cluster


def validate_references(ref_sequences: Dict[str, str], vcf_reference_ids: Set[str]) -> List[str]:
    """
    Validate that VCF reference IDs exist in the reference file.

    Returns:
        List of warning messages (empty if all valid)
    """
    warnings = []
    available_refs = set(ref_sequences.keys())

    missing_refs = vcf_reference_ids - available_refs
    if missing_refs:
        warnings.append(
            f"WARNING: VCF contains {len(missing_refs)} reference ID(s) not in reference file: "
            f"{', '.join(sorted(missing_refs)[:5])}{'...' if len(missing_refs) > 5 else ''}"
        )

    unused_refs = available_refs - vcf_reference_ids
    if unused_refs and len(vcf_reference_ids) > 0:
        warnings.append(
            f"INFO: {len(unused_refs)} reference(s) in file not used by any cluster: "
            f"{', '.join(sorted(unused_refs)[:5])}{'...' if len(unused_refs) > 5 else ''}"
        )

    return warnings


def get_codon_at_position(dna_seq: str, aa_pos: int) -> str:
    """Get the codon at a given amino acid position (1-based)."""
    start = (aa_pos - 1) * 3
    if start + 3 <= len(dna_seq):
        return dna_seq[start:start + 3]
    return "XXX"

def translate_codon(codon: str) -> str:
    """Translate a single codon to one-letter amino acid; returns X if invalid."""
    if not codon or len(codon) != 3 or any(c not in 'ATCG' for c in codon.upper()):
        return 'X'
    try:
        return str(Seq(codon.upper()).translate())[0]
    except Exception:
        return 'X'


def _variants_to_edits(reference_seq: str, variants: List[dict]) -> List[Tuple[int, int, str]]:
    """Convert variant dicts to sorted non-overlapping (start0, end0, replacement) reference edits."""
    reference_seq = str(reference_seq)
    edits: List[Tuple[int, int, str]] = []
    for variant in variants:
        pos = int(variant['pos'])
        ref = variant['ref']
        alt = variant['alt']
        start = pos - 1
        if start < 0 or not ref or reference_seq[start:start + len(ref)] != ref:
            print(f"Warning: Reference mismatch at position {pos}: expected {ref}, "
                  f"found {reference_seq[max(0, start):max(0, start) + len(ref)]}")
            continue
        if len(ref) == len(alt):
            edits.append((start, start + len(ref), alt))
        elif len(ref) > len(alt):
            n = len(ref) - len(alt)
            if len(alt) == 1 and ref[0] == alt[0]:
                edits.append((pos, pos + n, ''))
            elif len(alt) == 1 and start == 0 and ref[-1] == alt[0]:
                edits.append((0, n, ''))
            else:
                edits.append((start, start + len(ref), alt))
        else:
            if len(ref) == 1 and alt[0] == ref[0]:
                edits.append((pos, pos, alt[1:]))
            elif len(ref) == 1 and start == 0 and alt[-1] == ref[0]:
                edits.append((0, 0, alt[:-1]))
            else:
                edits.append((start, start + len(ref), alt))
    return sorted(edits, key=lambda e: (e[0], e[1] - e[0]))


def build_ref_to_consensus_map(reference_seq: str, variants: List[dict]) -> Dict[int, Optional[int]]:
    """
    Build 1-based mapping from reference DNA positions to consensus DNA positions.
    Deleted reference positions map to None.
    """
    reference_seq = str(reference_seq)
    ref_len = len(reference_seq)
    ref_to_cons: Dict[int, Optional[int]] = {}

    ref_cursor = 0
    cons_cursor = 0
    for start0, end0, repl in _variants_to_edits(reference_seq, variants):
        if start0 < ref_cursor:
            continue
        while ref_cursor < start0 and ref_cursor < ref_len:
            ref_to_cons[ref_cursor + 1] = cons_cursor + 1
            ref_cursor += 1
            cons_cursor += 1

        ref_span = end0 - start0
        repl_span = len(repl)
        shared = min(ref_span, repl_span)
        for i in range(shared):
            if start0 + i < ref_len:
                ref_to_cons[start0 + i + 1] = cons_cursor + i + 1
        for i in range(shared, ref_span):
            if start0 + i < ref_len:
                ref_to_cons[start0 + i + 1] = None

        ref_cursor = end0
        cons_cursor += repl_span

    while ref_cursor < ref_len:
        ref_to_cons[ref_cursor + 1] = cons_cursor + 1
        ref_cursor += 1
        cons_cursor += 1

    return ref_to_cons


def get_consensus_codon_for_reference_aa(consensus_dna: str, ref_to_cons_map: Dict[int, Optional[int]], aa_pos: int) -> str:
    """Return the consensus codon corresponding to a reference AA position."""
    start = (aa_pos - 1) * 3 + 1
    nts = []
    for rp in (start, start + 1, start + 2):
        cp = ref_to_cons_map.get(rp)
        if cp is None or cp < 1 or cp > len(consensus_dna):
            return ''
        nts.append(consensus_dna[cp - 1])
    return ''.join(nts)

def translate_dna_to_protein(dna_seq):
    """Translate DNA sequence to protein sequence."""
    try:
        # Remove any non-standard characters and ensure length is multiple of 3
        clean_seq = ''.join(c for c in dna_seq.upper() if c in 'ATCG')
        if len(clean_seq) % 3 != 0:
            # Pad with N's to make it divisible by 3
            clean_seq += 'N' * (3 - len(clean_seq) % 3)
        
        # Translate
        protein_seq = str(Seq(clean_seq).translate())
        return protein_seq
    except Exception as e:
        print(f"Translation error: {e}")
        return ""

def get_amino_acid_position(dna_pos):
    """Convert DNA position to amino acid position (1-based)."""
    return (dna_pos - 1) // 3 + 1

def format_mutation_amino_acid(ref_aa, pos_aa, alt_aa):
    """Format mutation in amino acid notation (e.g., T241A)."""
    return f"{ref_aa}{pos_aa}{alt_aa}"

def has_premature_stop(protein_seq):
    """Check if protein sequence has premature stop codons."""
    # Look for stop codons (*) before the end
    stop_pos = protein_seq.find('*')
    if stop_pos != -1 and stop_pos < len(protein_seq) - 1:
        return True
    return False

def has_indels(dna_seq, reference_seq):
    """Check if sequence has insertions or deletions compared to reference."""
    return len(dna_seq) != len(reference_seq)

def calculate_hamming_distance(seq1, seq2):
    """Calculate Hamming distance between two sequences."""
    if len(seq1) != len(seq2):
        return -1  # Different lengths
    return sum(c1 != c2 for c1, c2 in zip(seq1, seq2))


def _variant_is_complex_indel(ref_nt: str, alt_nt: str) -> bool:
    """Return True if a variant is not a simple SNV."""
    return len(ref_nt) != 1 or len(alt_nt) != 1


def _variant_is_frameshifting(ref_nt: str, alt_nt: str) -> bool:
    """Frameshift if net coding length change is not divisible by 3."""
    return (len(alt_nt) - len(ref_nt)) % 3 != 0


def _protein_diff_segments(reference_protein: str, alt_protein: str):
    """
    Return differing protein segments as (start_aa, ref_segment, alt_segment).
    start_aa is 1-based index of the first differing position in reference space.
    """
    i = 0
    min_len = min(len(reference_protein), len(alt_protein))
    while i < min_len and reference_protein[i] == alt_protein[i]:
        i += 1

    if i == len(reference_protein) and i == len(alt_protein):
        return None

    j = 0
    rem_ref = len(reference_protein) - i
    rem_alt = len(alt_protein) - i
    while j < rem_ref and j < rem_alt:
        if reference_protein[len(reference_protein) - 1 - j] != alt_protein[len(alt_protein) - 1 - j]:
            break
        j += 1

    ref_seg = reference_protein[i:len(reference_protein) - j if j > 0 else len(reference_protein)]
    alt_seg = alt_protein[i:len(alt_protein) - j if j > 0 else len(alt_protein)]
    return (i + 1, ref_seg, alt_seg)




def _inframe_event_points(reference_protein: str, alt_protein: str) -> int:
    """Event-distance contribution for in-frame indel-like AA change."""
    diff = _protein_diff_segments(reference_protein, alt_protein)
    if diff is None:
        return 0
    _, ref_seg, alt_seg = diff
    return max(len(ref_seg), len(alt_seg))

def format_inframe_indel_amino_acid(reference_protein: str, alt_protein: str) -> str:
    """
    Format in-frame indel-like protein change using compact notation:
      - T241insAT
      - S68insSP
      - T241del
      - AT241del
      - AT241delG
    """
    diff = _protein_diff_segments(reference_protein, alt_protein)
    if diff is None:
        return ''
    start_aa, ref_seg, alt_seg = diff

    # Pure insertion between residues: anchor on preceding AA (if available).
    if len(ref_seg) == 0:
        anchor_idx = start_aa - 1
        if anchor_idx <= 0 or anchor_idx > len(reference_protein):
            return f"ins{start_aa}{alt_seg}"
        anchor_aa = reference_protein[anchor_idx - 1]
        return f"{anchor_aa}{anchor_idx}ins{anchor_aa}{alt_seg}"

    end_aa = start_aa + len(ref_seg) - 1
    if len(alt_seg) == 0:
        return f"{ref_seg}{end_aa}del"
    if len(alt_seg) > len(ref_seg):
        return f"{ref_seg}{end_aa}ins{alt_seg}"
    if len(alt_seg) < len(ref_seg):
        return f"{ref_seg}{end_aa}del{alt_seg}"
    return f"{ref_seg}{end_aa}{alt_seg}"

def parse_vcf_combined_streaming(vcf_file):
    """
    Parse the combined VCF file and group variants by cluster using streaming approach.

    Returns:
        Tuple of (cluster_variants dict, cluster_reference_ids dict, cluster_barcode_ids dict, absent_clusters set)
        - cluster_variants: {cluster_name: [{'pos': int, 'ref': str, 'alt': str}, ...]}
        - cluster_reference_ids: {cluster_name: reference_id or None}
        - cluster_barcode_ids: {cluster_name: barcode_id or None}
        - absent_clusters: set of cluster_names marked GENE_ABSENT=true
    """
    cluster_variants = defaultdict(list)
    cluster_reference_ids = {}  # cluster_name -> reference_id
    cluster_barcode_ids = {}   # cluster_name -> barcode_id
    absent_clusters = set()    # consensuses that do not contain the gene

    # First pass: count total lines for progress bar
    print("Counting variants for progress bar...")
    total_lines = 0
    with open(vcf_file, 'r') as f:
        for line in f:
            if not line.startswith('#'):
                total_lines += 1

    print(f"Processing {total_lines:,} variants...")

    # Second pass: process variants with progress bar
    processed = 0
    start_time = time.time()

    with open(vcf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue

            parts = line.strip().split('\t')
            if len(parts) < 8:
                continue

            chrom = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4]
            info = parts[7]

            # Extract cluster name, reference ID, barcode ID, WT and GENE_ABSENT flags from INFO field
            cluster_name = None
            reference_id = None
            barcode_id = None
            is_wt = False
            is_absent = False
            for info_item in info.split(';'):
                if info_item.startswith('CLUSTER='):
                    cluster_name = info_item.split('=')[1]
                elif info_item.startswith('REFERENCE_ID='):
                    reference_id = info_item.split('=')[1]
                elif info_item.startswith('BARCODE_ID='):
                    barcode_id = info_item.split('=')[1]
                elif info_item == 'WT=true':
                    is_wt = True
                elif info_item == 'GENE_ABSENT=true':
                    is_absent = True

            if cluster_name:
                # Handle WT / gene-absent marker entries (position 0, no actual variants)
                if (is_wt or is_absent) and pos == 0:
                    if is_absent:
                        absent_clusters.add(cluster_name)
                    if cluster_name not in cluster_variants:
                        cluster_variants[cluster_name] = []
                    if reference_id:
                        cluster_reference_ids[cluster_name] = reference_id
                    if barcode_id:
                        cluster_barcode_ids[cluster_name] = barcode_id
                else:
                    # Normal variant entry
                    cluster_variants[cluster_name].append({
                        'pos': pos,
                        'ref': ref,
                        'alt': alt
                    })
                    if reference_id and cluster_name not in cluster_reference_ids:
                        cluster_reference_ids[cluster_name] = reference_id
                    if barcode_id and cluster_name not in cluster_barcode_ids:
                        cluster_barcode_ids[cluster_name] = barcode_id

            # Progress reporting
            processed += 1
            if processed % 10000 == 0 or processed == total_lines:
                elapsed_time = time.time() - start_time
                rate = processed / elapsed_time if elapsed_time > 0 else 0
                progress_percent = (processed / total_lines) * 100

                if rate > 0:
                    remaining = total_lines - processed
                    eta_seconds = remaining / rate
                    eta_minutes = eta_seconds / 60
                    eta_hours = eta_minutes / 60

                    if eta_hours >= 1:
                        eta_str = f"{eta_hours:.1f}h"
                    elif eta_minutes >= 1:
                        eta_str = f"{eta_minutes:.1f}m"
                    else:
                        eta_str = f"{eta_seconds:.0f}s"
                else:
                    eta_str = "unknown"

                if elapsed_time >= 3600:
                    elapsed_str = f"{elapsed_time/3600:.1f}h"
                elif elapsed_time >= 60:
                    elapsed_str = f"{elapsed_time/60:.1f}m"
                else:
                    elapsed_str = f"{elapsed_time:.0f}s"

                bar_length = 50
                filled_length = int(bar_length * processed // total_lines)
                bar = '█' * filled_length + '-' * (bar_length - filled_length)

                progress_line = (f"\rProgress: |{bar}| {progress_percent:.1f}% "
                               f"({processed:,}/{total_lines:,}) | "
                               f"Rate: {rate:.0f} variants/s | ETA: {eta_str} | "
                               f"Elapsed: {elapsed_str}")

                print(progress_line, end='', flush=True)

    # Count WT and gene-absent clusters
    wt_count = sum(1 for name, variants in cluster_variants.items()
                   if len(variants) == 0 and name not in absent_clusters)
    mutant_count = len(cluster_variants) - wt_count - len(absent_clusters)

    print(f"\nParsed {len(cluster_variants):,} clusters ({mutant_count:,} with variants, {wt_count:,} WT, "
          f"{len(absent_clusters):,} gene-absent)")

    # Report reference distribution if multi-reference
    unique_refs = set(cluster_reference_ids.values())
    if len(unique_refs) > 1:
        print(f"Found {len(unique_refs)} reference templates: {', '.join(sorted(unique_refs))}")
        ref_counts = defaultdict(int)
        for ref_id in cluster_reference_ids.values():
            ref_counts[ref_id] += 1
        for ref_id, count in sorted(ref_counts.items()):
            print(f"  {ref_id}: {count:,} clusters")

    return cluster_variants, cluster_reference_ids, cluster_barcode_ids, absent_clusters


def apply_variants_to_reference(reference_seq, variants):
    """Apply SNVs and anchored VCF indels to the reference left-to-right to rebuild the gene."""
    reference_seq = str(reference_seq)
    out = []
    cursor = 0
    for start0, end0, repl in _variants_to_edits(reference_seq, variants):
        if start0 < cursor:
            continue
        out.append(reference_seq[cursor:start0])
        out.append(repl)
        cursor = end0
    out.append(reference_seq[cursor:])
    return ''.join(out)


def _premature_stop(consensus_protein: str, reference_protein: str, net_length_change: int) -> Optional[int]:
    """Position (1-based) of a stop codon before the expected one, else None.

    The expected stop is the reference stop, moved by in-frame indels; for
    frameshifts any stop before the reference stop position counts.
    """
    expected = reference_protein.find('*')
    if expected == -1:
        expected = len(reference_protein)
    if net_length_change % 3 == 0:
        expected += net_length_change // 3
    first = consensus_protein.find('*')
    if first != -1 and first < expected:
        return first + 1
    return None

def vcf_to_csv_detailed(vcf_file, reference_fasta_or_manager, output_csv,
                        generate_demultiplexed: bool = True):
    """
    Convert combined VCF to detailed CSV with mutations and analysis using streaming approach.

    Args:
        vcf_file: Path to combined VCF file
        reference_fasta_or_manager: Either path to reference FASTA (single ref mode)
                                    or ReferenceManager instance (multi-ref mode)
        output_csv: Path to output CSV file
        generate_demultiplexed: If True, also generate a demultiplexed mutation-level CSV

    Returns:
        True on success, False on failure
    """
    # === Input Validation ===
    try:
        print("Validating input files...")
        variant_count, vcf_ref_ids, vcf_clusters, missing_cluster_count = validate_vcf_file(vcf_file)
        print(f"  VCF valid: {variant_count:,} variant entries, {len(vcf_clusters):,} clusters")
        if vcf_ref_ids:
            print(f"  VCF references: {len(vcf_ref_ids)} unique ({', '.join(sorted(vcf_ref_ids)[:3])}{'...' if len(vcf_ref_ids) > 3 else ''})")
        if missing_cluster_count > 0:
            print(f"  WARNING: {missing_cluster_count} entries missing CLUSTER tag - these will be skipped!")
            print(f"           Ensure VCF was generated by 'umic-seq-pacbio variants' command")
    except ValidationError as e:
        print(f"ERROR: {e}")
        return False

    # Determine reference mode
    is_multi_ref = (ReferenceManager is not None and
                   isinstance(reference_fasta_or_manager, ReferenceManager))

    if is_multi_ref:
        ref_manager = reference_fasta_or_manager
        print(ref_manager.get_reference_info())

        # Build lookup dicts for sequences and proteins
        ref_sequences: Dict[str, str] = {}
        ref_proteins: Dict[str, str] = {}
        for ref_id in ref_manager.get_reference_ids():
            ref_sequences[ref_id] = ref_manager.get_reference_sequence(ref_id)
            ref_proteins[ref_id] = ref_manager.get_reference_protein(ref_id)

        default_ref_id = ref_manager.get_default_reference_id()
    else:
        # Single reference mode (backward compatible)
        reference_fasta = reference_fasta_or_manager
        reference_records = list(SeqIO.parse(reference_fasta, "fasta"))
        if not reference_records:
            print(f"Error: No sequences found in reference file {reference_fasta}")
            return False

        reference_seq = str(reference_records[0].seq).upper()
        default_ref_id = reference_records[0].id

        ref_sequences = {default_ref_id: reference_seq}
        ref_proteins = {default_ref_id: translate_dna_to_protein(reference_seq)}

        print(f"Reference sequence: {default_ref_id} (length: {len(reference_seq)})")
        print(f"Reference protein: {ref_proteins[default_ref_id][:50]}... (length: {len(ref_proteins[default_ref_id])})")

    # Validate reference consistency
    if vcf_ref_ids:
        warnings = validate_references(ref_sequences, vcf_ref_ids)
        for warning in warnings:
            print(f"  {warning}")

    os.makedirs(os.path.dirname(os.path.abspath(output_csv)), exist_ok=True)

    # Parse VCF and group variants by cluster using streaming
    cluster_variants, cluster_reference_ids, cluster_barcode_ids, absent_clusters = parse_vcf_combined_streaming(vcf_file)

    # Process clusters with progress bar
    total_clusters = len(cluster_variants)
    print(f"\nProcessing {total_clusters:,} clusters...")

    processed = 0
    start_time = time.time()

    # Prepare CSV output with streaming
    with open(output_csv, 'w', newline='') as csvfile:
        fieldnames = ['name', 'reference_id', 'barcode_id', 'reference_length', 'consensus_protein',
                      'mutations', 'mutation_count', 'dna_mutations', 'dna_variant_count',
                      'synonymous_count', 'hamming_distance', 'event_distance', 'premature_stop', 'stop_position',
                      'indelsyn', 'indel_frameshifting', 'consensus_dna']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()

        # Track clusters with reference issues
        clusters_with_unknown_ref = []

        # Process each cluster
        for cluster_name, variants in cluster_variants.items():
            # Determine which reference to use for this cluster
            cluster_ref_id = cluster_reference_ids.get(cluster_name, default_ref_id)
            cluster_barcode_id = cluster_barcode_ids.get(cluster_name, '')

            # Check if reference exists
            if cluster_ref_id not in ref_sequences:
                if cluster_name not in absent_clusters:
                    clusters_with_unknown_ref.append((cluster_name, cluster_ref_id))
                cluster_ref_id = default_ref_id  # Fall back to default

            reference_seq = ref_sequences.get(cluster_ref_id, ref_sequences[default_ref_id])
            reference_protein = ref_proteins.get(cluster_ref_id, ref_proteins[default_ref_id])

            if cluster_name in absent_clusters:
                writer.writerow({
                    'name': cluster_name,
                    'reference_id': cluster_ref_id,
                    'barcode_id': cluster_barcode_id,
                    'reference_length': len(reference_protein),
                    'consensus_protein': '',
                    'mutations': 'NO_GENE',
                    'mutation_count': 0,
                    'dna_mutations': '',
                    'dna_variant_count': 0,
                    'synonymous_count': 0,
                    'hamming_distance': '',
                    'event_distance': '',
                    'premature_stop': '',
                    'stop_position': '',
                    'indelsyn': '',
                    'indel_frameshifting': '',
                    'consensus_dna': '',
                })
                processed += 1
                continue

            # Apply variants to reference
            consensus_dna = apply_variants_to_reference(reference_seq, variants)

            # Translate consensus to protein
            consensus_protein = translate_dna_to_protein(consensus_dna)
            ref_to_cons_map = build_ref_to_consensus_map(reference_seq, variants)

            # Format mutations in amino acid notation and track DNA mutations
            aa_tokens: List[Tuple[int, str]] = []
            seen_aa = set()
            snv_codons_seen = set()
            mutations_dna = []
            synonymous_count = 0
            event_distance = 0
            has_indel = False
            has_frameshifting_indel = False

            for variant in variants:
                pos_dna = variant['pos']
                ref_nt = variant['ref']
                alt_nt = variant['alt']
                pos_aa = get_amino_acid_position(pos_dna)

                is_indel = _variant_is_complex_indel(ref_nt, alt_nt)

                # Record DNA mutation
                if is_indel:
                    has_indel = True
                    is_frameshift = _variant_is_frameshifting(ref_nt, alt_nt)
                    if is_frameshift:
                        has_frameshifting_indel = True
                    mutations_dna.append(f"{pos_dna}:{ref_nt}>{alt_nt}")
                    # For in-frame indels, generate compact protein-level notation.
                    if not is_frameshift:
                        alt_single_dna = apply_variants_to_reference(reference_seq, [variant])
                        alt_single_protein = translate_dna_to_protein(alt_single_dna)
                        aa_label = format_inframe_indel_amino_acid(reference_protein, alt_single_protein)
                        label = aa_label if aa_label else f"indel_{pos_aa}"
                        if label not in seen_aa:
                            aa_tokens.append((pos_aa, label))
                            seen_aa.add(label)
                        event_distance += _inframe_event_points(reference_protein, alt_single_protein)
                    else:
                        # Do not use in-frame indel notation for frameshifts.
                        label = f"frameshift_{pos_aa}"
                        if label not in seen_aa:
                            aa_tokens.append((pos_aa, label))
                            seen_aa.add(label)
                        event_distance += 1
                    continue
                mutations_dna.append(f"{ref_nt}{pos_dna}{alt_nt}")

                # Evaluate multi-SNV codons once per reference AA position
                if pos_aa in snv_codons_seen:
                    continue
                snv_codons_seen.add(pos_aa)

                # Compare reference codon to mapped consensus codon at this reference AA position.
                ref_codon = get_codon_at_position(reference_seq, pos_aa)
                alt_codon = get_consensus_codon_for_reference_aa(consensus_dna, ref_to_cons_map, pos_aa)
                if not ref_codon or not alt_codon or ref_codon == "XXX":
                    continue
                ref_aa = translate_codon(ref_codon)
                alt_aa = translate_codon(alt_codon)

                if ref_aa != alt_aa:
                    mutation_str = format_mutation_amino_acid(ref_aa, pos_aa, alt_aa)
                    if mutation_str not in seen_aa:
                        aa_tokens.append((pos_aa, mutation_str))
                        seen_aa.add(mutation_str)
                    event_distance += 1
                else:
                    # Codon SNV(s) with same AA = synonymous
                    synonymous_count += 1

            mutations_aa = [tok for _, tok in sorted(aa_tokens, key=lambda x: x[0])]

            # Calculate metrics
            hamming_dist = calculate_hamming_distance(reference_protein, consensus_protein)
            stop_pos_val = _premature_stop(
                consensus_protein,
                reference_protein,
                len(consensus_dna) - len(reference_seq),
            )
            premature_stop = "yes" if stop_pos_val is not None else "no"
            stop_position = stop_pos_val if stop_pos_val is not None else ""
            indelsyn = "yes" if (has_indel or has_indels(consensus_dna, str(reference_seq))) else "no"
            if has_indel:
                indel_frameshifting = "yes" if has_frameshifting_indel else "no"
            else:
                indel_frameshifting = "no_indel"

            # Write to CSV immediately (streaming)
            writer.writerow({
                'name': cluster_name,
                'reference_id': cluster_ref_id,
                'barcode_id': cluster_barcode_id,
                'reference_length': len(reference_protein),
                'consensus_protein': consensus_protein,
                'mutations': '+'.join(mutations_aa) if mutations_aa else 'WT',
                'mutation_count': len(mutations_aa),
                'dna_mutations': '+'.join(mutations_dna) if mutations_dna else '',
                'dna_variant_count': len(mutations_dna),
                'synonymous_count': synonymous_count,
                'hamming_distance': hamming_dist,
                'event_distance': event_distance,
                'premature_stop': premature_stop,
                'stop_position': stop_position,
                'indelsyn': indelsyn,
                'indel_frameshifting': indel_frameshifting,
                'consensus_dna': consensus_dna
            })

            # Progress reporting
            processed += 1
            if processed % 1000 == 0 or processed == total_clusters:
                elapsed_time = time.time() - start_time
                rate = processed / elapsed_time if elapsed_time > 0 else 0
                progress_percent = (processed / total_clusters) * 100

                if rate > 0:
                    remaining = total_clusters - processed
                    eta_seconds = remaining / rate
                    eta_minutes = eta_seconds / 60
                    eta_hours = eta_minutes / 60

                    if eta_hours >= 1:
                        eta_str = f"{eta_hours:.1f}h"
                    elif eta_minutes >= 1:
                        eta_str = f"{eta_minutes:.1f}m"
                    else:
                        eta_str = f"{eta_seconds:.0f}s"
                else:
                    eta_str = "unknown"

                # Format elapsed time
                if elapsed_time >= 3600:
                    elapsed_str = f"{elapsed_time/3600:.1f}h"
                elif elapsed_time >= 60:
                    elapsed_str = f"{elapsed_time/60:.1f}m"
                else:
                    elapsed_str = f"{elapsed_time:.0f}s"

                # Progress bar
                bar_length = 50
                filled_length = int(bar_length * processed // total_clusters)
                bar = '█' * filled_length + '-' * (bar_length - filled_length)

                progress_line = (f"\rProgress: |{bar}| {progress_percent:.1f}% "
                               f"({processed:,}/{total_clusters:,}) | "
                               f"Rate: {rate:.0f} clusters/s | ETA: {eta_str} | "
                               f"Elapsed: {elapsed_str}")

                print(progress_line, end='', flush=True)

    # Report any issues
    if clusters_with_unknown_ref:
        print(f"\n\nWARNING: {len(clusters_with_unknown_ref)} cluster(s) had unknown REFERENCE_ID and used default reference:")
        for cluster, ref_id in clusters_with_unknown_ref[:5]:
            print(f"  - {cluster}: REFERENCE_ID='{ref_id}' not in reference file")
        if len(clusters_with_unknown_ref) > 5:
            print(f"  ... and {len(clusters_with_unknown_ref) - 5} more")
        print(f"  This may cause incorrect mutation calls! Check that reference file matches variant calling.")

    print(f"\nSuccessfully generated cluster-level CSV: {output_csv}")

    # Generate demultiplexed mutation-level CSV
    if generate_demultiplexed:
        # Create demultiplexed filename by inserting _mutations before .csv
        base, ext = os.path.splitext(output_csv)
        demux_output = f"{base}_mutations{ext}"
        print(f"\nGenerating mutation-level demultiplexed CSV...")
        vcf_to_csv_demultiplexed(vcf_file, reference_fasta_or_manager, demux_output)

    return True


def vcf_to_csv_demultiplexed(vcf_file, reference_fasta_or_manager, output_csv):
    """
    Convert combined VCF to demultiplexed CSV with one row per amino acid mutation.

    This format is useful for:
    - Counting mutation frequency at each position
    - Comparing mutation patterns across references
    - Statistical analysis of mutation distributions

    Args:
        vcf_file: Path to combined VCF file
        reference_fasta_or_manager: Either path to reference FASTA (single ref mode)
                                    or ReferenceManager instance (multi-ref mode)
        output_csv: Path to output CSV file

    Returns:
        True on success, False on failure
    """
    # Determine reference mode
    is_multi_ref = (ReferenceManager is not None and
                   isinstance(reference_fasta_or_manager, ReferenceManager))

    if is_multi_ref:
        ref_manager = reference_fasta_or_manager
        ref_sequences: Dict[str, str] = {}
        ref_proteins: Dict[str, str] = {}
        for ref_id in ref_manager.get_reference_ids():
            ref_sequences[ref_id] = ref_manager.get_reference_sequence(ref_id)
            ref_proteins[ref_id] = ref_manager.get_reference_protein(ref_id)
        default_ref_id = ref_manager.get_default_reference_id()
    else:
        reference_fasta = reference_fasta_or_manager
        reference_records = list(SeqIO.parse(reference_fasta, "fasta"))
        if not reference_records:
            print(f"Error: No sequences found in reference file {reference_fasta}")
            return False

        reference_seq = str(reference_records[0].seq).upper()
        default_ref_id = reference_records[0].id
        ref_sequences = {default_ref_id: reference_seq}
        ref_proteins = {default_ref_id: translate_dna_to_protein(reference_seq)}

    os.makedirs(os.path.dirname(os.path.abspath(output_csv)), exist_ok=True)

    # Parse VCF - reuse the streaming parser
    cluster_variants, cluster_reference_ids, cluster_barcode_ids, absent_clusters = parse_vcf_combined_streaming(vcf_file)

    total_clusters = len(cluster_variants)
    print(f"\nGenerating demultiplexed mutation table...")

    # Prepare CSV output
    with open(output_csv, 'w', newline='') as csvfile:
        fieldnames = [
            'cluster_name', 'reference_id', 'barcode_id', 'reference_length',
            'aa_position', 'ref_aa', 'alt_aa', 'mutation',
            'dna_position', 'ref_nt', 'alt_nt', 'dna_mutation',
            'codon_position', 'ref_codon', 'alt_codon',
            'mutation_type', 'is_synonymous', 'indel_frameshifting'
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()

        total_mutations = 0
        wt_clusters = 0
        absent_count = 0

        for cluster_name, variants in cluster_variants.items():
            cluster_ref_id = cluster_reference_ids.get(cluster_name, default_ref_id)
            cluster_barcode_id = cluster_barcode_ids.get(cluster_name, '')
            reference_seq = ref_sequences.get(cluster_ref_id, ref_sequences[default_ref_id])
            reference_protein = ref_proteins.get(cluster_ref_id, ref_proteins[default_ref_id])

            if cluster_name in absent_clusters:
                absent_count += 1
                writer.writerow({
                    'cluster_name': cluster_name,
                    'reference_id': cluster_ref_id,
                    'barcode_id': cluster_barcode_id,
                    'reference_length': len(reference_protein),
                    'aa_position': '',
                    'ref_aa': '',
                    'alt_aa': '',
                    'mutation': 'NO_GENE',
                    'dna_position': '',
                    'ref_nt': '',
                    'alt_nt': '',
                    'dna_mutation': '',
                    'codon_position': '',
                    'ref_codon': '',
                    'alt_codon': '',
                    'mutation_type': 'NO_GENE',
                    'is_synonymous': '',
                    'indel_frameshifting': ''
                })
                continue

            if not variants:
                # WT cluster - write a single row indicating no mutations
                wt_clusters += 1
                writer.writerow({
                    'cluster_name': cluster_name,
                    'reference_id': cluster_ref_id,
                    'barcode_id': cluster_barcode_id,
                    'reference_length': len(reference_protein),
                    'aa_position': '',
                    'ref_aa': '',
                    'alt_aa': '',
                    'mutation': 'WT',
                    'dna_position': '',
                    'ref_nt': '',
                    'alt_nt': '',
                    'dna_mutation': '',
                    'codon_position': '',
                    'ref_codon': '',
                    'alt_codon': '',
                    'mutation_type': 'WT',
                    'is_synonymous': '',
                    'indel_frameshifting': 'no_indel'
                })
                continue

            # Apply variants to get consensus
            consensus_dna = apply_variants_to_reference(reference_seq, variants)
            consensus_protein = translate_dna_to_protein(consensus_dna)
            ref_to_cons_map = build_ref_to_consensus_map(reference_seq, variants)

            # Group SNVs by codon so multi-SNV codons report combined DNA mutations
            snvs_by_codon = defaultdict(list)
            for v in variants:
                if not _variant_is_complex_indel(v['ref'], v['alt']):
                    snvs_by_codon[get_amino_acid_position(v['pos'])].append(v)

            # Track which AA positions we've already written (to handle multiple DNA changes in same codon)
            aa_positions_written = set()

            for variant in variants:
                pos_dna = variant['pos']
                ref_nt = variant['ref']
                alt_nt = variant['alt']
                pos_aa = get_amino_acid_position(pos_dna)

                is_indel = _variant_is_complex_indel(ref_nt, alt_nt)
                if is_indel:
                    is_frameshift = _variant_is_frameshifting(ref_nt, alt_nt)
                    if is_frameshift:
                        mutation_str = f"frameshift_{pos_aa}"
                        mut_type = 'indel_frameshift'
                        indel_flag = 'yes'
                    else:
                        alt_single_dna = apply_variants_to_reference(reference_seq, [variant])
                        alt_single_protein = translate_dna_to_protein(alt_single_dna)
                        aa_label = format_inframe_indel_amino_acid(reference_protein, alt_single_protein)
                        mutation_str = aa_label if aa_label else f"indel_{pos_aa}"
                        mut_type = 'indel_inframe'
                        indel_flag = 'no'
                    writer.writerow({
                        'cluster_name': cluster_name,
                        'reference_id': cluster_ref_id,
                        'barcode_id': cluster_barcode_id,
                        'reference_length': len(reference_protein),
                        'aa_position': pos_aa,
                        'ref_aa': '',
                        'alt_aa': '',
                        'mutation': mutation_str,
                        'dna_position': pos_dna,
                        'ref_nt': ref_nt,
                        'alt_nt': alt_nt,
                        'dna_mutation': f"{pos_dna}:{ref_nt}>{alt_nt}",
                        'codon_position': '',
                        'ref_codon': '',
                        'alt_codon': '',
                        'mutation_type': mut_type,
                        'is_synonymous': 'no',
                        'indel_frameshifting': indel_flag
                    })
                    total_mutations += 1
                    continue

                # Get codons at this reference AA position (mapped to consensus coordinates).
                ref_codon = get_codon_at_position(reference_seq, pos_aa)
                alt_codon = get_consensus_codon_for_reference_aa(consensus_dna, ref_to_cons_map, pos_aa)
                if not ref_codon or not alt_codon or ref_codon == "XXX":
                    continue

                # Get amino acids
                ref_aa = translate_codon(ref_codon)
                alt_aa = translate_codon(alt_codon)

                # Determine mutation type
                is_synonymous = (ref_aa == alt_aa)
                if ref_aa == alt_aa:
                    mutation_type = 'synonymous'
                elif alt_aa == '*':
                    mutation_type = 'nonsense'
                elif ref_aa == '*':
                    mutation_type = 'readthrough'
                else:
                    mutation_type = 'missense'

                # For non-synonymous mutations, only write once per AA position
                if not is_synonymous:
                    if pos_aa in aa_positions_written:
                        continue
                    aa_positions_written.add(pos_aa)

                mutation_str = f"{ref_aa}{pos_aa}{alt_aa}" if not is_synonymous else 'synonymous'
                if is_synonymous:
                    dna_mutation_str = f"{ref_nt}{pos_dna}{alt_nt}"
                else:
                    dna_mutation_str = '+'.join(
                        f"{sv['ref']}{sv['pos']}{sv['alt']}" for sv in snvs_by_codon[pos_aa]
                    )

                writer.writerow({
                    'cluster_name': cluster_name,
                    'reference_id': cluster_ref_id,
                    'barcode_id': cluster_barcode_id,
                    'reference_length': len(reference_protein),
                    'aa_position': pos_aa,
                    'ref_aa': ref_aa,
                    'alt_aa': alt_aa,
                    'mutation': mutation_str,
                    'dna_position': pos_dna,
                    'ref_nt': ref_nt,
                    'alt_nt': alt_nt,
                    'dna_mutation': dna_mutation_str,
                    'codon_position': ((pos_dna - 1) % 3) + 1,
                    'ref_codon': ref_codon,
                    'alt_codon': alt_codon,
                    'mutation_type': mutation_type,
                    'is_synonymous': 'yes' if is_synonymous else 'no',
                    'indel_frameshifting': 'no_indel'
                })
                total_mutations += 1

    print(f"Generated demultiplexed CSV: {output_csv}")
    print(f"  Total mutation rows: {total_mutations:,}")
    print(f"  WT clusters: {wt_clusters:,}")
    if absent_count:
        print(f"  Gene-absent clusters: {absent_count:,}")
    return True


def main():
    parser = argparse.ArgumentParser(description='Convert combined VCF to detailed CSV with mutations and analysis')
    parser.add_argument('--input', required=True, help='Combined VCF file')
    parser.add_argument('--reference', required=True, help='Reference FASTA file')
    parser.add_argument('--output', required=True, help='Output CSV file')
    
    args = parser.parse_args()
    
    # Check input files exist
    if not os.path.exists(args.input):
        print(f"Error: VCF file {args.input} not found")
        sys.exit(1)
    
    if not os.path.exists(args.reference):
        print(f"Error: Reference file {args.reference} not found")
        sys.exit(1)
    
    # Convert VCF to CSV
    success = vcf_to_csv_detailed(args.input, args.reference, args.output)
    
    if success:
        print(f"Successfully generated detailed CSV: {args.output}")
    else:
        print("Failed to generate CSV")
        sys.exit(1)

if __name__ == "__main__":
    main()

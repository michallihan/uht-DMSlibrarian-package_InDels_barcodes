#!/usr/bin/env python3
"""
Sensitive variant calling pipeline that calls ALL variants, including single mismatches.
Uses custom SAM parsing to bypass bcftools filtering.

Supports multi-reference mode: when multiple references are provided, the pipeline
identifies the best-matching reference for each consensus before variant calling.
"""

import os
import subprocess
import sys
import time
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile
import shutil
import re
from typing import Optional, Tuple, Union

# Import ReferenceManager for multi-reference support
try:
    from .reference_manager import ReferenceManager
except ImportError:
    ReferenceManager = None


def _reverse_complement(seq: str) -> str:
    comp = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
    return seq.translate(comp)[::-1]


def _has_approx_subsequence(sequence: str, query: str, max_mismatches: int) -> bool:
    """Return True if query matches any same-length window in sequence with <= max_mismatches."""
    qlen = len(query)
    slen = len(sequence)
    if qlen == 0 or slen < qlen:
        return False
    if max_mismatches <= 0:
        return query in sequence

    max_mismatches = int(max_mismatches)
    for i in range(slen - qlen + 1):
        mismatches = 0
        window = sequence[i:i + qlen]
        for a, b in zip(window, query):
            if a != b:
                mismatches += 1
                if mismatches > max_mismatches:
                    break
        if mismatches <= max_mismatches:
            return True
    return False


def load_barcodes_fasta(barcodes_fasta: str) -> dict:
    barcodes = {}
    current_label = None
    chunks = []
    with open(barcodes_fasta, 'r') as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current_label and chunks:
                    barcodes[current_label] = ''.join(chunks).upper().replace('U', 'T')
                current_label = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if current_label and chunks:
        barcodes[current_label] = ''.join(chunks).upper().replace('U', 'T')
    return {k: v for k, v in barcodes.items() if v}


def detect_barcode_id_in_consensus(
    consensus_file: str,
    barcode_sequences: dict,
    barcode_mismatches: int = 0
) -> Optional[str]:
    if not barcode_sequences:
        return None

    seq_parts = []
    with open(consensus_file, 'r') as fh:
        for line in fh:
            if line.startswith('>'):
                continue
            seq_parts.append(line.strip())
    consensus_seq = ''.join(seq_parts).upper().replace('U', 'T')
    if not consensus_seq:
        return None

    matches = []
    max_mismatches = max(0, int(barcode_mismatches))
    for label, bc in barcode_sequences.items():
        rc = _reverse_complement(bc)
        if (_has_approx_subsequence(consensus_seq, bc, max_mismatches) or
                _has_approx_subsequence(consensus_seq, rc, max_mismatches)):
            matches.append(label)

    if not matches:
        return None
    return sorted(set(matches))[0]


def extract_variants_from_sam(sam_file, reference_file_or_seq, output_vcf,
                              reference_id: Optional[str] = None,
                              include_indels: bool = False,
                              barcode_id: Optional[str] = None):
    """
    Extract all variants from SAM alignment and create VCF.

    Args:
        sam_file: Path to SAM alignment file
        reference_file_or_seq: Either a path to reference FASTA file or the reference
                               sequence string directly
        output_vcf: Path to output VCF file
        reference_id: Optional reference ID to include in VCF (for multi-ref mode)

    Returns:
        Number of variants found
    """
    # Determine if we have a file path or direct sequence
    if os.path.isfile(reference_file_or_seq):
        # Read reference sequence from file
        with open(reference_file_or_seq, 'r') as f:
            ref_lines = [line.strip() for line in f if not line.startswith('>')]
            ref_seq = ''.join(ref_lines)
    else:
        # Use directly as sequence
        ref_seq = reference_file_or_seq
    
    # Read SAM alignment
    # Use dictionary to deduplicate variants by (chr:pos:ref:alt)
    variants_dict = {}
    
    with open(sam_file, 'r') as f:
        for line in f:
            if line.startswith('@'):
                continue
            
            parts = line.strip().split('\t')
            if len(parts) < 11:
                continue
            
            # Check SAM flag - skip secondary alignments (flag 0x100 = 256)
            # Only process primary alignments
            try:
                flag = int(parts[1])
                if flag & 0x100:  # Secondary alignment flag
                    continue
            except (ValueError, IndexError):
                continue
                
            cigar = parts[5]
            seq = parts[9]
            
            # Skip if CIGAR is * (unmapped)
            if cigar == '*':
                continue
            
            # Parse CIGAR string to find mismatches
            pos = int(parts[3]) - 1  # Convert to 0-based
            seq_pos = 0
            ref_pos = pos
            
            # Simple CIGAR parsing (only handles M, D, I, S)
            cigar_parts = re.findall(r'(\d+)([MDIS])', cigar)
            
            for length, op in cigar_parts:
                length = int(length)
                
                if op == 'M':  # Match or mismatch
                    for i in range(length):
                        if ref_pos < len(ref_seq) and seq_pos < len(seq):
                            if ref_seq[ref_pos] != seq[seq_pos]:
                                # Found a mismatch.
                                var_key = (parts[2], ref_pos + 1, ref_seq[ref_pos], seq[seq_pos])
                                if var_key not in variants_dict:
                                    variants_dict[var_key] = {
                                        'chr': parts[2],
                                        'pos': ref_pos + 1,  # Convert back to 1-based
                                        'ref': ref_seq[ref_pos],
                                        'alt': seq[seq_pos],
                                        'qual': 30  # Default quality
                                    }
                            ref_pos += 1
                            seq_pos += 1
                
                elif op == 'D':  # Deletion in read (insertion in reference)
                    if include_indels and ref_pos < len(ref_seq):
                        deleted = ref_seq[ref_pos:ref_pos + length]
                        if deleted:
                            if ref_pos > 0:
                                # Standard VCF anchored deletion.
                                anchor = ref_seq[ref_pos - 1]
                                var_pos = ref_pos  # 1-based anchor position
                                ref_allele = anchor + deleted
                                alt_allele = anchor
                            else:
                                # Deletion at start: anchor to following base.
                                if ref_pos + length < len(ref_seq):
                                    anchor = ref_seq[ref_pos + length]
                                    var_pos = 1
                                    ref_allele = deleted + anchor
                                    alt_allele = anchor
                                else:
                                    # Entire reference deleted or malformed alignment; skip.
                                    anchor = None
                            if anchor is not None:
                                var_key = (parts[2], var_pos, ref_allele, alt_allele)
                                if var_key not in variants_dict:
                                    variants_dict[var_key] = {
                                        'chr': parts[2],
                                        'pos': var_pos,
                                        'ref': ref_allele,
                                        'alt': alt_allele,
                                        'qual': 30
                                    }
                    # Always advance reference for deletion.
                    ref_pos += length
                
                elif op == 'I':  # Insertion in read (deletion in reference)
                    if include_indels and seq_pos + length <= len(seq) and len(ref_seq) > 0:
                        inserted = seq[seq_pos:seq_pos + length]
                        if inserted:
                            if ref_pos > 0:
                                # Standard VCF anchored insertion.
                                anchor = ref_seq[ref_pos - 1]
                                var_pos = ref_pos  # 1-based anchor position
                                ref_allele = anchor
                                alt_allele = anchor + inserted
                            else:
                                # Insertion at start: anchor to first base.
                                anchor = ref_seq[0]
                                var_pos = 1
                                ref_allele = anchor
                                alt_allele = inserted + anchor
                            var_key = (parts[2], var_pos, ref_allele, alt_allele)
                            if var_key not in variants_dict:
                                variants_dict[var_key] = {
                                    'chr': parts[2],
                                    'pos': var_pos,
                                    'ref': ref_allele,
                                    'alt': alt_allele,
                                    'qual': 30
                                }
                    # Always advance read for insertion.
                    seq_pos += length
                
                elif op == 'S':  # Soft clip
                    # Skip read positions
                    seq_pos += length
    
    # Convert dictionary to sorted list
    variants = sorted(variants_dict.values(), key=lambda x: (x['chr'], x['pos']))
    
    # Write VCF
    with open(output_vcf, 'w') as f:
        # VCF header
        f.write("##fileformat=VCFv4.2\n")
        # Include reference info - use ID if available, otherwise file path if it's a file
        if reference_id:
            f.write(f"##reference={reference_id}\n")
        elif os.path.isfile(reference_file_or_seq):
            f.write(f"##reference={reference_file_or_seq}\n")
        f.write("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">\n")
        f.write("##INFO=<ID=AD,Number=R,Type=Integer,Description=\"Allelic Depth\">\n")
        f.write("##INFO=<ID=REFERENCE_ID,Number=1,Type=String,Description=\"Reference template ID\">\n")
        f.write("##INFO=<ID=BARCODE_ID,Number=1,Type=String,Description=\"Barcode label ID\">\n")
        f.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        f.write("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic Depth\">\n")
        f.write("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")

        # Write variants with REFERENCE_ID in INFO field
        for var in variants:
            info_field = "DP=1"
            if reference_id:
                info_field += f";REFERENCE_ID={reference_id}"
            if barcode_id:
                info_field += f";BARCODE_ID={barcode_id}"
            f.write(f"{var['chr']}\t{var['pos']}\t.\t{var['ref']}\t{var['alt']}\t"
                   f"{var['qual']}\tPASS\t{info_field}\tGT:AD:DP\t1/1:0,1:1\n")
    
    return len(variants)

def align_and_call_variants_sensitive(
    consensus_file,
    reference_file_or_manager,
    output_dir,
    include_indels: bool = False,
    barcode_id: Optional[str] = None,
):
    """
    Align consensus to reference and call ALL variants using sensitive method.

    Args:
        consensus_file: Path to consensus FASTA file
        reference_file_or_manager: Either a path to reference FASTA file (single ref mode)
                                   or a ReferenceManager instance (multi-ref mode)
        output_dir: Output directory for VCF files

    Returns:
        VCF file path on success, or error message string on failure.
        In multi-ref mode, also stores reference_id in the VCF INFO field.
    """
    try:
        consensus_name = Path(consensus_file).stem
        vcf_file = os.path.join(output_dir, f"{consensus_name}.vcf")

        # Skip if VCF already exists
        if os.path.exists(vcf_file):
            return vcf_file

        # Determine reference mode
        is_multi_ref = (ReferenceManager is not None and
                       isinstance(reference_file_or_manager, ReferenceManager))

        # Multi-reference mode: identify best reference first
        if is_multi_ref:
            ref_manager = reference_file_or_manager
            # Read consensus sequence for reference identification
            with open(consensus_file, 'r') as f:
                lines = [line.strip() for line in f if not line.startswith('>')]
                consensus_seq = ''.join(lines)

            # Identify best matching reference
            best_ref_id, score, is_ambiguous = ref_manager.identify_best_reference(consensus_seq)

            if best_ref_id == "UNASSIGNED":
                return f"No good reference match for {consensus_name} (score: {score})"

            # Get the reference sequence for this consensus
            ref_seq = ref_manager.get_reference_sequence(best_ref_id)

            # Create temp reference file for minimap2
            ref_temp_file = ref_manager.get_reference_file(best_ref_id)
            try:
                # Step 1: Align consensus to identified reference using minimap2
                sam_file = os.path.join(output_dir, f"{consensus_name}.sam")

                minimap2_cmd = [
                    "minimap2",
                    "-ax", "map-ont",
                    "-t", "1",
                    ref_temp_file,
                    consensus_file
                ]

                with open(sam_file, 'w') as sam_out:
                    subprocess.run(minimap2_cmd, check=True, stdout=sam_out,
                                 stderr=subprocess.PIPE, text=True)

                # Step 2: Extract variants - pass reference sequence and ID directly
                variant_count = extract_variants_from_sam(
                    sam_file,
                    ref_seq,
                    vcf_file,
                    reference_id=best_ref_id,
                    include_indels=include_indels,
                    barcode_id=barcode_id,
                )

                # Clean up intermediate files
                os.remove(sam_file)

            finally:
                # Clean up temp reference file
                if ref_temp_file and os.path.exists(ref_temp_file):
                    os.remove(ref_temp_file)

            if variant_count == 0:
                # Still write a minimal VCF with reference info for WT
                _write_empty_vcf_with_ref(vcf_file, best_ref_id, barcode_id=barcode_id)
                return vcf_file

            return vcf_file

        else:
            # Single reference mode (backward compatible)
            reference_file = reference_file_or_manager

            # Step 1: Align consensus to reference using minimap2
            sam_file = os.path.join(output_dir, f"{consensus_name}.sam")

            # Run minimap2 alignment
            minimap2_cmd = [
                "minimap2",
                "-ax", "map-ont",
                "-t", "1",
                reference_file,
                consensus_file
            ]

            with open(sam_file, 'w') as sam_out:
                subprocess.run(minimap2_cmd, check=True, stdout=sam_out,
                             stderr=subprocess.PIPE, text=True)

            # Step 2: Extract variants directly from SAM
            variant_count = extract_variants_from_sam(
                sam_file,
                reference_file,
                vcf_file,
                include_indels=include_indels,
                barcode_id=barcode_id,
            )

            # Clean up intermediate files
            os.remove(sam_file)

            if variant_count == 0:
                return f"No variants found for {consensus_name}"

            return vcf_file

    except Exception as e:
        return f"Error processing {consensus_name}: {str(e)}"


def _write_empty_vcf_with_ref(vcf_file: str, reference_id: str, barcode_id: Optional[str] = None) -> None:
    """Write a minimal VCF file with reference/barcode info for WT consensus (no variants)."""
    with open(vcf_file, 'w') as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##reference={reference_id}\n")
        f.write("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total Depth\">\n")
        f.write("##INFO=<ID=REFERENCE_ID,Number=1,Type=String,Description=\"Reference template ID\">\n")
        f.write("##INFO=<ID=BARCODE_ID,Number=1,Type=String,Description=\"Barcode label ID\">\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        # Write a single placeholder entry marking this as WT for this reference
        # Using position 0 as a marker (will be filtered out in downstream processing)
        info = f"REFERENCE_ID={reference_id}"
        if barcode_id:
            info += f";BARCODE_ID={barcode_id}"
        f.write(f"{reference_id}\t0\t.\t.\t.\t.\tWT\t{info}\t.\t.\n")

def process_consensus_file_sensitive(
    consensus_file,
    reference_file,
    output_dir,
    include_indels: bool = False,
    barcode_sequences: Optional[dict] = None,
    barcode_mismatches: int = 0,
):
    """Process a single consensus file to generate VCF using sensitive method."""
    consensus_name = Path(consensus_file).stem
    
    try:
        barcode_id = detect_barcode_id_in_consensus(
            consensus_file,
            barcode_sequences or {},
            barcode_mismatches=barcode_mismatches
        )

        # Align and call variants
        vcf_result = align_and_call_variants_sensitive(
            consensus_file,
            reference_file,
            output_dir,
            include_indels=include_indels,
            barcode_id=barcode_id,
        )
        
        if isinstance(vcf_result, str) and vcf_result.endswith('.vcf'):
            # Count variants in the VCF
            with open(vcf_result, 'r') as f:
                variant_count = sum(1 for line in f if not line.startswith('#'))
            return f"SUCCESS: {consensus_name} ({variant_count} variants)"
        else:
            return f"FAILED: {consensus_name} - {vcf_result}"
            
    except Exception as e:
        return f"ERROR: {consensus_name} - {str(e)}"

def combine_vcf_files(vcf_dir, output_vcf):
    """
    Combine all VCF files into a single VCF with one entry per consensus.

    Preserves REFERENCE_ID from individual VCFs (for multi-reference mode).
    """
    try:
        # Get list of VCF files
        vcf_files = []
        for file in os.listdir(vcf_dir):
            if file.startswith('.'):
                continue
            if file.endswith('.vcf'):
                vcf_files.append(os.path.join(vcf_dir, file))

        if not vcf_files:
            print("No VCF files found to combine")
            return False

        print(f"Combining {len(vcf_files)} VCF files...")

        # Create combined VCF header
        with open(output_vcf, 'w') as outfile:
            # Write VCF header
            outfile.write("##fileformat=VCFv4.2\n")
            outfile.write("##INFO=<ID=CLUSTER,Number=1,Type=String,Description=\"Cluster ID\">\n")
            outfile.write("##INFO=<ID=VARIANT_COUNT,Number=1,Type=Integer,Description=\"Number of variants in this consensus\">\n")
            outfile.write("##INFO=<ID=REFERENCE_ID,Number=1,Type=String,Description=\"Reference template ID\">\n")
            outfile.write("##INFO=<ID=BARCODE_ID,Number=1,Type=String,Description=\"Barcode label ID\">\n")
            outfile.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

            # Process each VCF file
            for vcf_file in vcf_files:
                cluster_name = Path(vcf_file).stem

                try:
                    # Read VCF file and extract variants and reference ID
                    reference_id = None
                    barcode_id = None
                    variants = []
                    is_wt = False

                    with open(vcf_file, 'r') as infile:
                        for line in infile:
                            if line.startswith('##reference='):
                                # Extract reference ID from header
                                reference_id = line.strip().split('=', 1)[1]
                            elif line.startswith('#') or line.strip() == '':
                                continue
                            else:
                                parts = line.strip().split('\t')
                                if len(parts) >= 8:
                                    # Check for WT marker entries (position 0)
                                    if parts[1] == '0' and parts[6] == 'WT':
                                        # Extract REFERENCE_ID from WT marker
                                        for info_item in parts[7].split(';'):
                                            if info_item.startswith('REFERENCE_ID='):
                                                reference_id = info_item.split('=')[1]
                                            elif info_item.startswith('BARCODE_ID='):
                                                barcode_id = info_item.split('=')[1]
                                        is_wt = True
                                        continue

                                    # Add cluster information to INFO field
                                    info_parts = parts[7].split(';')
                                    info_parts.append(f"CLUSTER={cluster_name}")

                                    # Ensure REFERENCE_ID is present if we know it
                                    has_ref_id = any(p.startswith('REFERENCE_ID=') for p in info_parts)
                                    if reference_id and not has_ref_id:
                                        info_parts.append(f"REFERENCE_ID={reference_id}")

                                    parts[7] = ';'.join(info_parts)
                                    variants.append('\t'.join(parts[:8]))  # Only first 8 columns

                    # Write variants to combined VCF
                    for variant in variants:
                        outfile.write(variant + '\n')

                    # For WT clusters (no variants), write a WT marker entry
                    # so the analysis stage knows about this cluster and its reference
                    if not variants and is_wt and reference_id:
                        wt_info = f"CLUSTER={cluster_name};REFERENCE_ID={reference_id};WT=true"
                        if barcode_id:
                            wt_info += f";BARCODE_ID={barcode_id}"
                        outfile.write(f"{reference_id}\t0\t.\t.\t.\t.\tWT\t{wt_info}\n")

                except Exception as e:
                    print(f"Error processing {vcf_file}: {e}")
                    continue

        print(f"Combined VCF written to: {output_vcf}")
        return True

    except Exception as e:
        print(f"Error combining VCF files: {e}")
        return False

def main():
    # Configuration
    consensus_dir = '/Volumes/Matt115A1TB_1/temp-dict-epgh11/simple_consensus_results'
    reference_file = 'GH11_epPCR/reference.fasta'
    output_dir = '/Volumes/Matt115A1TB_1/temp-dict-epgh11/sensitive_variant_results'
    combined_vcf = '/Volumes/Matt115A1TB_1/temp-dict-epgh11/combined_variants_sensitive.vcf'
    
    # Use 4 threads for parallel processing
    max_workers = 4
    
    print(f"Starting SENSITIVE variant calling pipeline...")
    print(f"This will call ALL variants, including single mismatches!")
    print(f"Consensus directory: {consensus_dir}")
    print(f"Reference file: {reference_file}")
    print(f"Output directory: {output_dir}")
    print(f"Combined VCF: {combined_vcf}")
    
    # Ensure output directory exists
    os.makedirs(output_dir, exist_ok=True)
    
    # Get list of consensus files
    consensus_files = []
    for file in os.listdir(consensus_dir):
        if file.startswith('.'):
            continue
        if file.endswith('_consensus.fasta'):
            consensus_files.append(os.path.join(consensus_dir, file))
    
    total_consensus = len(consensus_files)
    print(f"Found {total_consensus:,} consensus files to process")
    
    # Track progress
    success_count = 0
    failed_count = 0
    start_time = time.time()
    
    # Thread-safe progress tracking
    progress_lock = threading.Lock()
    
    def update_progress():
        nonlocal success_count, failed_count
        with progress_lock:
            processed = success_count + failed_count
            elapsed_time = time.time() - start_time
            rate = processed / elapsed_time if elapsed_time > 0 else 0
            
            # Calculate ETA
            if rate > 0:
                remaining = total_consensus - processed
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
            progress_percent = (processed / total_consensus) * 100
            bar_length = 50
            filled_length = int(bar_length * processed // total_consensus)
            bar = '█' * filled_length + '-' * (bar_length - filled_length)
            
            # Print progress line
            progress_line = (f"\rProgress: |{bar}| {progress_percent:.1f}% "
                           f"({processed:,}/{total_consensus:,}) | "
                           f"Success: {success_count:,} | Failed: {failed_count:,} | "
                           f"Rate: {rate:.1f} consensus/s | ETA: {eta_str} | "
                           f"Elapsed: {elapsed_str}")
            
            print(progress_line, end='', flush=True)
    
    # Process consensus files in parallel
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = [executor.submit(process_consensus_file_sensitive, consensus_file, reference_file, output_dir) for consensus_file in consensus_files]
        
        # Process completed jobs
        for future in futures:
            result = future.result()
            
            with progress_lock:
                if "SUCCESS" in result:
                    success_count += 1
                else:
                    failed_count += 1
                    if failed_count <= 10:  # Only show first 10 failures
                        print(f"\nFailed: {result}")
            
            update_progress()
    
    # Combine VCF files
    print(f"\n\nCombining VCF files...")
    combine_success = combine_vcf_files(output_dir, combined_vcf)
    
    # Final summary
    total_time = time.time() - start_time
    print(f"\nSensitive variant calling pipeline completed!")
    print(f"Total consensus processed: {total_consensus:,}")
    print(f"Successful: {success_count:,}")
    print(f"Failed: {failed_count:,}")
    print(f"Total time: {total_time/60:.1f} minutes")
    print(f"Average rate: {total_consensus/total_time:.1f} consensus/second")
    print(f"Individual VCF files: {output_dir}")
    if combine_success:
        print(f"Combined VCF: {combined_vcf}")
    else:
        print("Failed to create combined VCF")

if __name__ == "__main__":
    main()

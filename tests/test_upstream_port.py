import csv
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

from uht_DMSlibrarian import (
    cli,
    fitness_analysis,
    ngs_count,
    sensitive_variant_pipeline,
    simple_consensus_pipeline,
    vcf2csv_detailed,
)


def test_umi_probe_alignment_and_downstream_offset(tmp_path):
    probe = "CAGTCAGTCAGTCAGTCAGTCAGT"  # 24 bp, non-palindromic
    umi = "A" * 12 + "C" * 12  # 24 bp
    probe_file = tmp_path / "probe.fasta"
    probe_file.write_text(f">probe\n{probe}\n", encoding="utf-8")

    # Read 1: forward, 1 mismatch inside probe, UMI immediately downstream & flush with read end
    probe_mut = probe[:10] + ("T" if probe[10] != "T" else "G") + probe[11:]
    read_fwd = "GGGG" + probe_mut + umi

    # Read 2: reverse complement of (umi + probe) -> upstream UMI in reverse read (extract_right on rev probe)
    from Bio.Seq import Seq
    read_rev_up = str(Seq(umi + probe).reverse_complement())

    fastq = tmp_path / "reads.fastq"
    fastq.write_text(
        f"@r_fwd\n{read_fwd}\n+\n{'I' * len(read_fwd)}\n",
        encoding="utf-8",
    )
    out_down = tmp_path / "umis_down.fasta"
    script = os.path.join(os.path.dirname(cli.__file__), "UMIC_seq.py")
    res = subprocess.run(
        [
            sys.executable,
            script,
            "UMIextract",
            "-i",
            str(fastq),
            "-o",
            str(out_down),
            "--probe",
            str(probe_file),
            "--umi_loc",
            "down",
            "--umi_len",
            "24",
            "--min_probe_score",
            "22",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [l.strip() for l in out_down.read_text(encoding="utf-8").splitlines() if l.strip()]
    assert lines == [">r_fwd orientation=forward", umi]

    fastq_up = tmp_path / "reads_up.fastq"
    fastq_up.write_text(
        f"@r_rev\n{read_rev_up}\n+\n{'I' * len(read_rev_up)}\n",
        encoding="utf-8",
    )
    out_up = tmp_path / "umis_up.fasta"
    subprocess.run(
        [
            sys.executable,
            script,
            "UMIextract",
            "-i",
            str(fastq_up),
            "-o",
            str(out_up),
            "--probe",
            str(probe_file),
            "--umi_loc",
            "up",
            "--umi_len",
            "24",
            "--min_probe_score",
            "24",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    lines_up = [l.strip() for l in out_up.read_text(encoding="utf-8").splitlines() if l.strip()]
    assert lines_up == [">r_rev orientation=reverse", umi]


def test_consensus_up_to_date_rejects_empty_or_stale(tmp_path):
    cluster = tmp_path / "cluster_1.fasta"
    cons = tmp_path / "cluster_1_consensus.fasta"
    cluster.write_text(">r1\nACGT\n", encoding="utf-8")

    # 0-byte consensus from crashed run must not be reused
    cons.write_text("", encoding="utf-8")
    assert not simple_consensus_pipeline.is_consensus_up_to_date(str(cons), str(cluster))

    # Header-only consensus must not be reused
    cons.write_text(">consensus\n", encoding="utf-8")
    assert not simple_consensus_pipeline.is_consensus_up_to_date(str(cons), str(cluster))

    # Valid consensus newer than cluster is reused
    cons.write_text(">consensus\nACGT\n", encoding="utf-8")
    now = os.path.getmtime(cons)
    os.utime(cluster, (now - 10, now - 10))
    os.utime(cons, (now, now))
    assert simple_consensus_pipeline.is_consensus_up_to_date(str(cons), str(cluster))

    # Older consensus than cluster is stale
    os.utime(cluster, (now + 10, now + 10))
    assert not simple_consensus_pipeline.is_consensus_up_to_date(str(cons), str(cluster))


def test_sam_extraction_skips_supplementary_and_tracks_gene_status_and_barcodes(tmp_path):
    ref_seq = "ATGGGGCCCTTTAAA"  # 5 codons: M G P F K
    ref_fa = tmp_path / "ref.fasta"
    ref_fa.write_text(f">geneA\n{ref_seq}\n", encoding="utf-8")

    # Primary alignment has 1 SNV at pos 4 (G->A => G2R) and 3bp deletion of CCC (pos 6 anchor G, ref GCCC -> alt G => P3del)
    # Supplementary alignment (flag 2048) has spurious mismatch at pos 13 that must be ignored
    sam = tmp_path / "test.sam"
    sam.write_text(
        "\n".join(
            [
                "@HD\tVN:1.6",
                f"@SQ\tSN:geneA\tLN:{len(ref_seq)}",
                "cons1\t0\tgeneA\t1\t60\t6M3D6M\t*\t0\t0\tATGAGGTTTAAA\t*",
                "cons1\t2048\tgeneA\t13\t60\t3M\t*\t0\t0\tCCC\t*",
                "",
            ]
        ),
        encoding="utf-8",
    )
    vcf_dir = tmp_path / "variants"
    vcf_dir.mkdir()
    vcf_1 = vcf_dir / "cluster_1_consensus.vcf"
    count = sensitive_variant_pipeline.extract_variants_from_sam(
        str(sam), str(ref_fa), str(vcf_1), reference_id="geneA", include_indels=True, barcode_id="BC1"
    )
    assert count == 2
    vcf_text = vcf_1.read_text(encoding="utf-8")
    assert "##gene_status=FULL" in vcf_text
    assert "##barcode=BC1" in vcf_text
    assert "BARCODE_ID=BC1" in vcf_text
    assert "\t13\t" not in vcf_text

    # Unmapped SAM -> gene_status=ABSENT
    sam_unmapped = tmp_path / "unmapped.sam"
    sam_unmapped.write_text("cons2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n", encoding="utf-8")
    vcf_2 = vcf_dir / "cluster_2_consensus.vcf"
    assert sensitive_variant_pipeline.extract_variants_from_sam(
        str(sam_unmapped), str(ref_fa), str(vcf_2), reference_id="geneA", barcode_id="BC2"
    ) == 0
    assert "##gene_status=ABSENT" in vcf_2.read_text(encoding="utf-8")

    # WT SAM -> 0 variants, gene_status=FULL
    sam_wt = tmp_path / "wt.sam"
    sam_wt.write_text(f"cons3\t0\tgeneA\t1\t60\t15M\t*\t0\t0\t{ref_seq}\t*\n", encoding="utf-8")
    vcf_3 = vcf_dir / "cluster_3_consensus.vcf"
    assert sensitive_variant_pipeline.extract_variants_from_sam(
        str(sam_wt), str(ref_fa), str(vcf_3), reference_id="geneA", barcode_id="BC3"
    ) == 0

    # Combine VCF inside same directory (must not ingest itself)
    combined_in_dir = vcf_dir / "combined_variants.vcf"
    assert sensitive_variant_pipeline.combine_vcf_files(str(vcf_dir), str(combined_in_dir))
    assert cli.count_vcf_variants(str(combined_in_dir)) == 2

    # Run detailed analysis and verify sequence-specific indel notation, WT, NO_GENE, and barcodes
    out_csv = tmp_path / "analysis" / "detailed.csv"
    assert vcf2csv_detailed.vcf_to_csv_detailed(str(combined_in_dir), str(ref_fa), str(out_csv))
    rows = {r["name"]: r for r in csv.DictReader(out_csv.open(encoding="utf-8"))}
    assert rows["cluster_1_consensus"]["mutations"] == "G2R+P3del"
    assert rows["cluster_1_consensus"]["barcode_id"] == "BC1"
    assert rows["cluster_2_consensus"]["mutations"] == "NO_GENE"
    assert rows["cluster_2_consensus"]["barcode_id"] == "BC2"
    assert rows["cluster_3_consensus"]["mutations"] == "WT"
    assert rows["cluster_3_consensus"]["barcode_id"] == "BC3"

    # Verify ngs_count haplotype annotation agrees with detailed.csv
    hap_rows, _ = ngs_count.collect_haplotype_rows(str(vcf_dir), ref_seq)
    # Wait: combined_variants.vcf shouldn't be in variants_dir during ngs_count, remove it first
    combined_in_dir.unlink()
    hap_rows, _ = ngs_count.collect_haplotype_rows(str(vcf_dir), ref_seq)
    by_name = {name: (aa_muts, aa_seq) for name, _m, aa_muts, aa_seq, _r in hap_rows}
    assert by_name["cluster_1_consensus"] == ("G2R+P3del", "MRFK")
    assert by_name["cluster_2_consensus"] == ("NO_GENE", "")
    assert by_name["cluster_3_consensus"] == ("WT", "MGPFK")


def test_partial_realignment_and_multi_snv_codon_and_adjacent_indel(tmp_path):
    # Multi-SNV in codon 1 (ATG -> GCG = M1A) + insertion after base 3 (G -> GTTT = M1insMF) + SNV in codon 3 (CCC -> GCC = P3A)
    ref_seq = "ATGGGGCCC"  # M G P
    ref_fa = tmp_path / "ref.fasta"
    ref_fa.write_text(f">geneA\n{ref_seq}\n", encoding="utf-8")

    combined = tmp_path / "combined.vcf"
    combined.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "geneA\t1\t.\tA\tG\t30\tPASS\tCLUSTER=c1;REFERENCE_ID=geneA",
                "geneA\t2\t.\tT\tC\t30\tPASS\tCLUSTER=c1;REFERENCE_ID=geneA",
                "geneA\t3\t.\tG\tGTTT\t30\tPASS\tCLUSTER=c1;REFERENCE_ID=geneA",
                "geneA\t7\t.\tC\tG\t30\tPASS\tCLUSTER=c1;REFERENCE_ID=geneA",
                "",
            ]
        ),
        encoding="utf-8",
    )
    out_csv = tmp_path / "detailed.csv"
    assert vcf2csv_detailed.vcf_to_csv_detailed(str(combined), str(ref_fa), str(out_csv))
    rows = list(csv.DictReader(out_csv.open(encoding="utf-8")))
    assert len(rows) == 1
    assert rows[0]["mutations"] == "M1A+M1insMF+P3A"
    assert rows[0]["mutation_count"] == "3"
    assert rows[0]["consensus_protein"] == "AFGA"

    demux_rows = list(csv.DictReader((tmp_path / "detailed_mutations.csv").open(encoding="utf-8")))
    missense = [r for r in demux_rows if r["mutation"] == "M1A"]
    assert len(missense) == 1
    assert missense[0]["dna_mutation"] == "A1G+T2C"

    # Partial minimap2 VCF rescued by realign_partial_globally
    long_ref = "ATGGGGCCCTTTAAATTTCCCGGGAAATTT"  # 30 bp
    # Consensus has flank + mutated start (ATG->GTG) + 6 bp deletion in middle + end + flank
    mutated_gene = "GTGGGG" + "AAATTTCCCGGGAAATTT"
    cons_fa = tmp_path / "partial_cons.fasta"
    cons_fa.write_text(f">c_part\nTTTTT{mutated_gene}AAAAA\n", encoding="utf-8")
    partial_vcf = tmp_path / "partial.vcf"
    partial_vcf.write_text(
        "##fileformat=VCFv4.2\n##reference=geneLong\n##barcode=BC9\n##gene_status=PARTIAL\n##gene_span=13-30\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n",
        encoding="utf-8",
    )
    n_vars = sensitive_variant_pipeline.realign_partial_globally(
        str(cons_fa), long_ref, str(partial_vcf), reference_id="geneLong", include_indels=True, barcode_id="BC9"
    )
    assert n_vars == 2
    realigned_txt = partial_vcf.read_text(encoding="utf-8")
    assert "##gene_status=FULL_REALIGNED" in realigned_txt
    assert "BARCODE_ID=BC9" in realigned_txt


def test_ngs_count_ambiguous_umi_and_single_end(tmp_path):
    ref_seq = "ATGGGGCCC"
    ref_fa = tmp_path / "ref.fasta"
    ref_fa.write_text(f">ref\n{ref_seq}\n", encoding="utf-8")
    probe_fa = tmp_path / "probe.fasta"
    probe_fa.write_text(">probe\nACGTACGT\n", encoding="utf-8")

    umi_shared_conflict = "AAACCCGGGTTT"  # shared by WT and G2R -> AMBIGUOUS
    umi_shared_same = "TTTGGGCCCAAA"      # shared by two WT clusters -> counted
    umi_unique_mut = "CCCAAATTTGGG"       # unique to P3A -> counted

    cons_dir = tmp_path / "consensus"
    var_dir = tmp_path / "variants"
    cons_dir.mkdir()
    var_dir.mkdir()

    (cons_dir / "c_wt1.fasta").write_text(f">c_wt1\n{umi_shared_conflict}{umi_shared_same}\n", encoding="utf-8")
    (cons_dir / "c_wt2.fasta").write_text(f">c_wt2\n{umi_shared_same}GGGGGGGGGGGG\n", encoding="utf-8")
    (cons_dir / "c_mut1.fasta").write_text(f">c_mut1\n{umi_shared_conflict}CCCCCCCCCCCC\n", encoding="utf-8")
    (cons_dir / "c_mut2.fasta").write_text(f">c_mut2\n{umi_unique_mut}TTTTTTTTTTTT\n", encoding="utf-8")

    vcf_header = "##fileformat=VCFv4.2\n##reference=ref\n##gene_status=FULL\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    (var_dir / "c_wt1.vcf").write_text(vcf_header, encoding="utf-8")
    (var_dir / "c_wt2.vcf").write_text(vcf_header, encoding="utf-8")
    (var_dir / "c_mut1.vcf").write_text(vcf_header + "ref\t4\t.\tG\tA\t30\tPASS\tDP=1\n", encoding="utf-8")
    (var_dir / "c_mut2.vcf").write_text(vcf_header + "ref\t7\t.\tC\tG\t30\tPASS\tDP=1\n", encoding="utf-8")

    pools_dir = tmp_path / "pools"
    pool1 = pools_dir / "pool1"
    hidden_pool = pools_dir / ".hidden_pool"
    pool1.mkdir(parents=True)
    hidden_pool.mkdir(parents=True)

    # 1-mismatch read tying between c_wt2 (GGGGGGGGGGGG) and c_mut1 (CCCCCCCCCCCC)? Let's test exact conflict + 1-mismatch tie:
    # Read 1: umi_shared_conflict (exact conflict -> ambiguous)
    # Read 2: umi_shared_same (shared by c_wt1 and c_wt2, both WT -> matched!)
    # Read 3: 1 mismatch from umi_unique_mut ("ACCAAATTTGGG") -> matched to c_mut2!
    fq = pool1 / "reads.fastq"
    reads = [umi_shared_conflict, umi_shared_same, "ACCAAATTTGGG"]
    fq.write_text(
        "".join(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n" for i, r in enumerate(reads)),
        encoding="utf-8",
    )

    out_csv = tmp_path / "new_out_dir" / "counts.csv"
    assert ngs_count.run_ngs_count(
        str(pools_dir),
        str(cons_dir),
        str(var_dir),
        str(probe_fa),
        umi_len=12,
        umi_loc="up",
        output_csv=str(out_csv),
        reference_fasta_or_manager=str(ref_fa),
        left_ignore=0,
        right_ignore=0,
        umi_mismatches=1,
        reads="single",
    )

    metrics = json.loads((out_csv.parent / "ngs_count_metrics.json").read_text(encoding="utf-8"))
    assert len(metrics["pools"]) == 1  # .hidden_pool ignored
    assert metrics["global_umi_extracted"] == 3
    assert metrics["global_umi_matched"] == 2
    assert metrics["global_umi_ambiguous"] == 1

    merged = pd.read_csv(out_csv.parent / "merged_on_nonsyn_counts.csv")
    counts_by_aa = dict(zip(merged["AA_MUTATIONS"], merged["pool1"]))
    assert counts_by_aa["WT"] == 1
    assert counts_by_aa["P3A"] == 1
    assert counts_by_aa["G2R"] == 0


def test_fitness_pseudocount_zero_frameshift_hamming_and_single_only_aa_filter(tmp_path):
    merged_csv = tmp_path / "merged_on_nonsyn_counts.csv"
    df = pd.DataFrame(
        [
            {"REFERENCE_ID": "ref", "AA_MUTATIONS": "WT", "AA_SEQUENCE": "MGPFK", "CONSENSUS_IDS": "c0", "NUC_MUTATIONS": "", "in1": 100, "in2": 100, "out1": 100, "out2": 100},
            {"REFERENCE_ID": "ref", "AA_MUTATIONS": "G2S", "AA_SEQUENCE": "MSPFK", "CONSENSUS_IDS": "c1", "NUC_MUTATIONS": "", "in1": 50, "in2": 50, "out1": 100, "out2": 0},
            {"REFERENCE_ID": "ref", "AA_MUTATIONS": "G2S+K5A", "AA_SEQUENCE": "MSPFA", "CONSENSUS_IDS": "c2", "NUC_MUTATIONS": "", "in1": 50, "in2": 50, "out1": 5, "out2": 5},
            {"REFERENCE_ID": "ref", "AA_MUTATIONS": "K5S+frameshift_3", "AA_SEQUENCE": "MG*", "CONSENSUS_IDS": "c3", "NUC_MUTATIONS": "", "in1": 50, "in2": 50, "out1": 1, "out2": 1},
            {"REFERENCE_ID": "ref", "AA_MUTATIONS": "frameshift_2", "AA_SEQUENCE": "M*", "CONSENSUS_IDS": "c4", "NUC_MUTATIONS": "", "in1": 50, "in2": 50, "out1": 2, "out2": 3},
            {"REFERENCE_ID": "ref", "AA_MUTATIONS": "P3*", "AA_SEQUENCE": "MG*", "CONSENSUS_IDS": "c5", "NUC_MUTATIONS": "", "in1": 50, "in2": 50, "out1": 1, "out2": 2},
        ]
    )
    df.to_csv(merged_csv, index=False)

    out_dir = tmp_path / "fitness_out"
    assert fitness_analysis.run_fitness_analysis(
        str(merged_csv),
        str(out_dir),
        input_pools=["in1", "in2"],
        output_pools=["out1", "out2"],
        min_input=10,
        aa_filter="S",
        fit_error_model=False,
        report_html=False,
        pseudocount=0,
    )

    res_text = (out_dir / "fitness_analysis_results.csv").read_text(encoding="utf-8")
    assert "#NA" in res_text  # G2S replicate 2 has 0 output reads -> #NA
    res = pd.read_csv(out_dir / "fitness_analysis_results.csv", na_values=["#NA"])
    by_mut = res.set_index("AA_MUTATIONS")

    # K5S+frameshift_3 must have hamming == 2 (not 1!) so it never pollutes single-mutant plots
    assert by_mut.loc["K5S+frameshift_3", "hamming"] == 2
    assert by_mut.loc["frameshift_2", "hamming"] == 1
    assert bool(by_mut.loc["frameshift_2", "has_frameshift"]) is True
    assert bool(by_mut.loc["frameshift_2", "other"]) is False

    # With pseudocount=0, G2S fitness_2 is NaN and fitness_avg equals fitness_1
    assert np.isnan(by_mut.loc["G2S", "fitness_2"])
    assert np.isclose(by_mut.loc["G2S", "fitness_avg"], by_mut.loc["G2S", "fitness_1"])

    # Plots generated without crashing on NaN fitness, and mutability_plot_S.png exists
    assert (out_dir / "mutability_plot_S.png").exists()
    assert (out_dir / "fitness_distributions.png").exists()

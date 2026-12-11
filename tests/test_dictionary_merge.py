import csv

from uht_DMSlibrarian.dictionary_merge import merge_dictionary_outputs


def _write_text(path, content):
    path.write_text(content, encoding="utf-8")


def _make_dictionary(base, cluster_numbers):
    consensus_dir = base / "consensus"
    variants_dir = base / "variants"
    consensus_dir.mkdir(parents=True)
    variants_dir.mkdir(parents=True)

    for number in cluster_numbers:
        consensus_name = f"cluster_{number}_consensus"
        _write_text(
            consensus_dir / f"{consensus_name}.fasta",
            f">{consensus_name}\nACGT\n",
        )
        _write_text(
            variants_dir / f"{consensus_name}.vcf",
            "\n".join(
                [
                    "##fileformat=VCFv4.2",
                    "##reference=refA",
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                    f"refA\t{number}\t.\tA\tG\t.\tPASS\tREFERENCE_ID=refA",
                    "",
                ]
            ),
        )

    _write_text(base / "combined_variants.vcf", "placeholder\n")


def _write_csv(path, fieldnames, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def test_merge_dictionary_outputs_renumbers_smaller_dictionary(tmp_path):
    dict_a = tmp_path / "dict_a"
    dict_b = tmp_path / "dict_b"
    output_dir = tmp_path / "merged"

    _make_dictionary(dict_a, [1, 2])
    _make_dictionary(dict_b, [1])

    _write_csv(
        dict_a / "detailed_mutations.csv",
        ["name", "value"],
        [{"name": "cluster_1_consensus", "value": "a1"}],
    )
    _write_csv(
        dict_b / "detailed_mutations.csv",
        ["name", "value"],
        [{"name": "cluster_1_consensus", "value": "b1"}],
    )
    _write_csv(
        dict_a / "detailed_mutations_mutations.csv",
        ["cluster_name", "mutation"],
        [{"cluster_name": "cluster_2_consensus", "mutation": "M1"}],
    )
    _write_csv(
        dict_b / "detailed_mutations_mutations.csv",
        ["cluster_name", "mutation"],
        [{"cluster_name": "cluster_1_consensus", "mutation": "M2"}],
    )

    assert merge_dictionary_outputs(str(dict_a), str(dict_b), str(output_dir))

    merged_consensus = sorted(p.name for p in (output_dir / "consensus").iterdir())
    assert merged_consensus == [
        "cluster_1_consensus.fasta",
        "cluster_2_consensus.fasta",
        "cluster_3_consensus.fasta",
    ]

    merged_variants = sorted(p.name for p in (output_dir / "variants").iterdir())
    assert merged_variants == [
        "cluster_1_consensus.vcf",
        "cluster_2_consensus.vcf",
        "cluster_3_consensus.vcf",
    ]

    combined_vcf = (output_dir / "combined_variants.vcf").read_text(encoding="utf-8")
    assert "CLUSTER=cluster_1_consensus" in combined_vcf
    assert "CLUSTER=cluster_2_consensus" in combined_vcf
    assert "CLUSTER=cluster_3_consensus" in combined_vcf
    assert combined_vcf.count("CLUSTER=cluster_1_consensus") == 1

    with (output_dir / "detailed_mutations.csv").open("r", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["name"] for row in rows] == [
        "cluster_1_consensus",
        "cluster_3_consensus",
    ]

    with (output_dir / "detailed_mutations_mutations.csv").open("r", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["cluster_name"] for row in rows] == [
        "cluster_2_consensus",
        "cluster_3_consensus",
    ]

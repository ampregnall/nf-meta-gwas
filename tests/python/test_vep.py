"""prepare_vep_input.py and annotate_credset_vep.py"""

import pandas as pd


def credset(tmp_path, rows):
    path = tmp_path / "credset.txt"
    table = pd.DataFrame(rows, columns=["SNPID", "CHR", "POS", "EA", "NEA", "BF_PIP"])
    table.to_csv(path, sep="\t", index=False)
    return path


def test_vcf_has_every_variant_once_with_nea_as_the_reference(tmp_path, run_script):
    path = credset(tmp_path, [
        ("10:20000000:C:T", 10, 20000000, "T", "C", 0.1),
        ("2:500:A:AT", 2, 500, "AT", "A", 0.2),
        ("2:500:ATG:A", 2, 500, "A", "ATG", 0.3),
        ("2:500:A:AT", 2, 500, "AT", "A", 0.2),  # in two overlapping loci
    ])
    run_script("prepare_vep_input.py", "--credset", path, "--output", "out.vcf")
    lines = (tmp_path / "out.vcf").read_text().splitlines()
    assert lines[0].startswith("##fileformat=VCF")
    assert [line.split("\t")[:5] for line in lines[2:]] == [
        ["2", "500", "2:500:A:AT", "A", "AT"],
        ["2", "500", "2:500:ATG:A", "ATG", "A"],
        ["10", "20000000", "10:20000000:C:T", "C", "T"],
    ]


def test_credset_gets_only_the_picked_consequence(tmp_path, run_script):
    path = credset(tmp_path, [("1:5:A:G", 1, 5, "G", "A", 0.9), ("1:6:A:G", 1, 6, "G", "A", 0.1)])
    (tmp_path / "vep.tab").write_text(
        "## VEP\n"
        "#Uploaded_variation\tGene\tSYMBOL\tConsequence\tIMPACT\tVARIANT_CLASS\tPICK\tCADD_PHRED\n"
        "1:5:A:G\tENSG2\tNEAR\tupstream_gene_variant\tMODIFIER\tSNV\t-\t20\n"
        "1:5:A:G\tENSG1\tHIT\tmissense_variant\tMODERATE\tSNV\t1\t20\n"
    )
    run_script("annotate_credset_vep.py", "--credset", path, "--vep_output", "vep.tab", "--output", "out.txt")
    out = pd.read_csv(tmp_path / "out.txt", sep="\t")
    assert out["SNPID"].tolist() == ["1:5:A:G", "1:6:A:G"]
    assert out["VEP_SYMBOL"].fillna("").tolist() == ["HIT", ""]

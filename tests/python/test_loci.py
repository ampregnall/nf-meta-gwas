"""collect_lead_variants.py and annotate_loci.py"""

import pandas as pd
import pytest

LEAD = ["CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "GENE"]


@pytest.fixture
def collect(run_script, tmp_path):
    def run(**populations):
        files = []
        for pop, rows in populations.items():
            files.append(tmp_path / f"T-{pop}.lead.variants.txt")
            pd.DataFrame(rows, columns=LEAD).to_csv(files[-1], sep="\t", index=False)
        run_script("collect_lead_variants.py", "--inputs", *files, "--phenotype", "T", "--output", "T")
        return pd.read_csv(tmp_path / "T.locus_summary.txt", sep="\t")

    return run


def lead(chrom, pos, z=6.0, p=1e-9, gene="G"):
    return (chrom, pos, "G", "A", z * 0.01, 0.01, p, gene)


def test_windows_that_touch_are_one_locus_and_others_are_separate(collect):
    # Windows are 500 kb on each side, so they touch when leads are 1 Mb apart
    res = collect(all=[lead(1, 1_000_000), lead(1, 2_000_000), lead(1, 3_000_001), lead(2, 1_000_000)])
    assert res[["CHR", "LOCUS_START", "LOCUS_END"]].values.tolist() == [
        [1, 500_000, 2_500_000], [1, 2_500_001, 3_500_001], [2, 500_000, 1_500_000],
    ]


def test_windows_stop_at_the_start_of_the_chromosome(collect):
    assert collect(all=[lead(1, 100_000)]).loc[0, "LOCUS_START"] == 0


def test_population_specific_means_not_in_eur_or_all(collect):
    res = collect(
        all=[lead(1, 1_000_000)],
        eur=[lead(2, 1_000_000)],
        afr=[lead(1, 1_100_000), lead(3, 1_000_000)],
        eas=[lead(3, 1_100_000)],
    )
    assert res["POPULATIONS"].tolist() == ["afr;all", "eur", "afr;eas"]
    assert res["POPULATION_SPECIFIC"].tolist() == [False, False, True]


@pytest.mark.parametrize("strong_z", [60, -60])
def test_strongest_signal_is_the_lead_when_p_is_zero(collect, strong_z):
    res = collect(
        all=[lead(1, 1_000_000, z=40, p=0.0, gene="WEAK")],
        eur=[lead(1, 1_200_000, z=strong_z, p=0.0, gene="STRONG")],
    )
    assert res[["POS", "GENE"]].values.tolist() == [[1_200_000, "STRONG"]]


def test_no_lead_variants_gives_a_header_only_file(collect):
    res = collect(all=[], eur=[])
    assert res.empty and "LOCUS_START" in res.columns


@pytest.fixture
def annotate(run_script, tmp_path):
    loci = pd.DataFrame(
        [(i, i + 1, 500_000, 1_500_000, 1_000_000, f"LEAD{i}") for i in range(4)],
        columns=["LOCUS", "CHR", "LOCUS_START", "LOCUS_END", "POS", "GENE"],
    )
    loci.to_csv(tmp_path / "loci.txt", sep="\t", index=False)

    def run(**flames):
        args = []
        for pop, rows in flames.items():
            (tmp_path / pop).mkdir()
            pd.DataFrame(
                [(i, f"flames-annotate/FLAMES_annotated_{locus}.txt", gene, score)
                 for i, (locus, gene, score) in enumerate(rows)],
                columns=["locus", "filename", "symbol", "FLAMES_scaled"],
            ).to_csv(tmp_path / pop / "FLAMES_scores.pred", sep="\t", index=False)
            args.append(f"{pop}={tmp_path / pop}")
        run_script("annotate_loci.py", "--locus_summary", "loci.txt", "--flames", *args, "--output", "o.txt")
        res = pd.read_csv(tmp_path / "o.txt", sep="\t")
        return list(zip(res["PRIORITIZED_GENE"], res["PRIORITIZATION_METHOD"]))

    return run


def test_flames_genes_are_matched_by_position_not_by_flames_locus_number(annotate):
    # FLAMES numbers its files 0, 1, ... in its own order, for each population
    assert annotate(all=[("3:1000000", "GENE_C", 0.5), ("1:900000", "GENE_A", 0.6)]) == [
        ("GENE_A", "FLAMES"), ("LEAD1", "NEAREST_GENE"),
        ("GENE_C", "FLAMES"), ("LEAD3", "NEAREST_GENE"),
    ]


def test_flames_uses_all_first_then_the_highest_score(annotate):
    res = annotate(
        eur=[("1:1000000", "EUR_1", 0.9), ("2:1000000", "EUR_2", 0.4)],
        all=[("1:1000000", "ALL_1", 0.3)],
        afr=[("2:1000000", "AFR_2", 0.7)],
    )
    assert res[:2] == [("ALL_1", "FLAMES"), ("AFR_2", "FLAMES")]


def test_flames_genes_outside_every_locus_are_ignored(annotate):
    assert annotate(all=[("1:1500001", "OUTSIDE", 0.9)])[0] == ("LEAD0", "NEAREST_GENE")

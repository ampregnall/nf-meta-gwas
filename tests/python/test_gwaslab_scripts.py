"""ldsc.py, munge_sumstats.py, and lead_variants.py (these need gwaslab)"""

import gzip

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("gwaslab")


# ---- ldsc.py

def sumstats():
    return pd.DataFrame({"BETA": [0.10, -0.90], "SE": [0.05, 0.01], "Z": [2.0, -90.0],
                         "P": [0.0455, 0.0], "MLOG10P": [1.342, 999.0]})


def test_ldsc_intercept_above_one_increases_se(load_script):
    df = sumstats()
    load_script("ldsc").correct_for_intercept(df, "4.0")  # SE doubles, so Z halves
    assert df["SE"].tolist() == pytest.approx([0.10, 0.02])
    assert df["Z"].tolist() == pytest.approx([1.0, -45.0])
    assert df["P"].tolist() == pytest.approx([0.3173105, 0.0])
    assert df["MLOG10P"].tolist() == pytest.approx([0.4985155, 441.47465], rel=1e-5)


@pytest.mark.parametrize("intercept", [1.0, 0.95])
def test_ldsc_intercept_of_one_or_less_changes_nothing(load_script, intercept):
    df = sumstats()
    load_script("ldsc").correct_for_intercept(df, intercept)
    pd.testing.assert_frame_equal(df, sumstats())


def test_ldsc_correction_does_not_add_mlog10p(load_script):
    df = sumstats().drop(columns="MLOG10P")
    load_script("ldsc").correct_for_intercept(df, 4.0)
    assert "MLOG10P" not in df.columns


# ---- munge_sumstats.py

OVERRIDES = "chrom=chr,pos=bp,ea=A1,nea=A2,beta=b,se=stderr,eaf=freq"


def test_col_overrides_are_parsed(load_script):
    parse = load_script("munge_sumstats").parse_col_overrides
    expected = {"chrom": "chr", "pos": "bp", "ea": "A1", "nea": "A2", "beta": "b",
                "se": "stderr", "eaf": "freq"}
    assert parse(OVERRIDES) == expected
    assert parse(f" {OVERRIDES.replace(',', ' , ')} , N = n_total") == {**expected, "n": "n_total"}
    assert parse("") == parse("  ") == parse(None) == {}


@pytest.mark.parametrize("text, message", [
    (OVERRIDES + ",oops", "missing '='"),
    (OVERRIDES + ",colour=red", "Unknown override key 'colour'"),
    (OVERRIDES.replace(",eaf=freq", ""), r"missing required keys: \['eaf'\]"),
])
def test_invalid_col_overrides_are_rejected(load_script, text, message):
    with pytest.raises(ValueError, match=message):
        load_script("munge_sumstats").parse_col_overrides(text)


# ---- lead_variants.py

@pytest.fixture
def find_leads(run_script, tmp_path):
    peaks = [(1, 50_000_000, "GENE1"), (2, 60_000_000, "GENE2")]
    with gzip.open(tmp_path / "genes.gtf.gz", "wt") as f:
        for chrom, pos, gene in peaks:
            f.write(f'{chrom}\tensembl\tgene\t{pos - 9000}\t{pos + 9000}\t.\t+\t.\t'
                    f'gene_id "ENSG{chrom}"; gene_name "{gene}"; gene_biotype "protein_coding";\n')

    def run(max_z, binary=False):
        from scipy.stats import norm
        rows = []
        for (chrom, peak, _), zmax in zip(peaks, max_z):
            for k in range(-20, 21):
                z, pos = zmax * np.exp(-abs(k) / 8), peak + k * 5000
                rows.append((f"{chrom}:{pos}:A:G", f"rs{chrom}{pos}", chrom, pos, "G", "A", 0.3,
                             z * 0.01, 0.01, z, 2 * norm.sf(z),
                             -(np.log(2) + norm.logsf(z)) / np.log(10), 0.1, 5000))
        df = pd.DataFrame(rows, columns="SNPID rsID CHR POS EA NEA EAF BETA SE Z P MLOG10P I2 N".split())
        if binary:
            df["N_CASE"], df["N_CONTROL"] = 1000, 4000
        df.to_csv(tmp_path / "in.txt.gz", sep="\t", index=False)
        run_script("lead_variants.py", "--input", "in.txt.gz", "--output", "T", "--phenotype", "T",
                   "--cohort", "meta", "--population", "all", "--gtf", "genes.gtf.gz")
        return pd.read_csv(tmp_path / "T.lead.variants.txt", sep="\t")

    return run


def test_lead_variants_are_found_even_when_p_is_zero(find_leads):
    res = find_leads(max_z=(45, 10))
    assert res[["CHR", "POS", "GENE"]].values.tolist() == [
        [1, 50_000_000, "GENE1"], [2, 60_000_000, "GENE2"],
    ]
    assert res.loc[0, "P"] == 0


@pytest.mark.parametrize("binary", [True, False])
def test_no_significant_variants_gives_a_header_only_file(find_leads, binary):
    res = find_leads(max_z=(3, 3), binary=binary)
    assert res.empty
    assert {"CHR", "POS", "BETA", "SE", "P", "GENE"} <= set(res.columns)
    assert ("N_CASE" in res.columns) == binary

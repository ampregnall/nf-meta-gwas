"""ldsc.py, munge_sumstats.py, and lead_variants.py (these need gwaslab)"""

import gzip

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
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


def test_each_chromosome_gets_a_file_with_the_same_column_types(load_script, tmp_path):
    data = pd.DataFrame({
        "CHR": pd.array([1, 1, 2, 23], dtype="Int64"),
        "POS": pd.array([10, 20, 30, 40], dtype="Int64"),
        "rsID": [None, None, "rs3", "rs4"],  # all missing on chromosome 1
        "EA": pd.Categorical(["A", "G", "ACGT", "T"]),
    }, index=[7, 3, 5, 1])
    load_script("ldsc").write_by_chromosome(data, str(tmp_path / "T1-C1-eur"))

    assert {f.name for f in tmp_path.iterdir()} == {f"T1-C1-eur.chr{c}.parquet" for c in range(1, 23)}
    tables = {c: pq.read_table(tmp_path / f"T1-C1-eur.chr{c}.parquet") for c in range(1, 23)}
    assert [tables[c].num_rows for c in (1, 2, 3)] == [2, 1, 0]
    assert tables[1]["POS"].to_pylist() == [10, 20]
    assert tables[2].to_pylist() == [{"CHR": 2, "POS": 30, "rsID": "rs3", "EA": "ACGT"}]
    for table in tables.values():
        assert table.schema.types == tables[2].schema.types
    assert not any(pa.types.is_dictionary(t) or pa.types.is_null(t) for t in tables[3].schema.types)


# ---- munge_sumstats.py

OVERRIDES = "chrom=chr,pos=bp,ea=A1,nea=A2,beta=b,se=stderr,eaf=freq"


def test_col_overrides_are_parsed(load_script):
    parse = load_script("munge_sumstats").parse_col_overrides
    expected = {"chrom": "chr", "pos": "bp", "ea": "A1", "nea": "A2", "beta": "b",
                "se": "stderr", "eaf": "freq"}
    assert parse(OVERRIDES) == expected
    assert parse(f" {OVERRIDES.replace(',', ' , ')} , N = n_total") == {**expected, "n": "n_total"}
    assert parse(OVERRIDES + ",n_case=cases,n_con=controls,OR=odds") == {
        **expected, "ncase": "cases", "ncontrol": "controls", "OR": "odds",
    }
    assert parse("") == parse("  ") == parse(None) == {}


def test_gwaslab_accepts_every_allowed_override(load_script, tmp_path):
    import gwaslab as gl

    munge = load_script("munge_sumstats")
    path = tmp_path / "in.txt"
    names = {key: f"my_{key}" for key in munge.ALLOWED_OVERRIDE_KEYS}
    values = {"snpid": "1:100:A:G", "rsid": "rs1", "chrom": 1, "pos": 100, "ea": "G", "nea": "A",
              "n": 900, "n_case": 300, "n_con": 600, "or": 1.5}
    pd.DataFrame({name: [values.get(key, 0.5)] for key, name in names.items()}).to_csv(
        path, sep="\t", index=False
    )

    # All together, then each optional key on its own, so one can't hide another
    optional = sorted(munge.ALLOWED_OVERRIDE_KEYS - munge.REQUIRED_OVERRIDE_KEYS)
    for keys in [optional, *[[key] for key in optional]]:
        text = ",".join(f"{k}={names[k]}" for k in [*munge.REQUIRED_OVERRIDE_KEYS, *keys])
        data = gl.Sumstats(str(path), verbose=False, **munge.parse_col_overrides(text)).data
        for key, column in {"n": "N", "n_case": "N_CASE", "n_con": "N_CONTROL", "or": "OR"}.items():
            assert (column in data.columns) == (key in keys), (keys, column)
            if key in keys:
                assert float(data[column].iloc[0]) == values[key]


@pytest.mark.parametrize("trait_type, needed, other", [
    ("binary", "N_CASE", "N"),
    ("continuous", "N", "N_CASE"),
])
def test_a_missing_sample_size_column_is_an_error(load_script, trait_type, needed, other):
    check = load_script("munge_sumstats").check_sample_size
    check(["CHR", needed], trait_type)
    with pytest.raises(ValueError, match=f"needs a {needed} column"):
        check(["CHR", other], trait_type)


def test_a_missing_sample_size_stops_the_script_before_harmonization(tmp_path):
    import subprocess
    import sys

    from conftest import BIN

    pd.DataFrame({"chr": [1], "bp": [100], "A1": ["G"], "A2": ["A"], "b": [0.1], "stderr": [0.01],
                  "freq": [0.3], "N_CASE": [300]}).to_csv(tmp_path / "in.txt", sep="\t", index=False)
    # The reference files don't exist, so reaching harmonization would give another error
    args = {"input": "in.txt", "output": "out", "type": "binary", "mac": 50, "threads": 1,
            "phenotype": "T", "cohort": "C", "population": "eur", "col_overrides": OVERRIDES}
    args.update({name: "missing" for name in ("chain", "fasta", "dbsnp", "popvcf", "ldsc")})
    result = subprocess.run(
        [sys.executable, str(BIN / "munge_sumstats.py"), *[f"--{k}={v}" for k, v in args.items()]],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert result.returncode != 0
    assert "include n_case=<column name>" in result.stderr
    assert "infer genome build" not in (result.stdout + result.stderr).lower()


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

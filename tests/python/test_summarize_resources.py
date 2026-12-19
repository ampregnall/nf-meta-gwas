"""Tests for scripts/summarize_resources.py, with made-up traces."""

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).parents[2]
SCRIPT = REPO / "scripts" / "summarize_resources.py"
FIELDS = ["hash", "process", "status", "exit", "realtime", "peak_rss", "rchar"]


@pytest.fixture(scope="module")
def mod():
    spec = importlib.util.spec_from_file_location("summarize_resources", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def task(hash, process="P", status="COMPLETED", exit="0", realtime="1m", peak_rss="1 GB", rchar="2 GB"):
    return dict(zip(FIELDS, [hash, process, status, exit, realtime, peak_rss, rchar]))


def write_trace(path, *tasks):
    lines = ["\t".join(FIELDS)] + ["\t".join(t[f] for f in FIELDS) for t in tasks]
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.mark.parametrize("text, expected", [
    ("1.5 GB", 1.5 * 1024**3), ("512 KB", 512 * 1024), ("0", 0), ("1073741824", 1024**3), ("-", None), ("", None),
])
def test_sizes(mod, text, expected):
    assert mod.parse_size(text) == expected


@pytest.mark.parametrize("text, expected", [
    ("1d 2h 3m 4s", 93784), ("1m 30s", 90), ("2.5s", 2.5), ("120ms", 0.12), ("1500", 1.5), ("-", None),
])
def test_times(mod, text, expected):
    assert mod.parse_time(text) == pytest.approx(expected)


def test_percentile_is_the_maximum_for_small_groups(mod):
    assert mod.percentile(range(1, 20), 95) == 19
    assert mod.percentile(range(1, 101), 95) == 95
    assert mod.percentile([], 95) is None


def test_resumed_tasks_are_counted_once(mod, tmp_path):
    first = write_trace(tmp_path / "trace-1.txt", task("aa/1"), task("aa/2"))
    second = write_trace(tmp_path / "trace-2.txt", task("aa/1", status="CACHED"), task("aa/3"))
    assert sorted(t["hash"] for t in mod.read_tasks([first, second])) == ["aa/1", "aa/2", "aa/3"]


def test_failed_attempts_are_counted_but_not_measured(mod):
    [row] = mod.summarize([
        task("1", peak_rss="10 GB", realtime="10m"),
        task("2", status="FAILED", exit="137", peak_rss="90 GB", realtime="90m"),
        task("3", status="FAILED", exit="1", peak_rss="80 GB"),
        task("4", peak_rss="-"),
    ], {"P": 8})
    assert (row["tasks"], row["killed"], row["other_failed"], row["measured"]) == (2, 1, 1, 1)
    assert (row["max_gb"], row["max_min"]) == (10, 10)
    assert row["suggest_gb"] == 16  # 10 GB plus 25%, rounded up to a multiple of 4


def test_munge_sumstats_is_never_lowered(mod):
    rows = mod.summarize([task("1", "MUNGE_SUMSTATS"), task("2", "FLOW:META_ANALYZE")],
                         {"MUNGE_SUMSTATS": 48, "META_ANALYZE": 48})
    assert {r["process"]: r["suggest_gb"] for r in rows} == {"MUNGE_SUMSTATS": 48, "META_ANALYZE": 4}


def test_requests_come_from_the_module_labels(mod):
    requests = mod.read_requests(REPO)
    assert requests["MUNGE_SUMSTATS"] == 48
    # Two processes in one file, and two names for one process
    assert (requests["QC_CREDSET_SIZES"], requests["QC_META_GWAS"]) == (4, 8)
    assert requests["PLOT_INPUT_GWAS"] == requests["PLOT_META_GWAS"] == requests["PLOT_GWAS"]
    assert "COLLECT_META_RESULTS" not in requests


def test_command_line(tmp_path):
    write_trace(tmp_path / "trace-1.txt", task("1", "META_ANALYZE"))
    out = tmp_path / "summary.tsv"
    subprocess.run([sys.executable, SCRIPT, tmp_path, "--tsv", out], check=True)
    assert out.read_text().splitlines()[1].split("\t")[:6] == ["META_ANALYZE", "1", "0", "0", "1", "48"]

    empty = tmp_path / "empty"
    empty.mkdir()
    result = subprocess.run([sys.executable, SCRIPT, empty], stderr=subprocess.PIPE, universal_newlines=True)
    assert result.returncode == 1 and "no trace files found" in result.stderr

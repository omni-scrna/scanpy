"""cluster-with-oracle: the probes pinned in the cases shared with
resolution_search.R (bixverse), and an exact hit through the entrypoint."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from cluster import build_adata, cluster_leiden
from resolution_search import search_resolution
from test_cluster import neighbors_h5  # noqa: F401  (fixture)

CASES = json.loads((Path(__file__).parent / "resolution_search_cases.json").read_text())


@pytest.mark.parametrize("case", CASES, ids=[c["name"] for c in CASES])
def test_matches_shared_cases(case):
    probes = []

    def at(r):
        probes.append(r)
        return list(range([k for b, k in case["breaks"] if b <= r][-1]))   # k of the last break <= r

    got = search_resolution(at, case["n"], log=lambda m: None)
    want = case["expect"]
    assert (probes, got["k"], got["resolution"]) == (want["probes"], want["k"], want["resolution"])


@pytest.mark.parametrize("flavor", ["igraph", "leidenalg"])
def test_oracle_hits_a_reachable_count(neighbors_h5, tmp_path, flavor):
    h5, ids = neighbors_h5
    adata, _ = build_adata(h5)
    k = len(set(cluster_leiden(adata, flavor, "RBConfiguration", 5.0, 42)))
    assert k > 2
    out = tmp_path / "o" / "t_clusters.tsv"
    (tmp_path / "truth_num.txt").write_text(f"{k}\n")
    subprocess.run([sys.executable, str(Path(__file__).parents[1] / "cluster_with_oracle.py"),
                    "--neighbors_h5", str(h5), "--rawdata_clusters_truth_num", str(tmp_path / "truth_num.txt"), "--random_seed", "42",
                    "--flavor", flavor, "--output_dir", str(tmp_path / "o"), "--name", "t",
                    "--output", f"clusters_tsv={out}"], check=True, cwd=tmp_path)
    rows = [line.split("\t") for line in out.read_text().splitlines()[1:]]
    assert [r[0] for r in rows] == ids and len({r[1] for r in rows}) == k

#!/usr/bin/env python3
"""CLUST_O stage: Leiden clustering (scanpy-backed) told the number of clusters.

Searches the resolution that gives the count in --rawdata_clusters_truth_num (src/resolution_search.py, the
same schedule as the other modules' cluster-with-oracle) and writes that
partition, so arms compare at matched granularity. Otherwise as cluster.py,
whose loading and clustering it reuses; only the resolution-aware partition
types are offered (Modularity has no resolution to search).
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

from obkit import cli

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE / "src"))
from cluster import STAGES, _RESOLUTION_AWARE, build_adata, cluster_leiden  # noqa: E402
from resolution_search import search_resolution  # noqa: E402
from writers import Labels, write_labels  # noqa: E402


def main():
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s")
    argv = sys.argv[1:]
    stage = "CLUST_C" if "--neighbors_corrected_h5" in argv else "CLUST"
    input_id, output_id = STAGES[stage]
    args = (
        cli.schema(str(HERE / f"src/common/schema/{stage}.json"))
        .params(
            rawdata_clusters_truth_num=str,
            random_seed=int,
            flavor=cli.param(str, choices=["igraph", "leidenalg"]),
            partition_type=cli.param(str, default="RBConfiguration",
                                     choices=sorted(_RESOLUTION_AWARE)),
        )
        .outputs(output_id)
        .parse(argv)
    )
    print(f"Full command: {' '.join(sys.argv)}")
    n = int(Path(args.rawdata_clusters_truth_num).read_text().split()[0])
    if n < 1:
        sys.exit(f"{args.rawdata_clusters_truth_num}: no positive cluster count")

    adata, cell_ids = build_adata(getattr(args, input_id))
    hit = search_resolution(
        lambda r: cluster_leiden(adata, args.flavor, args.partition_type, r, args.random_seed),
        n)
    print(f"  resolution {hit['resolution']:.5g} gives {hit['k']} clusters "
          f"(target {n}), {hit['probes']} Leiden runs")
    # under the -prof entrypoint denet drops this process's output, so the result is also a file
    Path(args.output_dir, "oracle.json").write_text(
        json.dumps({"resolution": hit["resolution"], "clusters": hit["k"], "probes": hit["probes"]}))

    out = Path(args.outputs[output_id])
    out.parent.mkdir(parents=True, exist_ok=True)
    write_labels(Labels(hit["labels"], cell_ids), out)
    print(f"  wrote: {out}")


if __name__ == "__main__":
    main()

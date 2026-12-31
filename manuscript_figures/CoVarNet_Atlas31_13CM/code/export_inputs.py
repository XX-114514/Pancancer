"""Export the saved Atlas31 CoVarNet fit's figure inputs without original sample IDs."""

import argparse
import gzip
import io
from pathlib import Path
import shlex
import subprocess
import tarfile

SERVER_SCRIPT = r'''
import csv
import io
from pathlib import Path
import subprocess
import sys
import tarfile

root = Path(sys.argv[1])
cluster = root / "cluster"
main = cluster / "assemble"
sensitivity = cluster / "assemble_corr05"

def read(path):
    with path.open(newline="") as file:
        return list(csv.reader(file, delimiter="\t"))

def table(rows):
    file = io.StringIO(newline="")
    csv.writer(file, delimiter="\t", lineterminator="\n").writerows(rows)
    return file.getvalue().encode()

frequency = read(cluster / "frequency.tsv")
units = frequency[0][2:]
samples = read(main / "sample_CM_activity.tsv")
activities = {row[0]: row[1:] for row in samples[1:]}
cmt = {row[0]: row[1] for row in read(main / "sample_CMT.tsv")[1:]}
meta = {row["unit"]: row for row in csv.DictReader(
    (cluster / "unit_meta.tsv").open(), delimiter="\t")}
assert len(units) == len(set(units)) == len(activities) == len(cmt)
assert set(units) == set(activities) == set(cmt) == set(meta)
anonymous = {unit: f"S{i:04d}" for i, unit in enumerate(units, 1)}
sample_rows = [["unit", "source", "oncotree", "CMT", *samples[0][1:]]]
sample_rows.extend([anonymous[u], meta[u]["source"], meta[u]["oncotree"],
                    cmt[u], *activities[u]] for u in units)

r_code = r"""
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(NMF))
model <- readRDS(file.path(args[1], "rank", "K13.rds"))
fq <- read.delim(file.path(args[1], "frequency.tsv"), nrows=1L, check.names=FALSE)
ids <- names(fq)[-(1:2)]
cc <- consensus(model)
stopifnot(identical(rownames(cc), ids), identical(colnames(cc), ids),
          nrun(model) == 30L, max(abs(cc*30-round(cc*30))) < 1e-8)
con <- file("/dev/stdout", "wb")
writeBin(as.raw(round(cc * 30)), con)
close(con)
"""
consensus = subprocess.run([sys.argv[2], "--vanilla", "-", str(cluster)],
                           input=r_code.encode(), stdout=subprocess.PIPE,
                           check=True).stdout
assert len(consensus) == len(units)**2
names = ("global_node.tsv", "global_edge.tsv", "each_node.tsv", "each_edge.tsv",
         "W.tsv", "rank_survey_and_paper_selection.tsv", "factor_top15_candidates.tsv",
         "CM_network_topology_and_permutation.tsv", "complete.json")
files = {name: (main / name).read_bytes() for name in names}
files.update({f"corr05_{name}": (sensitivity / name).read_bytes() for name in
              ("global_edge.tsv", "each_node.tsv", "each_edge.tsv", "complete.json")})
files["gate.tsv"] = (cluster / "gate.tsv").read_bytes()
files["node_parent.tsv"] = table(row[:2] for row in frequency)
files["sample_activity.tsv"] = table(sample_rows)
files["consensus_K13_counts.bin"] = consensus
with tarfile.open(fileobj=sys.stdout.buffer, mode="w|gz") as tar:
    for name, value in files.items():
        item = tarfile.TarInfo(name)
        item.size = len(value)
        tar.addfile(item, io.BytesIO(value))
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host", required=True)
    parser.add_argument("--source", required=True)
    parser.add_argument("--rscript", required=True)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "data")
    args = parser.parse_args()
    environment = [
        "env", "OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1",
        "MKL_NUM_THREADS=1", "NUMEXPR_NUM_THREADS=1",
    ]
    remote = shlex.join(environment + ["python3", "-", args.source, args.rscript])
    payload = subprocess.run(
        ["ssh", "-o", "BatchMode=yes", args.host, remote], input=SERVER_SCRIPT.encode(),
        stdout=subprocess.PIPE, check=True,
    ).stdout
    args.output.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(payload), mode="r:gz") as archive:
        entries = archive.getmembers()
        assert all(entry.isfile() and Path(entry.name).name == entry.name for entry in entries)
        assert not any((args.output / (entry.name + ".gz" if entry.name.endswith(".bin")
                                       else entry.name)).exists() for entry in entries)
        for entry in entries:
            contents = archive.extractfile(entry).read()
            if entry.name.endswith(".bin"):
                (args.output / (entry.name + ".gz")).write_bytes(gzip.compress(contents, mtime=0))
            else:
                (args.output / entry.name).write_bytes(contents)
    print(f"Exported {len(entries)} plot inputs")


if __name__ == "__main__":
    main()

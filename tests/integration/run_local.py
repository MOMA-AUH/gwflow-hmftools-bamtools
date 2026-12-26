"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import csv
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")


def container(work, image, *args):
    return subprocess.check_output([
        "apptainer", "exec", "--cleanenv", "--bind", f"{work}:/fixture", "--pwd", "/fixture",
        str(image), "micromamba", "run", "-p", "/opt/conda/envs/runtime", *args,
    ], text=True)


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def check(work):
    folder = work / "results" / "tumor"

    def path(metric):
        return folder / f"Case-T.bam_metric.{metric}.tsv"

    def rows(metric):
        with path(metric).open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    summary, = rows("summary")
    assert summary["TotalReads"] == "240"
    assert rows("frag_length") == [{"FragmentLength": "350", "Count": "120"}]
    assert path("flag_counts").read_text().startswith("240 + 0 in total")
    assert sum(int(r["Count"]) for r in rows("coverage")) == int(summary["TotalRegionBases"])
    assert sum(int(r["TotalReads"]) for r in rows("partition_stats") if r["Chromosome"] == "chr21") == 240
    gene, = rows("gene_coverage")
    exon, = rows("exon_coverage")
    for record in (gene, exon):
        assert (record["GeneName"], record["Chromosome"]) == ("TEST21", "chr21")
    assert int(exon["MedianDepth"]) > 0


def exercise(work):
    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        check(work)
        row, = json.loads(gwflow("status", "bamtools__tumor", "--json").stdout)["tasks"]
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run()
    gwflow("clean", "bamtools__tumor", "--delete")
    check(work)
    assert run() == first
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("cores = 1", "cores = 2"))
    changed = run()
    assert first != changed
    return {"initial_attempt": first, "changed_attempt": changed}


def setup(work, image):
    container(work, image, "python", "-Ic", (ROOT / "example/prepare.py").read_text())
    for name in ("workflow.py", "profile.toml"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_hmftools_bamtools")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-hmftools-bamtools"),
        "genomics": version("gwflow-genomics"),
        "sif_sha256": sha,
        "image_registry_ref": manifest.get("runtime", {}).get("registry_ref"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, type=Path, help="Path to the cluster's Apptainer runtime SIF")
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    image = args.image.resolve(strict=True)
    if not image.is_file():
        parser.error("--image must name a local SIF file")
    if not os.access(GWFLOW, os.X_OK) or not shutil.which("apptainer"):
        parser.error("Install gwflow in the active Python environment and put apptainer on PATH")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work, image)
    if evidence["image_registry_ref"]:
        os.environ.pop("WORKFLOW_SIF", None)
        cache = work / "image-cache"
        os.environ["GWFLOW_IMAGE_CACHE"] = str(cache)
    else:
        os.environ["WORKFLOW_SIF"] = str(image)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "2", "--max-memory", "4g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work))
            if evidence["image_registry_ref"]:
                cached, = cache.glob("*.sif")
                with cached.open("rb") as stream:
                    evidence["cached_sif_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
                assert evidence["cached_sif_sha256"] == evidence["sif_sha256"], cached
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()

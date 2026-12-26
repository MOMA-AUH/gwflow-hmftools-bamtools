import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_genomics import BamSample

from .inputs import BamToolsReference
from .resources import job_budget

_PREFIX = "/opt/conda/envs/runtime"


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


_METRICS = ("summary", "coverage", "flag_counts", "frag_length", "partition_stats",
            "gene_coverage", "exon_coverage")


@task_template
def bamtools(*, sample: BamSample, reference: BamToolsReference,
             resources: Mapping, image: str | Path | None = None) -> Task:
    """Collect HMF BamMetrics for a single GRCh38 whole-genome alignment."""
    if not isinstance(sample, BamSample):
        raise TypeError("sample must be a BamSample")
    if not isinstance(reference, BamToolsReference):
        raise TypeError("reference must be a BamToolsReference")
    options, heap = job_budget(resources)
    staged = {
        "sample.bam": sample.bam, "sample.bam.bai": sample.bai,
        "reference.fa": reference.fasta, "reference.fa.fai": reference.fai,
        "reference.dict": reference.sequence_dict, "panel.tsv": reference.driver_panel,
        "ensembl_gene_data.csv": reference.gene_data,
        "ensembl_trans_exon_data.csv": reference.trans_exon_data,
    }
    outputs = {key: f"{sample.sample_name}.bam_metric.{key}.tsv" for key in _METRICS}
    if any(len(name.encode()) > 255 for name in outputs.values()):
        raise ValueError("BAMTOOLS output name exceeds 255 bytes")
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    run = ["micromamba", "run", "-p", _PREFIX]
    checks = files(__package__).joinpath("preflight.py").read_text()
    preflight = shlex.join([*run, "python", "-Ic", checks, sample.sample_name])
    command = shlex.join([
        *run, "bamtools", f"-Xmx{heap}m", "com.hartwig.hmftools.bamtools.metrics.BamMetrics",
        "-sample", sample.sample_name, "-bam_file", "sample.bam",
        "-ref_genome", "reference.fa", "-ref_genome_version", "38",
        "-driver_gene_panel", "panel.tsv", "-ensembl_data_dir", ".",
        "-threads", str(options["cores"]), "-output_dir", "./",
    ])
    target << f"{preflight} && {command}"
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task

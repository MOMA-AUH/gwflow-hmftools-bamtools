import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_bamtools import BamSample, BamToolsReference, bamtools

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
gwf.task(
    bamtools(
        sample=BamSample("Case-T", "data/Case-T.bam", "data/Case-T.bam.bai"),
        reference=BamToolsReference(
            fasta="data/reference.fa", fai="data/reference.fa.fai",
            sequence_dict="data/reference.dict", gene_data="data/ensembl_gene_data.csv",
            trans_exon_data="data/ensembl_trans_exon_data.csv", driver_panel="data/panel.tsv",
        ),
        resources=profile["resources"],
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    key="tumor",
    result_dir="tumor",
)

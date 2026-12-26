import shlex
import unittest

from gwflow_hmftools_bamtools import BamSample, BamToolsReference, bamtools


REF = BamToolsReference("ref.fa", "ref.fai", "ref.dict", "genes", "exons", "panel.tsv")
BUDGET = dict(cores=2, memory="4g", walltime="00:20:00")


def build(**changes):
    args = dict(sample=BamSample("Case-T", "a.bam", "a.idx"), reference=REF,
                resources=BUDGET, image="/test.sif")
    return bamtools(**(args | changes))


class BamToolsTests(unittest.TestCase):
    def test_metrics_and_dependencies(self):
        task = build()
        target = task.targets["process"]
        self.assertCountEqual(target.inputs, ["a.bam", "a.idx", "ref.fa", "ref.fai",
                                              "ref.dict", "genes", "exons", "panel.tsv"])
        cmd = shlex.split(target.spec)
        self.assertIn("com.hartwig.hmftools.bamtools.metrics.BamMetrics", cmd)
        self.assertIn("-Xmx3072m", cmd)
        for option, value in (("-sample", "Case-T"), ("-threads", "2"),
                              ("-ref_genome_version", "38"), ("-bam_file", "sample.bam"),
                              ("-driver_gene_panel", "panel.tsv"), ("-ensembl_data_dir", ".")):
            self.assertEqual(cmd[cmd.index(option)+1], value)
        metrics = {"summary", "coverage", "flag_counts", "frag_length", "partition_stats",
                   "gene_coverage", "exon_coverage"}
        self.assertEqual(set(task.retained), metrics)
        self.assertCountEqual(target.outputs, [f"Case-T.bam_metric.{m}.tsv" for m in metrics])

    def test_invalid_inputs(self):
        for args in (dict(sample=None), dict(reference=None), dict(image="relative"),
                     dict(sample=BamSample("X"*250, "a", "i")), dict(resources={}),
                     dict(resources=BUDGET | {"sample": "Case-N"})):
            with self.subTest(args=args), self.assertRaises((ValueError, TypeError)):
                build(**args)

    def test_missing_panel(self):
        with self.assertRaisesRegex(ValueError, "driver_panel"):
            BamToolsReference("ref.fa", "ref.fai", "ref.dict", "genes", "exons", "")

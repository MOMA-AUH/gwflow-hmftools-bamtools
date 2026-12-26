"""Generate a small indexed BAM and a synthetic single-gene panel."""
from pathlib import Path
from random import Random
import subprocess

data = Path("data")
data.mkdir()
rng = Random(21)
seq = "".join(rng.choices("ACGT", k=101000))
ref = data / "reference.fa"
ref.write_text(">chr21\n" + seq + "\n")
subprocess.run(["samtools", "faidx", ref], check=True)
subprocess.run(["samtools", "dict", "-o", data / "reference.dict", ref], check=True)
sites = (30100, 50100)
sample = 'Case-T'
sam = data / f"{sample}.sam"
with sam.open("w") as out:
    print("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr21\tLN:101000", file=out)
    print(f"@RG\tID:one\tSM:{sample}\tPL:ILLUMINA", file=out)
    for p in sites:
        for i in range(60):
            start = p - 40 - i - (200 if i % 2 else 0)
            for flag, pos, mate, size in [(99, start, start+200, 350), (147, start+200, start, -350)]:
                read = seq[pos-1:pos+149]
                print(f"read{p}_{i}", flag, "chr21", pos, 60, "150M", "=", mate, size,
                      read, "I"*150, "RG:Z:one", "NM:i:0", sep="\t", file=out)
bam = sam.with_suffix(".bam")
subprocess.run(["samtools", "sort", "-o", bam, sam], check=True)
subprocess.run(["samtools", "index", bam], check=True)
sam.unlink()

# BamMetrics looks up genes on every standard chromosome.
genes = ['GeneId,GeneName,Chromosome,Strand,GeneStart,GeneEnd,KaryotypeBand,Synonyms']
exons = ['GeneId,CanonicalTranscriptId,Strand,TransId,TransName,BioType,TransStart,TransEnd,'
         'ExonRank,ExonStart,ExonEnd,ExonPhase,ExonEndPhase,CodingStart,CodingEnd']
for index, chrom in enumerate((*range(1, 23), 'X', 'Y'), 1):
    gene = f'ENSGTEST{index}'
    genes.append(f'{gene},TEST{chrom},{chrom},1,30000,30199,q22,')
    exons.append(f'{gene},{index},1,{index},ENSTTEST{index},protein_coding,'
                 '30000,30199,1,30000,30199,0,0,30000,30197')
Path('data/ensembl_gene_data.csv').write_text('\n'.join(genes) + '\n')
Path('data/ensembl_trans_exon_data.csv').write_text('\n'.join(exons) + '\n')
(data / "panel.tsv").write_text(
    'gene\treportMissense\treportNonsense\treportSplice\treportDeletion\treportHetDeletion\thetDeletionThreshold\treportLoh\treportDisruption\treportAmplification\tamplificationRatio\treportSomaticHotspot\tlikelihoodType\treportGermlineVariant\treportGermlineHotspot\treportGermlineDisruption\treportGermlineDeletion\treportGermlineAmplification\tadditionalReportedTranscripts\treportPGX\treportHighExpression\treportNovelSpliceJunction\n'
    'TEST21\tTRUE\tTRUE\tTRUE\tTRUE\tFALSE\t0.6\tFALSE\tTRUE\tFALSE\t3\tTRUE\tTSG\tNONE\tNONE\tNONE\tNONE\tFALSE\t\tFALSE\tFALSE\tFALSE\n'
)

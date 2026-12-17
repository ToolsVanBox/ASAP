<p align="center"><img src="docs/asap_logo.png" alt="ASAP" width="220"></p>

# ASAP — Another Sequencing Analysis Pipeline

ASAP is a Nextflow pipeline for whole-genome sequencing of single cells amplified by primary template-directed amplification (PTA), together with a bulk germline control. It is developed by Team van Boxtel at the Princess Máxima Center. It runs on a Slurm cluster (Singularity) and on Google Cloud (Google Batch, Docker). Reference genomes are human GRCh38 and mouse GRCm39.

## How ASAP fits into an analysis

One patient is analysed in four steps. ASAP runs two of them, in two modes:

| Step | Tool | In | Out |
|---|---|---|---|
| 1. **Discovery** | ASAP | FASTQ, BAM or CRAM of one batch of cells plus the germline control | BAMs, one gVCF per sample, QC, one annotated VCF per batch |
| 2. Filtering | PTATO (separate pipeline) | the Discovery output | high-confidence somatic variants per cell |
| 3. **Re-genotyping** | ASAP | the gVCFs of all batches, and the PTATO positions as a target list | one joint VCF of all cells at those positions |
| 4. Tree building | downstream scripts | the joint VCF | a phylogeny of the cells |

Discovery and Re-genotyping are separate runs, each with its own `run.config`, samplesheet and output folder.

## What each mode does

**Discovery** (`configs/run-discovery-template.config`)
1. **FASTQ to BAM.** FastQC and MultiQC, then BWA-MEM2, lane merging and GATK MarkDuplicatesSpark. A backup CRAM is made, along with samtools stats and Picard metrics.
2. **Recalibration and calling.** The genome is cut into 50 shards. BaseRecalibrator runs per sample and shard, and GatherBQSRReports per sample. ApplyBQSR and HaplotypeCaller (`-ERC GVCF`) then run as one task per sample and shard, and each sample's shards are merged into one gVCF.
3. **Joint genotyping per shard.** GenomicsDBImport, then GenotypeGVCFs (with dbSNP rsIDs, sorted), then MergeVcfs.
4. **Filtration.** VQSR (on by default), then the hard filter, which uses bcftools by default and GATK VariantFiltration as an option. It labels the `FILTER` column and `FORMAT/FT` and removes nothing.
5. **Annotation.** Region labels (stratification), an optional gnomAD common-allele marker, then Ensembl VEP 112 in parallel chunks (AlphaMissense, NMD, dbNSFP).
6. **From the gVCFs.**
   - Callable loci per sample, corrected for the germline control.
   - A sample-identity fingerprint check (Picard CrosscheckFingerprints and a heat map).
7. **Optional stages.** ASAP-side SMuRF v5, copy number (ControlFREEC), structural variants (GRIDSS or Manta, PURPLE, LINX), HLA typing (LILAC) and telomeres. All are off by default.

**Re-genotyping** (`configs/run-regenotyping-template.config`)
1. **Shards.** The target list is cut into shards of about 5,000 intervals, up to 200 shards. ASAP refuses a list larger than 100 Mb.
2. **Trimming.** Each gVCF is trimmed once to the records at the target positions (bcftools). Coverage per sample is written to `regenotyping/gvcf_trim_summary.tsv`.
3. **Genotyping per shard.**
   - GenomicsDBImport with merged intervals.
   - GenotypeGVCFs on a local copy of the database, writing a record at every target base, including bases where every cell is reference.
4. **Filtration and annotation.** MergeVcfs, then the hard filter, stratification, the gnomAD marker and VEP. There is no VQSR in this mode.

## Requirements

- **Nextflow 25.10 or later**, tested with 25.10.2 (Google Cloud) and 26.04.6. The config files use the strict syntax.
- **Singularity/Apptainer** (Slurm, `hpc` profile) or **Docker** (`local`, `gcp`). Every tool runs in a container; the images are listed in `configs/containers.config`.
- **Reference resources** for the chosen genome, set in `configs/genomic_resources.config`. These include the FASTA and BWA-MEM2 index, interval list, known sites, dbSNP, VQSR resources, stratification sets, the gnomAD marker file and the VEP cache. The scripts below build the derived files.

## Quick start

```bash
# 1. a samplesheet (local folder or gs:// bucket of FASTQ / BAM / CRAM / gVCF files)
./create_samplesheet.sh /path/to/fastq_folder > samplesheet.csv

# 2. a run config: copy a template and edit the EDIT sections (run_id, input, out_dir, genome, stage toggles)
cp configs/run-discovery-template.config run.config

# 3. run (profile: hpc, gcp, local or sge)
nextflow run main.nf -c run.config -profile hpc -resume
```

ASAP checks the samplesheet and the resources needed by the stages that are switched on before any task starts. It stops with a message if something is missing.

### Samplesheet

The samplesheet is a CSV or TSV with these columns: `sample, fastq_1, fastq_2, bam, bai, cram, crai, gvcf, gvcf_tbi, sample_type, platform`.

- **Input type:** each row gives exactly one input type (a FASTQ pair, a BAM, a CRAM or a gVCF).
- **Several FASTQ pairs:** use one row per pair; they are merged per sample.
- **Germline control:** mark exactly one sample with `sample_type = normal`. All others are `tumor`.
- **Given gVCFs:** a gVCF row, for example a germline control that was already called, joins Discovery at joint genotyping.

### Re-genotyping run

```bash
./create_regenotyping_interval_list.sh       # PTATO filtered SNV + indel VCFs -> <patient>_regenotyping_merged.interval_list
./create_regenotyping_samplesheet.sh         # the gVCFs of all Discovery batches -> one samplesheet (a sample found twice is used once)
cp configs/run-regenotyping-template.config run.config     # set input, out_dir, and genomes.<genome>.interval_list_regenotyping
nextflow run main.nf -c run.config -profile gcp -resume
python3 check_regenotyping.py --joint <joint VCF> --targets <interval list> --gvcf-dir <gVCFs> --ptato-dir <PTATO output>
```

`check_regenotyping.py` checks the joint VCF against its own inputs, cell by cell. It needs only Python 3, `awk` and `gzip`, and runs three checks:
- **Positions:** there is one record per target base.
- **PTATO:** every PTATO variant is still the same variant in its cell.
- **gVCF:** genotypes and read depths agree with each cell's own gVCF.

The screen output and `--out` file contain counts only. The `--problems` file lists positions, so keep it with the data.

The two Re-genotyping helper scripts take their paths from a `CONFIG` block at the top: copy the script and edit that block. `create_samplesheet.sh` takes a folder as an argument and writes the CSV to stdout. Each script is documented in its header.

## Configuration

| File | Contents |
|---|---|
| `configs/run-*-template.config` | the per-run file: run parameters and stage toggles (`params.run`) |
| `configs/tools.config` | which tool runs each stage, plus stage options (VQSR, filters, shard counts, Re-genotyping, VEP chunks, SMuRF settings) |
| `configs/genomic_resources.config` | reference genomes and resources (`GRCh38`, `mm39`) |
| `configs/base.config` | CPU, memory, disk and time per process, and the retry ladder after out-of-memory or disk-full errors. `base_demo.config` and `base_oatv.config` are alternative presets. |
| `configs/modules.config` | tool arguments and publishing rules per process |
| `configs/nextflow.config` | execution profiles: `hpc` (Slurm), `gcp` (Google Batch, spot VMs), `local`, `sge` |
| `configs/containers.config` | container images; `copy_biocontainers_to_registry.sh` mirrors them into a Google Artifact Registry |

## Output (`out_dir`)

| Folder | Contents |
|---|---|
| `bams/`, `crams/` | deduplicated BAM + index; backup CRAM |
| `gvcf/` | one gVCF per sample (the input of Re-genotyping) |
| `stats/`, `reports/` | samtools and Picard metrics, the QC report (PDF), FastQC and MultiQC |
| `fingerprint/` | sample-identity matrix and heat map |
| `callableloci/` | callable bases per sample, and per cell corrected for the germline control |
| `vcf/01_annotated_vcf/` | **the final VCF**: the last VCF stage that is switched on. The file name records the stages applied, for example `<run>.vqsr.hardfiltered.stratified.vep.vcf.gz`. |
| `vcf/00_qc_vqsr/` | VQSR tranches and plots |
| `vcf/02_SMuRF_vcf/` | ASAP-side SMuRF output (when on) |
| `vcf/intermediate/` | earlier VCF stages, only with `publish_intermediate_vcfs = true` |
| `regenotyping/` | per-sample trim summary (Re-genotyping) |
| `log/` | Nextflow report, trace and timeline |

## Helper scripts

| Script | Purpose |
|---|---|
| `create_samplesheet.sh` | samplesheet from a local folder or a `gs://` bucket |
| `create_regenotyping_interval_list.sh` (`_hpc.sh`) | Re-genotyping target list from PTATO's filtered VCFs |
| `create_regenotyping_samplesheet.sh` | Re-genotyping samplesheet from the gVCFs of several Discovery batches |
| `check_regenotyping.py` | checks a Re-genotyping result against its inputs |
| `create_genome_interval_list.sh` | whole-genome interval list from a reference `.dict` and `.fai` |
| `prepare_stratification_resources.sh` | region sets for the stratification labels |
| `prepare_gnomad_common_resource.sh` | small marker-only gnomAD resource |
| `liftover_bed_to_mm39.sh` | lift a BED from mm10 to mm39 (mouse stratification sets) |
| `download_gonl_release5.sh`, `lift_gonl_to_grch38.sh` | GoNL release 5 VCFs, lifted to GRCh38 |
| `copy_biocontainers_to_registry.sh` | mirror container images into a Google Artifact Registry |

## Diagrams

PDFs in [`docs/diagrams/`](docs/diagrams/):

| File | Shows |
|---|---|
| `ASAP_workflow_overview_metro.pdf` | one patient: batches -> Discovery -> PTATO -> one Re-genotyping run -> tree building |
| `ASAP_v1.1.0_metro_map.pdf` | Discovery (page 1) and Re-genotyping (page 2) as metro maps |
| `ASAP_v1.1.0_metro_map_mouse.pdf` | Discovery for mouse (GRCm39) |
| `ASAP_v1.1.0_fastq_to_bam.pdf` | FASTQ to the final BAM, with the QC, CRAM and fingerprint branches |
| `ASAP_v1.1.0_discovery_parts.pdf` | Discovery after the BAM, part by part |
| `ASAP_v1.1.0_tool_pathways.pdf` | every tool, stage by stage (Discovery, Re-genotyping) |
| `ASAP_v1.1.0_file_flow.pdf` | every file type and where it is published |
| `ASAP_v1.1.0_sharding_logic.pdf` | how the genome and the target list are cut into shards |
| `ASAP_v1.1.0_VEP_chunking.pdf` | how VEP runs in parallel chunks |
| `ASAP_v1.1.0_VQSR.pdf` | what VQSR does and which resources it uses |
| `ASAP_v1.1.0_shard_flow.pdf` | resource use: how samples and shards flow through the tasks, how many tasks run in parallel, and the CPU cores they ask for and use (8 pages) |
| `ASAP_v1.1.0_vcpu_hours.pdf` | resource use: vCPU-hours per step for one Discovery batch on Google Cloud, measured and with the current CPU settings |

## License

MIT; see [LICENSE](LICENSE).

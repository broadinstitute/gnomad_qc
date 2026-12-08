"""Script containing version and release constants."""

VERSIONS = ["5.0"]
CURRENT_VERSION = VERSIONS[-1]
AOU_VERSIONS = ["8"]
CURRENT_AOU_VERSION = AOU_VERSIONS[-1]
CURRENT_PROJECT_META_VERSION = "5.0"

SAMPLE_QC_VERSIONS = ["5.0"]
CURRENT_SAMPLE_QC_VERSION = "5.0"

ANNOTATION_VERSIONS = ["5.0"]
CURRENT_ANNOTATION_VERSION = "5.0"

VARIANT_QC_VERSIONS = ["5.0"]
VARIANT_QC_RESULT_VERSIONS = ["5.0"]
CURRENT_VARIANT_QC_VERSION = "5.0"
CURRENT_VARIANT_QC_RESULT_VERSION = "5.0"

# Storage constants.
WORKSPACE_BUCKET = "fc-secure-b25d1307-7763-48b8-8045-fcae9caadfa1"
GNOMAD_BUCKET = "gnomad"
GNOMAD_TMP_BUCKET = "gnomad-tmp"
BATCH_READ_ONLY_BUCKET = "fc-secure-b9c5d4df-d7ff-4f09-a252-e13633c84e95/2026-03-26"
BATCH_BUCKET = "fc-11093c2b-590e-424a-91ac-0cc040d562fc"
BATCH_TMP_BUCKET = f"{BATCH_BUCKET}/batch-tmp"
# All Batch jobs are pinned to the region the data lives in (the AoU VDS,
# vep_context and the fan-out outputs are all us-central1) to avoid
# inter-region GCS egress.
BATCH_REGIONS = ["us-central1"]
# AoU v8 data, with the same layout below v8/ in every bucket it has lived in.
# Previous locations and the dates these paths pointed at them:
#   gs://fc-aou-datasets-controlled/v8: until 2026-12-02.
#   gs://gnomad-pd-46315/v8: 2026-12-02 to 2026-12-08 (still readable on 2026-12-08).
AOU_BUCKET = "rw1-gnomad-pd-46315/v8"
AOU_WGS_BUCKET = f"{AOU_BUCKET}/wgs/short_read/snpindel"
AOU_WGS_AUX_BUCKET = f"{AOU_WGS_BUCKET}/aux"
AOU_LOW_QUALITY_PATH = f"gs://{AOU_BUCKET}/known_issues/wgs_v8_known_issue_1.txt"
AOU_GENOMIC_METRICS_PATH = f"gs://{AOU_WGS_AUX_BUCKET}/qc/genomic_metrics.tsv"


VRS_ANNOTATION_VERSIONS = ["5.0"]
CURRENT_VRS_ANNOTATION_VERSION = "5.0"
# TODO: review what should be used here for 5.0.
VEP_ANNOTATION_VERSIONS = {"105": ["5.0"], "115": ["5.0"]}
CURRENT_VEP_ANNOTATION_VERSION = {"105": "5.0", "115": "5.0"}

# NOTE: The default VEP version is VEP 105.
DEFAULT_VEP_VERSION = "105"


# Release constants.
RELEASES = ["5.0"]
CURRENT_RELEASE = RELEASES[-1]

COVERAGE_RELEASES = {"exomes": ["4.0"], "genomes": ["5.0"]}
CURRENT_COVERAGE_RELEASE = {"exomes": "4.0", "genomes": "5.0"}

ALL_SITES_AN_RELEASES = {"exomes": ["4.1"], "genomes": ["5.0"]}
CURRENT_ALL_SITES_AN_RELEASE = {"exomes": "4.1", "genomes": "5.0"}

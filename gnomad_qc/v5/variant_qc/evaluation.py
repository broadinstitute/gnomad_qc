"""Script to create Tables with aggregate variant statistics by variant QC score bins needed for evaluation plots."""

import argparse
import logging
from pprint import pformat

import hail as hl
from gnomad.resources.grch38.reference_data import telomeres_and_centromeres
from gnomad.utils.filtering import low_conf_regions_expr
from gnomad.variant_qc.evaluation import (
    compute_binned_truth_sample_concordance,
    compute_grouped_binned_ht,
    create_truth_sample_ht,
)
from gnomad.variant_qc.pipeline import create_binned_ht, score_bin_agg
from hail.utils import new_temp_file

from gnomad_qc.v5.resources.annotations import (
    get_info_ht,
    get_trio_stats,
    get_variant_qc_annotations,
)
from gnomad_qc.v5.resources.basics import (
    _check_resource_existence,
    _get_batch_resource_kwargs,
    _init_hail,
    get_logging_path,
)
from gnomad_qc.v5.resources.sample_qc import DENSE_TRIO_TEST_CHROMS
from gnomad_qc.v5.resources.variant_qc import (
    TRUTH_SAMPLES,
    _validate_model_id,
    get_binned_concordance,
    get_callset_truth_data,
    get_score_bins,
    get_variant_qc_result,
    truth_samples_vds,
)

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("variant_qc_evaluation")
logger.setLevel(logging.INFO)

TRAINING_SITE_FIELDS = [
    f"{site}_{group}"
    for site in ["transmitted_singleton", "sibling_singleton", "sibling_shared_rare"]
    for group in ["raw", "adj"]
]
"""Variant QC annotations marking the sites a model can be trained on."""


def annotate_model_result_ht(
    ht: hl.Table,
    vqc_annotations_ht: hl.Table,
    telomeres_and_centromeres_ht: hl.Table,
    model_type: str,
) -> hl.Table:
    """
    Give a variant QC result Table the fields needed to bin it by score.

    :param ht: Variant QC result Table.
    :param vqc_annotations_ht: Variant QC annotations Table.
    :param telomeres_and_centromeres_ht: Telomere and centromere interval Table.
    :param model_type: One of 'vqsr', 'rf', or 'if'.
    :return: Table with ``score``, training site and variant QC annotations.
    """
    if model_type == "vqsr":
        ht = ht.select(
            score=ht.info.AS_VQSLOD,
            positive_train_site=ht.info.POSITIVE_TRAIN_SITE,
            negative_train_site=ht.info.NEGATIVE_TRAIN_SITE,
            AS_culprit=ht.info.AS_culprit,
        )
    elif model_type == "rf":
        ht = ht.select(
            "tp",
            "fp",
            "rf_train",
            "rf_label",
            "rf_prediction",
            "rf_probability",
            score=ht.rf_probability["TP"],
            positive_train_site=ht.tp,
            negative_train_site=ht.fp,
        )
    else:
        ht = ht.select(
            ht.info.training,
            ht.info.calibration,
            ht.info.extracted,
            ht.info.CALIBRATION_SENSITIVITY,
            score=ht.info.SCORE,
            positive_train_site=ht.info.training,
            # The isolation forest is trained on positive sites only.
            negative_train_site=hl.missing(hl.tbool),
        )

    # NaN is not missing: it would be ranked, in no defined place, and would pass any
    # score cutoff, so treat it as no score.
    ht = ht.annotate(score=hl.or_missing(~hl.is_nan(ht.score), ht.score))

    # The annotations Table holds only variants that are not AS_lowqual and are in a
    # high-quality sample, so the inner join restricts the bins to them.
    ht = ht.select_globals().join(vqc_annotations_ht.select_globals(), how="inner")

    # The isolation forest does not score telomeres and centromeres; drop them for
    # every model so all models are binned over the same variants. As in v3 and v4
    # genomes, they then have no row in the final filter Table either.
    ht = ht.filter(hl.is_missing(telomeres_and_centromeres_ht[ht.locus]))

    return ht.annotate(non_lcr=low_conf_regions_expr(ht.locus, filter_decoy=False))


def score_bin_validity_check(ht: hl.Table) -> hl.Struct:
    """
    Count scored variants by the sub-bins they should and do have.

    :param ht: Table with bin annotations.
    :return: Struct of counts.
    """
    return ht.aggregate(
        hl.agg.filter(
            hl.is_defined(ht.score),
            hl.struct(
                was_biallelic=hl.agg.counter(~ht.was_split),
                has_biallelic_rank=hl.agg.counter(hl.is_defined(ht.biallelic_bin)),
                was_singleton=hl.agg.counter(ht.ac_raw == 1),
                has_singleton_rank=hl.agg.counter(hl.is_defined(ht.singleton_bin)),
                was_biallelic_singleton=hl.agg.counter(
                    (ht.ac_raw == 1) & ~ht.was_split
                ),
                has_biallelic_singleton_rank=hl.agg.counter(
                    hl.is_defined(ht.biallelic_singleton_bin)
                ),
            ),
        )
    )


def create_aggregated_bin_ht(ht: hl.Table, trio_stats_ht: hl.Table) -> hl.Table:
    """
    Aggregate variants into bins using previously annotated bin information.

    Variants are grouped by ``bin_id`` (rank, bi-allelic, etc.), ``contig``, ``snv``,
    ``bi_allelic``, ``singleton``, ``release_adj`` and ``bin``.

    :param ht: Table with bin annotations.
    :param trio_stats_ht: Table with trio statistics.
    :return: Table of aggregate statistics by bin.
    """
    # The Table is exploded by bin group and persisted, so keep only the fields the
    # aggregation reads. score_bin_agg expects the unrelated AC under this name.
    ht = ht.select(
        "score",
        "singleton",
        "was_split",
        "ac",
        "ac_raw",
        "fail_hard_filters",
        "positive_train_site",
        "negative_train_site",
        *TRAINING_SITE_FIELDS,
        *ht.bin_group_variant_counts,
        ac_qc_samples_unrelated_raw=ht.ac_unrelated_raw,
    )

    # No checkpoint path: compute_grouped_binned_ht discards the Table it checkpoints
    # there, so the exploded Table would be computed twice.
    grouped_ht = compute_grouped_binned_ht(ht)
    parent_ht = grouped_ht._parent

    return grouped_ht.aggregate(
        **{f"n_{f}": hl.agg.count_where(parent_ht[f]) for f in TRAINING_SITE_FIELDS},
        **score_bin_agg(grouped_ht, fam_stats_ht=trio_stats_ht),
    )


def get_truth_sample_mt(
    vds: hl.vds.VariantDataset, sample_id: str, info_ht: hl.Table
) -> hl.MatrixTable:
    """
    Get the split variant calls of one truth sample.

    :param vds: Truth samples VDS.
    :param sample_id: ID of the truth sample in `vds`.
    :param info_ht: Split info Table.
    :return: MatrixTable of the sample's non-reference calls.
    """
    vds = hl.vds.filter_samples(vds, [sample_id])
    # Without filter_changed_loci, the split stops on any allele that moves to
    # another locus when trimmed, such as the SNV in ["TA", "T", "TC"].
    mt = hl.vds.split_multi(vds, filter_changed_loci=True).variant_data
    mt = mt.filter_rows(hl.agg.any(mt.GT.is_non_ref()))

    # The truth samples were not called with the callset, so this also drops their
    # variants the callset does not have, which have no score.
    return mt.filter_rows(~info_ht[mt.row_key].AS_lowqual)


def filter_truth_sample_ht(ht: hl.Table, bin_ht: hl.Table) -> hl.Table:
    """
    Keep the scored truth sample variants outside low confidence regions.

    :param ht: Table of a truth sample's calls joined with its truth data.
    :param bin_ht: Table with bin annotations.
    :return: Filtered truth sample Table.
    """
    bin_idx = bin_ht[ht.key]
    ht = ht.filter(bin_idx.non_lcr & hl.is_defined(bin_idx.score))

    # The sample's ID stays on the per-variant Table and off the concordance counts.
    return ht.select_globals()


def main(args):
    """Create Tables of variant statistics by variant QC score bin."""
    environment = args.environment
    overwrite = args.overwrite
    test = args.test
    model_id = args.model_id
    n_bins = args.n_bins
    malformed_ids = [x for x in args.truth_sample_ids or [] if "=" not in x]
    if malformed_ids:
        raise ValueError(
            f"--truth-sample-ids must be NAME=ID, but got {malformed_ids}."
        )
    truth_sample_ids = dict(x.split("=", 1) for x in args.truth_sample_ids or [])

    model_steps = [
        args.create_bin_ht,
        args.score_bin_validity_check,
        args.create_aggregated_bin_ht,
        args.bin_truth_sample_concordance,
    ]
    if any(model_steps) and model_id is None:
        raise ValueError("--model-id is required for every step that uses a model.")
    model_type = None if model_id is None else _validate_model_id(model_id)
    unknown_truth_samples = set(truth_sample_ids) - set(TRUTH_SAMPLES)
    if unknown_truth_samples:
        raise ValueError(
            f"No truth data for {unknown_truth_samples}; --truth-sample-ids names"
            f" must be in {list(TRUTH_SAMPLES)}."
        )
    if args.merge_with_truth_data and not truth_sample_ids:
        raise ValueError("--merge-with-truth-data requires --truth-sample-ids.")

    _init_hail("variant_qc_evaluation", environment, **_get_batch_resource_kwargs(args))

    # --test covers the model's result and what this script writes. The annotation,
    # trio stats and info inputs stay the full Tables, as their test copies need not
    # cover the contigs a test model was scored on.
    resource_kwargs = {"test": test, "environment": environment}
    bin_ht_res = (
        None
        if model_id is None
        else get_score_bins(model_id, aggregated=False, **resource_kwargs)
    )
    truth_ht_res = {
        ts: get_callset_truth_data(ts, **resource_kwargs) for ts in TRUTH_SAMPLES
    }

    try:
        if args.create_bin_ht:
            logger.info("Annotating %s results with %d score bins...", model_id, n_bins)
            result_ht_res = get_variant_qc_result(model_id, **resource_kwargs)
            vqc_annotations_ht_res = get_variant_qc_annotations(environment=environment)
            _check_resource_existence(
                environment=environment,
                input_step_resources={
                    "variant_qc_result_ht": [result_ht_res],
                    "variant_qc_annotation_ht": [vqc_annotations_ht_res],
                },
                output_step_resources={"bin_ht": [bin_ht_res]},
                overwrite=overwrite,
            )
            result_ht = result_ht_res.ht()
            ht = annotate_model_result_ht(
                result_ht,
                vqc_annotations_ht_res.ht(),
                telomeres_and_centromeres.ht(),
                model_type,
            )
            # Binning reads the Table twice: to rank the scores and to join the bins
            # back on.
            ht = ht.checkpoint(new_temp_file("pre_bin", "ht"))

            # A missing score sorts last, which would rank the variant in the best
            # bin, so unscored variants are left out of the ranking and get no bin.
            unscored_ht = ht.filter(hl.is_missing(ht.score))
            logger.info("%d variants have no score.", unscored_ht.count())
            ht = ht.filter(hl.is_defined(ht.score))
            ht = create_binned_ht(ht, n_bins, add_substrat={"non_lcr": ht.non_lcr})
            ht = ht.union(unscored_ht, unify=True)

            # create_binned_ht drops the globals; keep the model's, which record what
            # it was trained on.
            ht = ht.annotate_globals(n_bins=n_bins, **result_ht.index_globals())
            ht.write(bin_ht_res.path, overwrite=overwrite)

        if args.score_bin_validity_check:
            logger.info("Running validity checks on the %s score bins...", model_id)
            _check_resource_existence(
                environment=environment,
                input_step_resources={"bin_ht": [bin_ht_res]},
            )
            logger.info(
                "Score bin counts:\n%s",
                pformat(score_bin_validity_check(bin_ht_res.ht())),
            )

        if args.create_aggregated_bin_ht:
            logger.info("Aggregating %s variants by score bin...", model_id)
            agg_bin_ht_res = get_score_bins(
                model_id, aggregated=True, **resource_kwargs
            )
            trio_stats_ht_res = get_trio_stats(environment=environment)
            _check_resource_existence(
                environment=environment,
                input_step_resources={
                    "bin_ht": [bin_ht_res],
                    "trio_stats_ht": [trio_stats_ht_res],
                },
                output_step_resources={"agg_bin_ht": [agg_bin_ht_res]},
                overwrite=overwrite,
            )
            ht = create_aggregated_bin_ht(bin_ht_res.ht(), trio_stats_ht_res.ht())
            ht.write(agg_bin_ht_res.path, overwrite=overwrite)

        if args.merge_with_truth_data:
            info_ht_res = get_info_ht(environment=environment)
            _check_resource_existence(
                environment=environment,
                input_step_resources={
                    "truth_samples_vds": [truth_samples_vds],
                    "info_ht": [info_ht_res],
                },
                output_step_resources={
                    "truth_sample_ht": [truth_ht_res[ts] for ts in truth_sample_ids]
                },
                overwrite=overwrite,
            )
            vds = truth_samples_vds.vds()
            if test:
                vds = hl.vds.filter_chromosomes(vds, keep=DENSE_TRIO_TEST_CHROMS)

            for ts, sample_id in truth_sample_ids.items():
                logger.info("Merging the %s calls with its truth data...", ts)
                ht = create_truth_sample_ht(
                    get_truth_sample_mt(vds, sample_id, info_ht_res.ht()),
                    TRUTH_SAMPLES[ts]["truth_mt"].mt(),
                    TRUTH_SAMPLES[ts]["hc_intervals"].ht(),
                )
                if test:
                    # The truth data is not cut, and its variants on the other
                    # contigs would count as calls the sample missed.
                    ht = ht.filter(
                        hl.literal(DENSE_TRIO_TEST_CHROMS).contains(ht.locus.contig)
                    )
                # The ID is only given on the command line, so record which sample
                # this Table was made from.
                ht = ht.annotate_globals(truth_sample_id=sample_id)
                ht.write(truth_ht_res[ts].path, overwrite=overwrite)

        if args.bin_truth_sample_concordance:
            concordance_ht_res = {
                ts: get_binned_concordance(model_id, ts, **resource_kwargs)
                for ts in TRUTH_SAMPLES
            }
            _check_resource_existence(
                environment=environment,
                input_step_resources={
                    "bin_ht": [bin_ht_res],
                    "truth_sample_ht": list(truth_ht_res.values()),
                },
                output_step_resources={
                    "binned_concordance_ht": list(concordance_ht_res.values())
                },
                overwrite=overwrite,
            )
            bin_ht = bin_ht_res.ht()
            # The truth sample is ranked into as many bins as the model's variants were.
            model_n_bins = hl.eval(bin_ht.n_bins)
            for ts in TRUTH_SAMPLES:
                logger.info("Binning the %s concordance by %s score...", ts, model_id)
                ht = filter_truth_sample_ht(truth_ht_res[ts].ht(), bin_ht)
                ht = compute_binned_truth_sample_concordance(ht, bin_ht, model_n_bins)
                # Checked on a temp copy, so a failed run leaves nothing at the output.
                ht = ht.checkpoint(new_temp_file("binned_concordance", "ht"))
                if ht.count() == 0:
                    raise ValueError(
                        f"The {ts} concordance Table is empty: none of its variants"
                        f" has a {model_id} score."
                    )
                ht.write(concordance_ht_res[ts].path, overwrite=overwrite)

    finally:
        if environment == "rwb":
            logger.info("Copying log to logging bucket...")
            hl.copy_log(
                get_logging_path("variant_qc_evaluation", environment=environment)
            )


def get_script_argument_parser() -> argparse.ArgumentParser:
    """Get script argument parser."""
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-o",
        "--overwrite",
        help="Whether to overwrite existing outputs.",
        action="store_true",
    )
    parser.add_argument(
        "--test",
        help=(
            "Read a test model's result from, and write all outputs to, tmp paths. The"
            f" truth samples are cut to {DENSE_TRIO_TEST_CHROMS}."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--environment",
        help="Compute environment.",
        default="batch",
        type=str,
        choices=["rwb", "batch"],
    )
    parser.add_argument(
        "--model-id",
        help="Model ID. Must start with 'rf', 'vqsr', or 'if'.",
        type=str,
    )
    parser.add_argument(
        "--n-bins",
        help="Number of bins --create-bin-ht ranks the scores into.",
        default=100,
        type=int,
    )

    batch_args = parser.add_argument_group("batch configuration")
    batch_args.add_argument(
        "--app-name",
        help="Job name for the batch/QoB backend.",
        default=None,
        type=str,
    )
    batch_args.add_argument(
        "--driver-cores",
        help="Number of driver cores (Batch only).",
        default=None,
        type=int,
    )
    batch_args.add_argument(
        "--driver-memory",
        help="Driver memory (Batch only).",
        default=None,
        type=str,
    )
    batch_args.add_argument(
        "--worker-cores",
        help="Number of worker cores (Batch only).",
        default=None,
        type=int,
    )
    batch_args.add_argument(
        "--worker-memory",
        help="Worker memory (Batch only).",
        default=None,
        type=str,
    )

    parser.add_argument(
        "--create-bin-ht",
        help="Annotate the model's variants with bins based on the rank of score.",
        action="store_true",
    )
    parser.add_argument(
        "--score-bin-validity-check",
        help="Log counts that check the bin annotations.",
        action="store_true",
    )
    parser.add_argument(
        "--create-aggregated-bin-ht",
        help="Aggregate variant counts by bin.",
        action="store_true",
    )
    parser.add_argument(
        "--merge-with-truth-data",
        help=(
            "Join each --truth-sample-ids sample's calls with its truth data. Does"
            " not use a model."
        ),
        action="store_true",
    )
    parser.add_argument(
        "--truth-sample-ids",
        help=(
            "Truth sample name and its sample ID in the truth samples VDS, as"
            f" NAME=ID. Names: {list(TRUTH_SAMPLES)}."
        ),
        type=str,
        nargs="+",
    )
    parser.add_argument(
        "--bin-truth-sample-concordance",
        help="Bin each truth sample's concordance by the rank of the model's score.",
        action="store_true",
    )

    return parser


if __name__ == "__main__":
    main(get_script_argument_parser().parse_args())

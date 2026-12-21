"""
Script to create the final filter Table of the All of Us variants.

The Table holds the variants the All of Us models scored, with filters and flags
from All of Us release sample counts only. Combining these with gnomAD's filters for
the release is left to a later step.
"""

import argparse
import logging
from pprint import pformat
from typing import Dict, Optional

import hail as hl
from gnomad.utils.annotations import bi_allelic_site_inbreeding_expr
from gnomad.utils.filtering import add_filters_expr
from gnomad.variant_qc.pipeline import INBREEDING_COEFF_HARD_CUTOFF, TRUTH_DATA

from gnomad_qc.v5.resources.annotations import get_freq
from gnomad_qc.v5.resources.basics import (
    _check_resource_existence,
    _get_batch_resource_kwargs,
    _init_hail,
    get_logging_path,
)
from gnomad_qc.v5.resources.variant_qc import (
    _validate_model_id,
    final_filter,
    get_score_bins,
)
from gnomad_qc.v5.variant_qc.evaluation import TRAINING_SITE_FIELDS

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("final_filter")
logger.setLevel(logging.INFO)

TRAINING_SET_GLOBAL_FIELDS = ["transmitted_singletons", "sibling_singletons", "adj"]
"""
Globals recording what a model was trained on, which every model result must have.

Each model's own script writes them with its result; import_variant_qc_vcf.py run on
its own does not.
"""

FILTERING_MODELS = {
    "rf": {
        "filter_name": "RF",
        "score_name": "RF",
        "results": {"rf_tp_probability": "score", "rf_prediction": "rf_prediction"},
        "training_info": [
            "tp",
            "fp",
            "rf_train",
            "rf_label",
            "positive_train_site",
            "negative_train_site",
        ],
        "model_info": (
            TRAINING_SET_GLOBAL_FIELDS
            + [
                "feature_medians",
                "features_importance",
                "test_results",
                "fp_to_tp",
                "num_trees",
                "max_depth",
                "test_intervals",
            ]
        ),
    },
    "vqsr": {
        "filter_name": "AS_VQSR",
        "score_name": "AS_VQSLOD",
        "results": {"AS_VQSLOD": "score", "AS_culprit": "AS_culprit"},
        "training_info": ["positive_train_site", "negative_train_site"],
        "model_info": TRAINING_SET_GLOBAL_FIELDS + ["sibling_shared_rare"],
    },
    "if": {
        "filter_name": "IF",
        "score_name": "SCORE",
        "results": {
            "SCORE": "score",
            "CALIBRATION_SENSITIVITY": "CALIBRATION_SENSITIVITY",
        },
        "training_info": [
            "positive_train_site",
            "training",
            "calibration",
            "extracted",
        ],
        "model_info": TRAINING_SET_GLOBAL_FIELDS + ["sibling_shared_rare"],
    },
}
"""
How each model type is named in the final filter Table, and what is kept of it.

    - filter_name: Name of the model's filter in ``filters``.
    - score_name: Name of the score annotation, used in the release info struct.
    - results: Fields of ``results``, mapped to their bin Table field.
    - training_info: Bin Table fields kept in ``training_info``.
    - model_info: Model globals kept in ``filtering_model_specific_info`` when the
      result has them.
"""

TRUTH_SET_FIELDS = TRUTH_DATA + TRAINING_SITE_FIELDS
"""Annotations to keep in the ``truth_sets`` field of the final filter Table."""


def get_score_cutoffs(
    agg_bin_ht: hl.Table,
    bin_cutoffs: Dict[str, Optional[int]],
    score_cutoffs: Dict[str, Optional[float]],
) -> Dict[str, hl.Struct]:
    """
    Get the SNV and indel score cutoffs, from a bin if no score is given.

    :param agg_bin_ht: Table of aggregate statistics by bin.
    :param bin_cutoffs: Bin cutoff of "snv" and "indel"; None to use the score cutoff.
    :param score_cutoffs: Score cutoff of "snv" and "indel"; None to use the bin
        cutoff.
    :return: Dictionary of the "snv" and "indel" cutoffs, each a Struct of ``bin``
        and ``min_score``.
    """
    ht = agg_bin_ht.filter(agg_bin_ht.bin_id == "bin")
    bin_scores = ht.aggregate(
        hl.agg.group_by(
            hl.if_else(ht.snv, "snv", "indel"),
            hl.agg.group_by(
                ht.bin,
                hl.struct(
                    min_score=hl.agg.min(ht.min_score),
                    max_score=hl.agg.max(ht.max_score),
                ),
            ),
        )
    )

    cutoffs = {}
    for variant_type in ["snv", "indel"]:
        if variant_type not in bin_scores:
            raise ValueError(f"The aggregated bin Table has no {variant_type}s.")
        scores = bin_scores[variant_type]
        bin_cutoff = bin_cutoffs[variant_type]
        score_cutoff = score_cutoffs[variant_type]
        if bin_cutoff is not None:
            if bin_cutoff not in scores:
                raise ValueError(f"There are no {variant_type}s in bin {bin_cutoff}.")
            score_cutoff = scores[bin_cutoff].min_score
        else:
            min_score = min(s.min_score for s in scores.values())
            max_score = max(s.max_score for s in scores.values())
            if not min_score <= score_cutoff <= max_score:
                raise ValueError(
                    f"The {variant_type} score cutoff {score_cutoff} is not within"
                    f" the range of scores ({min_score}, {max_score})."
                )
        cutoffs[variant_type] = hl.Struct(bin=bin_cutoff, min_score=score_cutoff)

    return cutoffs


def generate_final_filter_ht(
    ht: hl.Table,
    freq_ht: hl.Table,
    model_id: str,
    score_cutoffs: Dict[str, hl.Struct],
    inbreeding_coeff_cutoff: float = INBREEDING_COEFF_HARD_CUTOFF,
) -> hl.Table:
    """
    Prepare the finalized filtering Table given a bin Table and score cutoffs.

    Only variants in the bin Table with a raw carrier among the All of Us release
    samples in ``freq_ht`` get a row. A variant has none if it is in a telomere or
    centromere, is carried only by gnomAD samples (which no v5 model scores) or only
    by All of Us samples outside the release, or has no row in ``freq_ht``.

    The counts behind the filters and flags are All of Us only, as the models score
    All of Us variants. Combining these filters with gnomAD's is left to a later step.

    :param ht: Table with bin annotations.
    :param freq_ht: Merged frequency Table. Only the adj and raw entries of its
        ``freq`` for the "aou" subset are used.
    :param model_id: Model ID of the variant QC run ``ht`` was made from.
    :param score_cutoffs: "snv" and "indel" cutoffs from `get_score_cutoffs`.
    :param inbreeding_coeff_cutoff: InbreedingCoeff hard filter to use for variants.
    :return: Final filter Table.
    """
    model = FILTERING_MODELS[_validate_model_id(model_id)]
    filter_name = model["filter_name"]
    score_name = model["score_name"]

    # Globals are dropped first as RF's 'features' would collide with the row field.
    model_globals = ht.index_globals()
    ht = ht.select_globals()

    # Only the isolation forest nests what it was trained on in its globals.
    model_info = model_globals
    if "filtering_model_specific_info" in model_globals:
        model_info = model_globals.filtering_model_specific_info
    missing_info = [f for f in TRAINING_SET_GLOBAL_FIELDS if f not in model_info]
    if missing_info:
        raise ValueError(
            f"The {model_id} result has no {missing_info} globals, which the model's"
            " own script writes when it loads its results."
        )
    # The other globals depend on how the model was run: feature medians, for one,
    # exist only when the annotations were imputed.
    model_info = model_info.select(*[f for f in model["model_info"] if f in model_info])
    features = {
        t: model_globals[f] if f in model_globals else model_globals.features
        for t, f in [("snv", "snp_features"), ("indel", "indel_features")]
    }
    bin_stats = model_globals.bin_group_variant_counts
    adj, feature_names, freq_meta = hl.eval(
        (
            model_info.adj,
            features["snv"].extend(features["indel"]),
            freq_ht.index_globals().freq_meta,
        )
    )

    # The first entries of 'freq' count gnomAD and All of Us samples together, so
    # look up the All of Us ones.
    freq_meta = [dict(m) for m in freq_meta]
    aou_meta = {group: {"group": group, "subset": "aou"} for group in ["adj", "raw"]}
    aou_freq = {}
    for group, meta in aou_meta.items():
        if meta not in freq_meta:
            raise ValueError(f"The frequency Table has no {meta} entry.")
        aou_freq[group] = freq_ht.freq[freq_meta.index(meta)]

    # Joined once, with only the entries used, as 'freq' is a long array.
    ht = ht.annotate(_freq=freq_ht.select(**aou_freq)[ht.key])

    # A variant with no raw carrier among the All of Us release samples is not
    # released from this callset.
    ht = ht.filter(ht._freq.raw.AC > 0)
    adj_freq = ht._freq.adj
    raw_freq = ht._freq.raw

    # A typed literal, as 'bin' is None when the cutoff was given as a score.
    cutoffs = {
        t: hl.struct(bin=hl.literal(c.bin, hl.tint32), min_score=c.min_score)
        for t, c in score_cutoffs.items()
    }
    snv = hl.is_snp(ht.alleles[0], ht.alleles[1])
    score_cutoff = hl.if_else(snv, cutoffs["snv"].min_score, cutoffs["indel"].min_score)
    inbreeding_coeff = bi_allelic_site_inbreeding_expr(callstats_expr=raw_freq)
    filters = {
        "InbreedingCoeff": hl.or_else(
            inbreeding_coeff < inbreeding_coeff_cutoff, False
        ),
        "AC0": adj_freq.AC == 0,
        filter_name: hl.is_missing(ht.score) | (ht.score < score_cutoff),
    }

    # Each flag marks a variant with an AC of 2 among the high-quality All of Us
    # samples, which include relatives. As in v4, it is kept only where the AC is 1
    # among the All of Us release samples, which hold at most one of two relatives,
    # and is missing elsewhere.
    training_group, training_ac = ("adj", adj_freq.AC) if adj else ("raw", raw_freq.AC)

    # As in v4, bins ranked over adj variants are kept apart from those ranked over
    # all variants, under the same names.
    bin_fields = [x for x in ht.row if x.endswith("bin")]
    bin_names = {
        "adj": {x: x.replace("adj_", "") for x in bin_fields if "adj_" in x},
        "raw": {x: x for x in bin_fields if "adj_" not in x},
    }

    def _nest_bins(expr: hl.expr.StructExpression) -> hl.expr.StructExpression:
        return hl.struct(
            **{
                group: hl.struct(**{name: expr[field] for field, name in names.items()})
                for group, names in bin_names.items()
            }
        )

    ht = ht.select(
        a_index=ht.a_index,
        was_split=ht.was_split,
        region_info=hl.struct(non_lcr=ht.non_lcr),
        features=hl.struct(
            **{
                f: ht.info[f] if f in ht.info else ht[f]
                for f in sorted(set(feature_names))
            }
        ),
        fail_hard_filters=ht.fail_hard_filters,
        truth_sets=ht.row.select(*TRUTH_SET_FIELDS),
        training_info=ht.row.select(*model["training_info"]),
        results=hl.struct(**{k: ht[v] for k, v in model["results"].items()}),
        evaluation_score_bins=_nest_bins(ht.row),
        singleton=raw_freq.AC == 1,
        **{
            s: hl.or_missing(training_ac == 1, ht[f"{s}_{training_group}"])
            for s in ["transmitted_singleton", "sibling_singleton"]
        },
        monoallelic=(adj_freq.AC > 0) & (raw_freq.AF == 1),
        only_het=(adj_freq.AC > 0)
        & ((adj_freq.AC * 2) == adj_freq.AN)
        & (adj_freq.homozygote_count == 0),
        # Kept because the frequency Table's own value also counts gnomAD samples,
        # so it is not the one the filter used.
        inbreeding_coeff=inbreeding_coeff,
        filters=add_filters_expr(filters=filters),
        **{score_name: ht.score},
    )

    return ht.select_globals(
        filtering_model_specific_info=model_info,
        bin_stats=_nest_bins(bin_stats),
        filtering_model=hl.struct(
            filter_name=filter_name,
            score_name=score_name,
            snv_cutoff=cutoffs["snv"],
            indel_cutoff=cutoffs["indel"],
            n_bins=model_globals.n_bins,
            snv_training_variables=features["snv"],
            indel_training_variables=features["indel"],
            model_id=model_id,
        ),
        inbreeding_coeff_cutoff=inbreeding_coeff_cutoff,
        freq_meta_used=list(aou_meta.values()),
    )


def main(args):
    """Create the final filter Table of the All of Us variants."""
    environment = args.environment
    overwrite = args.overwrite
    test = args.test
    model_id = args.model_id
    score_name = FILTERING_MODELS[_validate_model_id(model_id)]["score_name"]

    _init_hail("final_filter", environment, **_get_batch_resource_kwargs(args))

    resource_kwargs = {"test": test, "environment": environment}
    bin_ht_res = get_score_bins(model_id, aggregated=False, **resource_kwargs)
    agg_bin_ht_res = get_score_bins(model_id, aggregated=True, **resource_kwargs)
    freq_ht_res = get_freq(data_set="merged", **resource_kwargs)
    final_ht_res = final_filter(**resource_kwargs)

    try:
        _check_resource_existence(
            environment=environment,
            input_step_resources={
                "variant_qc/evaluation.py --create-bin-ht": [bin_ht_res],
                "variant_qc/evaluation.py --create-aggregated-bin-ht": [agg_bin_ht_res],
                "freq_ht": [freq_ht_res],
            },
            output_step_resources={"final_filter_ht": [final_ht_res]},
            overwrite=overwrite,
        )

        score_cutoffs = get_score_cutoffs(
            agg_bin_ht_res.ht(),
            {"snv": args.snv_bin_cutoff, "indel": args.indel_bin_cutoff},
            {"snv": args.snv_score_cutoff, "indel": args.indel_score_cutoff},
        )
        logger.info(
            "Using a SNV score cutoff of %s and an indel score cutoff of %s.",
            score_cutoffs["snv"].min_score,
            score_cutoffs["indel"].min_score,
        )

        logger.info("Creating the %s final filter Table...", model_id)
        ht = generate_final_filter_ht(
            bin_ht_res.ht(),
            freq_ht_res.ht(),
            model_id,
            score_cutoffs,
            args.inbreeding_coeff_threshold,
        )
        # Checked before the write, so a failed run leaves nothing at the output.
        if ht.head(1).count() == 0:
            raise ValueError(
                "The final filter Table would have no variants: the bin Table and the"
                " frequency Table do not cover the same variants."
            )
        ht = ht.checkpoint(final_ht_res.path, overwrite=overwrite)

        counts = ht.aggregate(
            hl.struct(
                filters=hl.agg.group_by(
                    hl.if_else(hl.is_snp(ht.alleles[0], ht.alleles[1]), "snv", "indel"),
                    hl.agg.counter(ht.filters),
                ),
                n_unscored=hl.agg.count_where(hl.is_missing(ht[score_name])),
            )
        )
        logger.info(
            "Variant counts by variant type and filters:\n%s", pformat(counts.filters)
        )
        logger.info("%d variants have no score.", counts.n_unscored)

        # The bin Table's 'ac' also counts adj carriers among the All of Us release
        # samples, so these variants lost their row for lack of a matching frequency
        # row. Only chrX and chrY should have any, as 'ac' is not ploidy-adjusted.
        bin_ht = bin_ht_res.ht()
        n_no_row = bin_ht.aggregate(
            hl.agg.filter(
                (bin_ht.ac > 0) & hl.is_missing(ht[bin_ht.key]),
                hl.agg.counter(bin_ht.locus.contig),
            )
        )
        logger.info(
            "Variants with an adj carrier in the bin Table but no row here, by"
            " contig:\n%s",
            pformat(n_no_row),
        )

    finally:
        if environment == "rwb":
            logger.info("Copying log to logging bucket...")
            hl.copy_log(get_logging_path("final_filter", environment=environment))


def get_script_argument_parser() -> argparse.ArgumentParser:
    """Get script argument parser."""
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-o",
        "--overwrite",
        help="Whether to overwrite the final filter Table.",
        action="store_true",
    )
    parser.add_argument(
        "--test",
        help=(
            "Read the test model's bins and the test frequency Table, which must cover"
            " the same variants, and write to a tmp path."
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
        help="Filtering model ID to use. Must start with 'rf', 'vqsr', or 'if'.",
        type=str,
        required=True,
    )
    parser.add_argument(
        "--inbreeding-coeff-threshold",
        help="InbreedingCoeff hard filter to use for variants.",
        type=float,
        default=INBREEDING_COEFF_HARD_CUTOFF,
    )
    snv_cutoff = parser.add_mutually_exclusive_group(required=True)
    snv_cutoff.add_argument(
        "--snv-bin-cutoff",
        help="Score bin to use as cutoff for SNVs.",
        type=int,
    )
    snv_cutoff.add_argument(
        "--snv-score-cutoff",
        help="Score to use as cutoff for SNVs.",
        type=float,
    )
    indel_cutoff = parser.add_mutually_exclusive_group(required=True)
    indel_cutoff.add_argument(
        "--indel-bin-cutoff",
        help="Score bin to use as cutoff for indels.",
        type=int,
    )
    indel_cutoff.add_argument(
        "--indel-score-cutoff",
        help="Score to use as cutoff for indels.",
        type=float,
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

    return parser


if __name__ == "__main__":
    main(get_script_argument_parser().parse_args())

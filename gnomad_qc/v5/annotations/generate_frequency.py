"""
Generate gnomAD v5 genome frequencies.

gnomAD v5 adds no new gnomAD samples, so ``--process-gnomad`` reuses the v4 counts:
it computes AC, AN, homozygote counts and age histograms for the samples that
withdrew consent after v4 and subtracts them, and keeps v4's adj quality histograms
of the alt carriers as they are.
All of Us (AoU) via ``--process-aou`` aggregates AC, homozygote counts and histograms
from the AoU VDS variant data. ``--merge-datasets`` combines the two tables, takes
AoU's AN, and gnomAD's for variants gnomAD lacks, from the all-sites AN release
``compute_coverage.py`` wrote, and adds AF, FAF, grpmax and the inbreeding
coefficient.

Genome-wide, ``--use-batch-fanout`` fans the AoU step out in Query-on-Batch using the
interval chunk layout ``compute_coverage.py`` already wrote beside its AN table, and
``--merge-freq-chunks`` tree-merges the chunk tables.

Examples::

    # AoU: fan out, then merge.
    generate_frequency.py --process-aou --use-batch-fanout
    generate_frequency.py --process-aou --merge-freq-chunks
    # AoU as a single job on a test region.
    generate_frequency.py --process-aou --test-region chr22:10510002-11110002
    # gnomAD, then the merge, which needs both tables and the all-sites AN release.
    generate_frequency.py --process-gnomad
    generate_frequency.py --merge-datasets
"""

import logging
from collections.abc import Callable

import hail as hl
from gnomad.resources.grch38.gnomad import GEN_ANC_GROUPS_TO_REMOVE_FOR_GRPMAX
from gnomad.sample_qc.sex import adjust_sex_ploidy
from gnomad.utils.annotations import (
    _read_reduction_globals,
    age_hists_expr,
    annotate_adj,
    bi_allelic_site_inbreeding_expr,
    expand_strata_array_from_leaves,
    faf_expr,
    gen_anc_faf_max_expr,
    grpmax_expr,
    merge_array_expressions,
    merge_histograms,
    qual_hist_expr,
    set_xx_y_metrics_to_na_expr,
)
from gnomad.utils.filtering import filter_arrays_by_meta
from gnomad.utils.release import make_freq_index_dict_from_meta
from hail.utils import new_temp_file

from gnomad_qc.resource_utils import check_resource_existence
from gnomad_qc.v3.resources.release import release_sites as v3_release_sites
from gnomad_qc.v3.utils import hom_alt_depletion_fix
from gnomad_qc.v4.resources.release import release_sites
from gnomad_qc.v5.annotations.annotation_utils import annotate_adj_no_dp
from gnomad_qc.v5.annotations.batch_fanout import (
    apply_path_suffix,
    parse_region_interval,
    spans_sex_chromosome,
    split_intervals,
)
from gnomad_qc.v5.resources.annotations import coverage_and_an_path, group_membership
from gnomad_qc.v5.resources.basics import get_aou_vds, get_gnomad_v5_genomes_vds
from gnomad_qc.v5.resources.meta import meta

logging.basicConfig(
    format="%(levelname)s (%(name)s %(lineno)s): %(message)s",
    level=logging.INFO,
    force=True,
)
logger = logging.getLogger("v5_frequency")
AGE_HIST_BINS = (30, 80, 10)
# Dropped from both datasets: gq_hist_all is built per site by compute_coverage.py.
ALL_SAMPLE_QUAL_HISTS = ("gq_hist_all", "dp_hist_all")
# Global compute_coverage.py writes on the group-membership HT and its AN tables.
GM_FINGERPRINT = "group_membership_fingerprint"


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------


def _release_meta(project: str, environment: str) -> hl.Table:
    """
    Return sex karyotype and age for one project's release samples with reasonable partition count.

    :param project: ``"aou"`` or ``"gnomad"``.
    :param environment: Compute environment.
    :return: Table keyed by ``s`` with ``sex_karyotype`` and ``age``.
    """
    ht = meta(data_type="genomes", environment=environment).ht()
    ht = ht.filter((ht.project_meta.project == project) & ht.release)
    return ht.select("sex_karyotype", age=ht.project_meta.age).naive_coalesce(10)


def _group_membership_ht(data_set: str, test: bool, environment: str) -> hl.Table:
    """
    Read the group-membership HT ``compute_coverage.py`` built the AN with.

    The strata and samples must match the ones the AN was built with, so a missing HT
    is an error rather than something to rebuild. The gnomAD HT's coverage-only
    ``v3_release`` stratum is dropped.

    :param data_set: ``"aou"`` or ``"gnomad"``.
    :param test: Read the test-scoped path.
    :param environment: Compute environment.
    :return: HT with a ``group_membership`` array and ``freq_meta`` and
        ``freq_meta_sample_count`` globals. AoU's is cell-reduced, with ``_full``
        globals that map cells back to the full strata.
    """
    path = apply_path_suffix(
        group_membership(test=test, data_set=data_set, environment=environment).path,
        "cells",
    )
    check_resource_existence(
        input_step_resources={"compute_coverage.py --write-group-membership-ht": [path]}
    )
    ht = hl.read_table(path)
    if data_set == "gnomad":
        freq_meta, arrays = filter_arrays_by_meta(
            ht.freq_meta,
            {
                "group_membership": ht.group_membership,
                "freq_meta_sample_count": ht.index_globals().freq_meta_sample_count,
            },
            items_to_filter=["v3_release"],
            keep=False,
        )
        ht = ht.annotate(group_membership=arrays["group_membership"]).annotate_globals(
            freq_meta=freq_meta,
            freq_meta_sample_count=arrays["freq_meta_sample_count"],
        )
    return ht


def _check_same_group_membership(freq_ht: hl.Table, an_ht: hl.Table, name: str) -> None:
    """
    Raise if the counts and the AN were built with different group-membership HTs.

    ``compute_coverage.py`` stamps a digest of the samples in each group on the
    group-membership HT and on its AN tables. Tables written before it did are not
    compared.

    :param freq_ht: Table carrying the fingerprint of the HT the counts used.
    :param an_ht: AN table ``compute_coverage.py`` wrote.
    :param name: Dataset name for the messages.
    :return: None.
    """
    if GM_FINGERPRINT not in freq_ht.globals or GM_FINGERPRINT not in an_ht.globals:
        logger.warning(
            "%s tables carry no group-membership fingerprint, so only the sample"
            " counts are compared.",
            name,
        )
        return
    used = hl.eval(freq_ht.globals[GM_FINGERPRINT])
    an = hl.eval(an_ht.globals[GM_FINGERPRINT])
    if used != an:
        raise ValueError(
            f"The {name} counts and AN were built with different group-membership"
            f" HTs ({used[:12]} and {an[:12]}), so they cover different samples."
        )


def _carrier_hists(c: hl.expr.StructExpression) -> hl.expr.StructExpression:
    """
    Quality and age histogram aggregators over the carriers of one split row.

    v5 keeps only the adj quality histograms of the alt carriers; passing
    ``adj_expr`` would also build the raw ones.

    :param c: Carrier struct with ``GT``, ``GQ``, ``AD``, ``adj`` and ``age``.
    :return: Struct of ``qual_hists`` and ``age_hists`` aggregators.
    """
    return hl.struct(
        qual_hists=hl.agg.filter(
            c.adj,
            qual_hist_expr(
                gt_expr=c.GT,
                gq_expr=c.GQ,
                dp_expr=hl.sum(c.AD),
                ab_expr=c.AD[1] / hl.sum(c.AD),
            ).drop(*ALL_SAMPLE_QUAL_HISTS),
        ),
        age_hists=age_hists_expr(c.adj, c.GT, c.age),
    )


def _merge_hist_struct(
    hist1: hl.expr.StructExpression,
    hist2: hl.expr.StructExpression,
    operation: str = "sum",
    set_negatives_to_zero: bool = False,
) -> hl.expr.StructExpression:
    """
    Sum or subtract every histogram field of two histogram structs.

    A histogram missing from ``hist2`` leaves ``hist1``'s. One missing from ``hist1``
    takes ``hist2``'s for ``"sum"`` and stays missing for ``"diff"``, since there is
    nothing to subtract from.

    :param hist1: First struct of histograms.
    :param hist2: Second struct with the same fields.
    :param operation: ``"sum"`` or ``"diff"``.
    :param set_negatives_to_zero: Set a negative ``"diff"`` bin, ``n_smaller`` or
        ``n_larger`` to 0 instead of erroring. Default is False.
    :return: Struct of merged histograms.
    """

    def _merge(h1, h2):
        keep = hl.is_defined(h1)
        if operation == "sum":
            keep |= hl.is_defined(h2)
        return hl.or_missing(
            keep,
            merge_histograms(
                [h1, h2],
                operation=operation,
                set_negatives_to_zero=set_negatives_to_zero,
            ),
        )

    return hl.struct(
        **{field: _merge(hist1[field], hist2[field]) for field in hist1.dtype.fields}
    )


def _localize_carriers(mt: hl.MatrixTable, group_membership_ht: hl.Table) -> hl.Table:
    """
    Localize each row to its carriers, each listing the strata it counts toward.

    A carrier is a defined entry. It counts toward every stratum its sample is in,
    except the adj strata when the entry fails adj, so one explode and group_by in
    :func:`_aggregate_carriers` covers every stratum.

    :param mt: Variant MT with an ``adj`` entry field and an ``age`` column field.
    :param group_membership_ht: Membership HT whose ``group_membership`` array and
        ``freq_meta`` global define the strata.
    :return: Table of ``mt``'s rows with a ``carriers`` array of the defined entries,
        each with ``age`` and ``counted_in`` (stratum indices) added.
    """
    freq_meta = [dict(m) for m in hl.eval(group_membership_ht.freq_meta)]
    adj_groups = hl.literal([m.get("group", "NA") == "adj" for m in freq_meta])
    gm = group_membership_ht.select(
        strata=hl.enumerate(group_membership_ht.group_membership)
        .filter(lambda t: t[1])
        .map(lambda t: t[0])
    )
    strata = gm[mt.col_key].strata
    # A sample missing here would add nothing to AC but still count in the histograms.
    mt = mt.annotate_cols(
        strata=hl.case()
        .when(hl.is_defined(strata), strata)
        .or_error("Sample missing from the group membership HT: " + mt.s)
    )
    lt = mt.localize_entries("entries", "cols")
    carriers = (
        hl.enumerate(lt.entries)
        .filter(lambda t: hl.is_defined(t[1]))
        .map(
            lambda t: t[1].annotate(
                age=lt.cols[t[0]].age,
                counted_in=lt.cols[t[0]].strata.filter(
                    lambda g: ~adj_groups[g] | hl.coalesce(t[1].adj, False)
                ),
            )
        )
    )
    return lt.select(carriers=carriers).drop("cols")


def _aggregate_carriers(
    lt: hl.Table,
    group_membership_ht: hl.Table,
    hists: Callable[[hl.expr.StructExpression], hl.expr.StructExpression],
    with_an: bool = False,
) -> hl.Table:
    """
    Aggregate per-stratum AC and homozygote counts and histograms over carriers.

    Only diploid hom-alt calls are homozygotes, as in ``hl.agg.call_stats`` and so
    in v4, so hemizygous XY calls on chrX non-PAR and chrY are not.

    :param lt: Table from :func:`_localize_carriers`, keyed by the split
        ``locus, alleles``, with a ``GT`` on each carrier.
    :param group_membership_ht: The membership HT ``lt``'s ``counted_in`` indexes.
    :param hists: Returns the histogram aggregators over one carrier.
    :param with_an: Also sum ``AN``; only meaningful when ``lt`` is dense, so every
        called sample is a carrier. Default is False.
    :return: Table with ``hist_fields`` and ``strata`` (array of ``AC`` /
        ``homozygote_count`` structs, plus ``AN`` if requested, one per stratum).
    """
    n_groups = hl.eval(hl.len(group_membership_ht.freq_meta))

    def _counts(c):
        # Field order matches v4's freq structs, which the subtraction zips with.
        counts = {"AC": hl.agg.sum(c.GT.n_alt_alleles())}
        if with_an:
            counts["AN"] = hl.agg.sum(c.GT.ploidy)
        counts["homozygote_count"] = hl.agg.count_where(
            c.GT.is_diploid() & c.GT.is_hom_var()
        )
        return hl.struct(**counts)

    fields = ["AC"] + (["AN"] if with_an else []) + ["homozygote_count"]
    empty = hl.struct(**{f: hl.int64(0) for f in fields})
    lt = lt.annotate(
        hist_fields=lt.carriers.aggregate(hists),
        _by_stratum=lt.carriers.aggregate(
            lambda c: hl.agg.explode(
                lambda g: hl.agg.group_by(g, _counts(c)), c.counted_in
            )
        ),
    )
    return lt.select(
        "hist_fields",
        strata=hl.range(n_groups).map(lambda g: lt._by_stratum.get(g, empty)),
    )


def _int32_counts(strata: hl.expr.ArrayExpression) -> hl.expr.ArrayExpression:
    """
    Cast per-stratum counts to int32, the v4 release's type.

    :param strata: Array of count structs.
    :return: The array with int32 fields.
    """
    fields = strata.dtype.element_type.fields
    return strata.map(lambda s: hl.struct(**{f: hl.int32(s[f]) for f in fields}))


def _merge_ac_homalt(
    arrays: list[hl.expr.ArrayExpression],
    metas: list[hl.expr.ArrayExpression],
    sample_counts: list[hl.expr.ArrayExpression],
    operation: str = "sum",
    set_negatives_to_zero: bool = False,
    fields: tuple[str, ...] = ("AC", "homozygote_count"),
) -> tuple[hl.expr.ArrayExpression, list[dict[str, str]], hl.expr.ArrayExpression]:
    """
    Sum or subtract per-stratum counts, matching strata by meta.

    A missing array or stratum counts as 0. The output keeps the first array's
    strata order; ``"sum"`` appends strata found only in later arrays, ``"diff"``
    keeps only the first array's strata and errors on a negative result.

    :param arrays: ``freq`` arrays of count structs.
    :param metas: ``freq_meta`` of each array.
    :param sample_counts: ``freq_meta_sample_count`` of each array.
    :param operation: ``"sum"`` or ``"diff"``.
    :param set_negatives_to_zero: Set a negative ``"diff"`` count to 0 instead of
        erroring; a negative sample count still errors. Default is False.
    :param fields: Count fields of the structs. Default is AC and homozygote_count.
    :return: ``(freq, freq_meta, freq_meta_sample_count)``.
    """
    freq, freq_meta = merge_array_expressions(
        arrays,
        metas,
        operation=operation,
        set_negatives_to_zero=set_negatives_to_zero,
        struct_fields=list(fields),
    )
    # A negative sample count is a strata or sample mismatch, so it always errors.
    counts, _ = merge_array_expressions(sample_counts, metas, operation=operation)
    return freq, freq_meta, counts


# ---------------------------------------------------------------------------
# AoU
# ---------------------------------------------------------------------------


def _prepare_aou_vds(
    aou_vds: hl.vds.VariantDataset,
    group_membership_ht: hl.Table,
    environment: str,
    skip_sex_ploidy: bool,
) -> hl.MatrixTable:
    """
    Prepare the AoU variant data for the frequency aggregation.

    adj is computed on the unsplit call, as the all-sites AN's is, so AC and AN count
    the same genotypes.

    :param aou_vds: AoU VDS filtered to release samples.
    :param group_membership_ht: The cells HT from :func:`_group_membership_ht`.
    :param environment: Compute environment.
    :param skip_sex_ploidy: Skip the sex-ploidy adjustment; only valid when the
        read scope has no chrX/chrY loci.
    :return: Unsplit variant MT with ``LGT``, ``GQ``, ``LAD``, ``LA``, ``adj``
        entries, ``sex_karyotype`` and ``age`` on the columns, and the strata globals.
    """
    vmt = aou_vds.variant_data
    release = _release_meta("aou", environment)
    m = release[vmt.col_key]
    vmt = vmt.select_cols(sex_karyotype=m.sex_karyotype, age=m.age)
    vmt = vmt.select_entries("LGT", "GQ", "LAD", "LA")
    if not skip_sex_ploidy:
        vmt = adjust_sex_ploidy(
            vmt, vmt.sex_karyotype, xy_str="XY", xx_str="XX", gt_field="LGT"
        )
    vmt = annotate_adj_no_dp(vmt)
    gg = group_membership_ht.index_globals()
    return vmt.select_globals(
        freq_meta=gg.freq_meta_full,
        freq_meta_sample_count=gg.freq_meta_sample_count_full,
        age_distribution=release.aggregate(hl.agg.hist(release.age, *AGE_HIST_BINS)),
        downsamplings=gg.downsamplings,
        **({GM_FINGERPRINT: gg[GM_FINGERPRINT]} if GM_FINGERPRINT in gg else {}),
    )


def _sparse_split_strata_and_hists(
    mt: hl.MatrixTable, group_membership_ht: hl.Table
) -> hl.Table:
    """
    Split multi-allelics and aggregate per-stratum counts and histograms over carriers.

    Compacting to carriers before the split keeps the work proportional to carriers
    rather than samples. The split follows ``sparse_split_multi`` with
    ``filter_changed_loci=True``, except that a bi-allelic row is min-repped when that
    keeps its locus.

    :param mt: Prepared, unsplit variant MT from :func:`_prepare_aou_vds`.
    :param group_membership_ht: Membership HT whose ``group_membership`` array and
        ``freq_meta`` global define the strata (cells).
    :return: Table keyed by the split ``locus, alleles`` with ``hist_fields`` and
        ``strata`` (array of ``AC`` / ``homozygote_count`` structs, one per stratum)
        and ``mt``'s globals.
    """
    lt = _localize_carriers(mt, group_membership_ht)

    def _split_struct(i):
        return hl.bind(
            lambda mr: hl.case()
            .when(
                mr.locus == lt.locus,
                hl.struct(locus=lt.locus, alleles=mr.alleles, a_index=i),
            )
            .when(
                hl.len(lt.alleles) == 2,
                hl.struct(locus=lt.locus, alleles=lt.alleles, a_index=i),
            )
            .or_missing(),
            hl.min_rep(lt.locus, [lt.alleles[0], lt.alleles[i]]),
        )

    # Sorted by alleles so the exploded rows are in key order for the re-key below.
    splits = hl.if_else(
        hl.len(lt.alleles) < 2,
        [hl.struct(locus=lt.locus, alleles=lt.alleles, a_index=1)],
        hl.sorted(
            hl.range(1, hl.len(lt.alleles)).map(_split_struct).filter(hl.is_defined),
            key=lambda s: s.alleles,
        ),
    )

    def _split_carrier(e, a_index):
        lai = hl.fold(
            lambda acc, k: hl.if_else(e.LA[k] == a_index, k, acc),
            hl.missing(hl.tint32),
            hl.range(hl.len(e.LA)),
        )

        def _with_lai(lai):
            non_ref_ad = hl.or_else(e.LAD[lai], 0)
            return e.annotate(
                GT=hl.if_else(
                    e.LGT.is_non_ref(),
                    hl.downcode(e.LGT, hl.or_else(lai, hl.len(e.LA))),
                    e.LGT,
                ),
                AD=hl.or_missing(
                    hl.is_defined(e.LAD), [hl.sum(e.LAD) - non_ref_ad, non_ref_ad]
                ),
            ).drop("LGT", "LAD", "LA")

        return hl.bind(_with_lai, lai)

    lt = lt.annotate(_split=splits).explode("_split")
    # Re-key as sparse_split_multi does so no sort is triggered.
    lt = lt._key_by_assert_sorted("locus")
    lt = lt.transmute(
        alleles=lt._split.alleles,
        carriers=lt.carriers.map(lambda e: _split_carrier(e, lt._split.a_index)),
    )
    lt = lt._key_by_assert_sorted("locus", "alleles")
    return _aggregate_carriers(lt, group_membership_ht, _carrier_hists)


def _region_read_intervals(
    test_region: list[str] | None, read_subintervals: int | None
) -> list[hl.utils.Interval] | None:
    """
    Turn ``--test-region`` strings into read intervals, tiled for parallelism.

    :param test_region: Region strings, or None.
    :param read_subintervals: Slices per region (see :func:`split_intervals`).
    :return: Read intervals, or None when no region was given.
    """
    if not test_region:
        return None
    intervals = [parse_region_interval(r) for r in test_region]
    return split_intervals(intervals, read_subintervals or 1)


def process_aou_dataset(
    environment: str,
    test: bool = False,
    test_vds: bool = False,
    test_partitions: int | None = None,
    chrom: str | None = None,
    read_intervals: list[hl.utils.Interval] | None = None,
) -> hl.Table:
    """
    Compute AoU per-stratum AC and homozygote counts and histograms over carriers.

    One pipeline for both the single job and each fan-out chunk; only the read
    scope differs. AN and AF are added by the merge from the all-sites AN release,
    because AN needs the reference blocks while these counts only need the carriers.

    :param environment: Compute environment.
    :param test: Use test paths.
    :param test_vds: Read the test VDS.
    :param test_partitions: Keep only this many leading VDS partitions.
    :param chrom: Single contig to scope the reads to.
    :param read_intervals: Read-time intervals (a region or a layout chunk).
    :return: Table with ``freq`` and ``histograms``.
    """
    group_membership_ht = _group_membership_ht("aou", test, environment)
    aou_vds = get_aou_vds(
        annotate_meta=False,
        release_only=True,
        test=test_vds,
        filter_partitions=list(range(test_partitions)) if test_partitions else None,
        chrom=chrom,
        read_intervals=read_intervals,
        log_sample_counts=False,
        environment=environment,
    )
    vmt = _prepare_aou_vds(
        aou_vds,
        group_membership_ht,
        environment,
        skip_sex_ploidy=not spans_sex_chromosome(read_intervals, chrom),
    )
    ht = _sparse_split_strata_and_hists(vmt, group_membership_ht)

    # Cells back to the full strata, which the merge matches to the AN release.
    r = _read_reduction_globals(group_membership_ht.globals)
    ht = ht.select(
        freq=_int32_counts(
            expand_strata_array_from_leaves(
                ht.strata, r["leaf_indices"], r["decomposition"], r["n_full"]
            )
        ),
        histograms=hl.struct(
            qual_hists=ht.hist_fields.qual_hists,
            age_hists=ht.hist_fields.age_hists,
        ),
    )
    return select_final_dataset_fields(ht, dataset="aou")


# ---------------------------------------------------------------------------
# gnomAD
# ---------------------------------------------------------------------------


def _prepare_consent_mt(
    test_vds: bool = False,
    test_partitions: int | None = None,
    chrom: str | None = None,
) -> hl.MatrixTable:
    """
    Load, split and densify the samples that withdrew consent after v4.

    Dense so their AN is counted over the same genotypes as their AC, hom-ref
    included, as v4's was.

    A variant none of them has an entry for is dropped, and ``_subtract_consent``
    takes their AN there from the all-sites AN. On chrX and chrY non-PAR every
    variant is kept and counted here instead: the all-sites AN counts an XY hom-ref
    call at a lower depth cutoff than v4's per-variant AN did.

    :param test_vds: Read the test VDS.
    :param test_partitions: Keep only this many leading partitions, of ``chrom``
        when it is given.
    :param chrom: Single contig to scope the load to.
    :return: Split dense MT of the withdrawn samples.
    """
    # The loader's own sample filter costs about half as much, so the one below that
    # keeps every chrX and chrY non-PAR variant runs only when the load can hold them.
    has_sex_chrom = chrom in (None, "chrX", "chrY")
    vds = get_gnomad_v5_genomes_vds(
        release_only=not has_sex_chrom,
        consent_drop_only=not has_sex_chrom,
        test=test_vds,
        annotate_meta=True,
        filter_partitions=(
            list(range(test_partitions)) if test_partitions is not None else None
        ),
        chrom=chrom,
    )
    if has_sex_chrom:
        vmt = vds.variant_data
        vmt = vmt.filter_cols(vmt.meta.release & vmt.meta.consent_drop)
        vmt = vmt.filter_rows(
            (hl.agg.count() > 0) | vmt.locus.in_x_nonpar() | vmt.locus.in_y_nonpar()
        )
        rmt = vds.reference_data
        rmt = rmt.filter_cols(hl.is_defined(vmt.cols()[rmt.col_key]))
        vds = hl.vds.VariantDataset(rmt.filter_rows(hl.agg.count() > 0), vmt)
    logger.info(
        "VDS filtered to %s consent-withdrawal samples.", vds.variant_data.count_cols()
    )
    # Few samples, so fewer, fuller partitions: the QoB driver collects one result per
    # partition and died at chr22's 1,480.
    n_parts = max(1, vds.variant_data.n_partitions() // 15)
    vmt = vds.variant_data.naive_coalesce(n_parts)
    meta = vmt.meta
    vmt = vmt.select_cols(
        sex_karyotype=meta.sex_imputation.sex_karyotype,
        # v3.1 fell back to the bin midpoint when the exact age was missing.
        age=hl.coalesce(meta.project_meta.age, meta.project_meta.age_alt),
    )
    # LPL stays so the split recalculates GQ from the downcoded PL, as it did for
    # v3.1; without it the site-level GQ is kept and adj changes at multi-allelic
    # sites.
    vmt = vmt.select_entries(
        "LA", "LAD", "LPL", "DP", "GQ", "LGT", _het_non_ref=vmt.LGT.is_het_non_ref()
    )
    vds = hl.vds.VariantDataset(vds.reference_data.naive_coalesce(n_parts), vmt)
    vds = vds.checkpoint(new_temp_file("consent_samples_vds", "vds"))
    return hl.vds.to_dense_mt(hl.vds.split_multi(vds, filter_changed_loci=True))


def _consent_freq_ht(mt: hl.MatrixTable, test: bool, environment: str) -> hl.Table:
    """
    AC, AN, homozygote counts and age histograms of the consent-withdrawal samples.

    The strata and samples are the ones ``compute_coverage.py`` subtracted from the
    v4 all-sites AN.

    :param mt: Split dense MT from :func:`_prepare_consent_mt`.
    :param test: Use test paths.
    :param environment: Compute environment.
    :return: Table with ``freq`` (``AC`` / ``AN`` / ``homozygote_count`` per
        stratum), ``age_hists`` and the strata globals.
    """
    # v3.1's order, which v4 inherited: adj, then sex ploidy, then the hom-alt fix.
    # v4 counted with the het-ref AB reading gnomad_methods had before 0.9.1.
    mt = annotate_adj(mt, legacy_het_ab=True)
    mt = adjust_sex_ploidy(mt, mt.sex_karyotype, xy_str="XY", xx_str="XX")
    v30 = v3_release_sites(public=True).versions["3.0"].ht()[mt.row_key]
    # Alleles carried by no v3.0 release sample have no row in the public v3.0
    # release. The internal v3.0 table v3.1's hom-alt fix read gave them AF 0, so use
    # 0. Where that AF was missing instead, the subtraction zeroes and counts the
    # resulting negatives.
    mt = mt.annotate_rows(_v30_af=hl.if_else(hl.is_defined(v30), v30.freq[0].AF, 0.0))
    mt = mt.annotate_entries(
        GT=hom_alt_depletion_fix(
            mt.GT,
            # Where the v3.0 AF is missing, v4 has v3.1.1's fix, which turned every het
            # with AB above 0.9 or missing into a missing call, het non-ref or not.
            het_non_ref_expr=mt._het_non_ref & hl.is_defined(mt._v30_af),
            af_expr=mt._v30_af,
            ab_expr=mt.AD[1] / mt.DP,
            use_v3_1_correction=True,
        ),
        # v4's age histograms predate the v3.1.2 het non-ref patch, so skip its check.
        _age_GT=hom_alt_depletion_fix(
            mt.GT,
            het_non_ref_expr=hl.bool(False),
            af_expr=mt._v30_af,
            ab_expr=mt.AD[1] / mt.DP,
            use_v3_1_correction=True,
        ),
    )
    gm_ht = _group_membership_ht("gnomad", test, environment)
    ht = _aggregate_carriers(
        _localize_carriers(mt, gm_ht),
        gm_ht,
        lambda c: hl.struct(age_hists=age_hists_expr(c.adj, c._age_GT, c.age)),
        with_an=True,
    )
    gg = gm_ht.index_globals()
    ht = ht.select(
        freq=_int32_counts(ht.strata), age_hists=ht.hist_fields.age_hists
    ).select_globals(
        freq_meta=gg.freq_meta,
        freq_meta_sample_count=gg.freq_meta_sample_count,
        **({GM_FINGERPRINT: gg[GM_FINGERPRINT]} if GM_FINGERPRINT in gg else {}),
    )
    return ht.checkpoint(new_temp_file("consent_freq_and_hists", "ht"))


def _subtract_consent(
    v4_ht: hl.Table, consent_ht: hl.Table, consent_an_ht: hl.Table
) -> hl.Table:
    """
    Subtract the consent-withdrawal counts and age histograms from the v4 table.

    Where the withdrawn samples have no row for a variant they are hom-ref or
    uncalled there, so only their all-sites AN at the locus is subtracted. That does
    not happen on chrX and chrY non-PAR, where they have a row for every variant.

    A count or age-histogram bin can only go negative where a withdrawn genotype v4
    never counted is subtracted; it is set to 0, as v4 did for the samples it subtracted.
    ``n_negative_set_to_zero`` counts the strata whose AC or homozygote count was set
    to 0, ``n_an_set_to_zero`` those whose AN was, and ``n_an_below_ac`` the strata
    left with AN below AC.

    :param v4_ht: v4 release table with ``freq`` of ``AC`` / ``AN`` /
        ``homozygote_count`` structs.
    :param consent_ht: Table from :func:`_consent_freq_ht`.
    :param consent_an_ht: All-sites AN of the withdrawn samples, keyed by locus.
    :return: v4 table with ``freq``, ``histograms.age_hists`` and the strata
        globals updated, and the three counts above added.
    """
    # The diff drops withdrawn strata v4 lacks without an error, so check first.
    v4_meta = hl.eval(v4_ht.freq_meta)
    consent_meta, consent_counts = hl.eval(
        (consent_ht.freq_meta, consent_ht.freq_meta_sample_count)
    )
    site_meta, site_counts = hl.eval(
        (consent_an_ht.strata_meta, consent_an_ht.strata_sample_count)
    )
    for name, meta in (("v4", v4_meta), ("the all-sites AN", site_meta)):
        missing = [m for m in consent_meta if m not in meta]
        if missing:
            raise ValueError(f"Withdrawn-sample strata missing from {name}: {missing}")
    if list(consent_counts) != [site_counts[site_meta.index(m)] for m in consent_meta]:
        raise ValueError(
            "Withdrawn-sample counts differ between the group-membership HT and the"
            " all-sites AN, so the two were built over different samples."
        )
    _check_same_group_membership(consent_ht, consent_an_ht, "gnomAD")
    consent = consent_ht[v4_ht.key]
    site_an = consent_an_ht[v4_ht.locus].AN
    hom_ref = hl.literal([site_meta.index(m) for m in consent_meta]).map(
        lambda i: hl.struct(
            AC=0, AN=hl.int32(hl.or_else(site_an[i], 0)), homozygote_count=0
        )
    )
    ht = v4_ht.annotate(
        consent_freq=hl.or_else(consent.freq, hom_ref),
        consent_age_hists=consent.age_hists,
    )
    ht = ht.annotate_globals(
        consent_freq_meta=consent_ht.index_globals().freq_meta,
        consent_freq_meta_sample_count=consent_ht.index_globals().freq_meta_sample_count,
    )
    g = ht.index_globals()
    freq, freq_meta, counts = _merge_ac_homalt(
        [ht.freq, ht.consent_freq],
        [g.freq_meta, g.consent_freq_meta],
        [g.freq_meta_sample_count, g.consent_freq_meta_sample_count],
        operation="diff",
        set_negatives_to_zero=True,
        fields=("AC", "AN", "homozygote_count"),
    )
    # Strata where the withdrawn counts exceed v4's, so the diff above was set to 0.
    excess, _ = merge_array_expressions(
        [ht.consent_freq, ht.freq],
        [g.consent_freq_meta, g.freq_meta],
        operation="diff",
        set_negatives_to_zero=True,
        struct_fields=["AC", "AN", "homozygote_count"],
    )
    ht = ht.annotate(
        freq=freq,
        n_negative_set_to_zero=hl.len(
            excess.filter(lambda x: (x.AC > 0) | (x.homozygote_count > 0))
        ),
        n_an_set_to_zero=hl.len(excess.filter(lambda x: x.AN > 0)),
        n_an_below_ac=hl.len(freq.filter(lambda x: x.AC > x.AN)),
        histograms=ht.histograms.annotate(
            age_hists=_merge_hist_struct(
                ht.histograms.age_hists,
                ht.consent_age_hists,
                operation="diff",
                set_negatives_to_zero=True,
            )
        ),
    ).drop("consent_freq", "consent_age_hists")
    return ht.annotate_globals(freq_meta=freq_meta, freq_meta_sample_count=counts)


def process_gnomad_dataset(
    environment: str,
    an_environment: str,
    test: bool = False,
    test_vds: bool = False,
    test_partitions: int | None = None,
    chrom: str | None = None,
) -> hl.Table:
    """
    Build the gnomAD v5 count and histogram table from the v4 release.

    :param environment: Compute environment.
    :param an_environment: Environment (bucket) of the withdrawn samples' all-sites AN.
    :param test: Use test paths and restrict v4 to the consent sites.
    :param test_vds: Read the test VDS.
    :param test_partitions: Keep only this many leading partitions, of ``chrom``
        when it is given.
    :param chrom: Single contig; the v4 table is scoped to it so a per-contig output
        holds only that contig.
    :return: Table with ``freq`` (``AC`` / ``AN`` / ``homozygote_count`` per
        stratum), ``histograms``, ``n_negative_set_to_zero``, ``n_an_set_to_zero``
        and ``n_an_below_ac``.
    """
    v4_ht = release_sites(data_type="genomes").ht()
    # The HGDP/1KG subset strata have no all-sites AN to merge with AoU, so v5 drops
    # them, as the v4.1 joint release did.
    freq_meta, arrays = filter_arrays_by_meta(
        v4_ht.freq_meta,
        {
            "freq": v4_ht.freq,
            "freq_meta_sample_count": v4_ht.index_globals().freq_meta_sample_count,
        },
        items_to_filter=["subset"],
        keep=False,
    )
    v4_ht = v4_ht.select(
        freq=arrays["freq"].map(lambda f: f.select("AC", "AN", "homozygote_count")),
        # v4 copied these from the v3.1.2 release, so variants new in v4 have none.
        # Only the age histograms are adjusted for the withdrawn samples, below.
        histograms=v4_ht.histograms.select(
            qual_hists=v4_ht.histograms.qual_hists.drop(*ALL_SAMPLE_QUAL_HISTS),
            age_hists=v4_ht.histograms.age_hists,
        ),
    ).select_globals(
        freq_meta=freq_meta,
        freq_meta_sample_count=arrays["freq_meta_sample_count"],
    )
    if chrom:
        v4_ht = hl.filter_intervals(v4_ht, [hl.parse_locus_interval(chrom)])
    mt = _prepare_consent_mt(test_vds, test_partitions, chrom)
    consent_ht = _consent_freq_ht(mt, test, environment)
    if test:
        v4_ht = v4_ht.filter(hl.is_defined(consent_ht[v4_ht.key]))
        v4_ht = v4_ht.naive_coalesce(100).checkpoint(new_temp_file("v4_test", "ht"))
    consent_an_ht = coverage_and_an_path(
        test=test, data_set="gnomad", environment=an_environment
    ).ht()
    ht = _subtract_consent(v4_ht, consent_ht, consent_an_ht)
    # Recomputed from the v5 meta, which already excludes the withdrawn samples,
    # rather than subtracted from v4's global.
    release = _release_meta("gnomad", environment)
    ht = ht.annotate_globals(
        age_distribution=release.aggregate(hl.agg.hist(release.age, *AGE_HIST_BINS))
    )
    return select_final_dataset_fields(ht, dataset="gnomad")


# ---------------------------------------------------------------------------
# Merge, FAF and final fields
# ---------------------------------------------------------------------------


def select_final_dataset_fields(ht: hl.Table, dataset: str = "gnomad") -> hl.Table:
    """
    Keep the fields of a per-dataset table or of the final merged table.

    :param ht: Table to trim.
    :param dataset: ``"gnomad"``, ``"aou"`` or ``"merged"``.
    :return: Trimmed table.
    """
    if dataset not in ["gnomad", "aou", "merged"]:
        raise ValueError(f"Invalid dataset: {dataset}")
    if dataset in ["gnomad", "aou"]:
        final_globals = ["freq_meta", "freq_meta_sample_count", "age_distribution"]
        if dataset == "aou":
            # Only AoU has downsamplings; the v4 genomes release carries none.
            final_globals.append("downsamplings")
        if GM_FINGERPRINT in ht.globals:
            final_globals.append(GM_FINGERPRINT)
        # --process-gnomad reports these after the write; the merge drops them.
        fields = (
            ["n_negative_set_to_zero", "n_an_set_to_zero", "n_an_below_ac"]
            if dataset == "gnomad"
            else []
        )
        return ht.select("freq", "histograms", *fields).select_globals(*final_globals)
    ht = ht.annotate_globals(
        freq_index_dict=make_freq_index_dict_from_meta(ht.freq_meta),
        faf_index_dict=make_freq_index_dict_from_meta(ht.faf_meta),
    )
    return ht.select(
        "freq", "faf", "grpmax", "fafmax", "inbreeding_coeff", "histograms"
    ).select_globals(
        "freq_meta",
        "freq_index_dict",
        "freq_meta_sample_count",
        "faf_meta",
        "faf_index_dict",
        "age_distribution",
        "aou_downsamplings",
    )


def merge_gnomad_and_aou_frequencies(
    gnomad_freq_ht: hl.Table, aou_freq_ht: hl.Table, an_ht: hl.Table
) -> hl.Table:
    """
    Combine the gnomAD and AoU counts into one ``freq`` array.

    The tables are outer-joined so a variant seen in only one dataset is kept. Counts
    of the strata the two tables share are summed, and the AoU strata are kept again
    as an ``aou`` subset (AoU downsamplings appear only there). Each dataset's AN is
    counted the way its AC is: gnomAD's own per-variant AN where gnomAD has the
    variant, and the all-sites AN for AoU and for a variant gnomAD lacks, as in the
    v4.1 joint release. Histograms and the age distribution are summed too; a
    histogram one dataset lacks takes the other's. Variants with raw AC 0 in both
    datasets are dropped.

    :param gnomad_freq_ht: gnomAD AC, AN, homozygote-count and histogram table.
    :param aou_freq_ht: AoU AC, homozygote-count and histogram table.
    :param an_ht: v5 all-sites AN release table, keyed by locus, built over the same
        strata and samples.
    :return: Merged table with ``freq``, ``histograms`` and the strata globals.
    """
    aou = aou_freq_ht.select(
        aou_freq=aou_freq_ht.freq, aou_histograms=aou_freq_ht.histograms
    ).select_globals()
    ht = gnomad_freq_ht.join(aou, how="outer")
    ag = aou_freq_ht.index_globals()
    ht = ht.annotate_globals(
        aou_freq_meta=ag.freq_meta,
        aou_freq_meta_sample_count=ag.freq_meta_sample_count,
        aou_age_distribution=ag.age_distribution,
        aou_downsamplings=ag.downsamplings,
    )
    g = ht.index_globals()
    has_gnomad = hl.is_defined(ht.freq)
    merged_freq, merged_meta, counts = _merge_ac_homalt(
        [ht.freq.map(lambda f: f.select("AC", "homozygote_count")), ht.aou_freq],
        [g.freq_meta, g.aou_freq_meta],
        [g.freq_meta_sample_count, g.aou_freq_meta_sample_count],
    )
    merged_meta = [dict(m) for m in merged_meta]
    global_idx = [i for i, d in enumerate(merged_meta) if "downsampling" not in d]
    aou_metas = [dict(m) for m in hl.eval(aou_freq_ht.freq_meta)]
    freq_meta = [merged_meta[i] for i in global_idx] + [
        {**d, "subset": "aou"} for d in aou_metas
    ]
    sample_counts = hl.eval(
        hl.array([counts[i] for i in global_idx]).extend(g.aou_freq_meta_sample_count)
    )
    an_meta, an_counts = hl.eval((an_ht.strata_meta, an_ht.strata_sample_count))
    an_meta = [dict(m) for m in an_meta]
    no_an = [m for m in freq_meta if m not in an_meta]
    if no_an:
        raise ValueError(f"Strata missing from the all-sites AN table: {no_an}")
    an_idx = [an_meta.index(m) for m in freq_meta]
    if sample_counts != [an_counts[i] for i in an_idx]:
        raise ValueError(
            "Freq and all-sites AN strata sample counts differ, so AC and AN were"
            " computed over different samples."
        )

    # A dataset with no row at a variant has no carriers there.
    no_aou_row = hl.range(len(aou_metas)).map(
        lambda _: hl.struct(AC=0, homozygote_count=0)
    )
    ac_hom = hl.array([merged_freq[i] for i in global_idx]).extend(
        hl.or_else(ht.aou_freq, no_aou_row)
    )
    an = an_ht[ht.locus].AN
    gnomad_metas = [dict(m) for m in hl.eval(gnomad_freq_ht.freq_meta)]

    def _joint_an(j):
        meta = freq_meta[j]
        aou_an = (
            hl.int32(an[an_meta.index({**meta, "subset": "aou"})])
            if meta in aou_metas
            else 0
        )
        # Read from gnomAD's own row: an expression shared across these branches
        # would be recomputed in each one.
        gnomad_an = (
            hl.or_else(ht.freq[gnomad_metas.index(meta)].AN, 0)
            if meta in gnomad_metas
            else 0
        )
        return hl.if_else(has_gnomad, gnomad_an + aou_an, hl.int32(an[an_idx[j]]))

    n_joint = len(global_idx)
    an_expr = hl.array([_joint_an(j) for j in range(n_joint)]).extend(
        hl.literal(an_idx[n_joint:]).map(lambda i: hl.int32(an[i]))
    )
    # select, so the per-dataset fields are not carried into the merge's checkpoint.
    ht = ht.select(
        freq=hl.zip(ac_hom, an_expr).map(
            lambda x: hl.struct(
                AC=x[0].AC,
                AF=hl.or_missing(x[1] > 0, x[0].AC / x[1]),
                AN=x[1],
                homozygote_count=x[0].homozygote_count,
            )
        ),
        histograms=hl.struct(
            qual_hists=_merge_hist_struct(
                ht.histograms.qual_hists, ht.aou_histograms.qual_hists
            ),
            age_hists=_merge_hist_struct(
                ht.histograms.age_hists, ht.aou_histograms.age_hists
            ),
        ),
    )
    # Variants left with no raw carrier in either dataset (dead alleles, or carried
    # only by the withdrawn samples) are dropped, as v4's release filtered raw AC > 0.
    ht = ht.filter(ht.freq[freq_meta.index({"group": "raw"})].AC > 0)
    ht = ht.annotate_globals(
        freq_meta=freq_meta,
        freq_meta_sample_count=sample_counts,
        age_distribution=merge_histograms(
            [g.age_distribution, g.aou_age_distribution], operation="sum"
        ),
    )
    # As in v3 and v4, XX strata have no call stats on chrY.
    freq_index_dict = hl.literal(make_freq_index_dict_from_meta(hl.literal(freq_meta)))
    return ht.annotate(
        freq=set_xx_y_metrics_to_na_expr(ht, freq_index_dict_expr=freq_index_dict)
    )


def calculate_faf_and_grpmax_annotations(ht: hl.Table) -> hl.Table:
    """
    Add FAF, grpmax and fafmax, overall and for the AoU subset, and inbreeding_coeff.

    :param ht: Merged frequency table.
    :return: Table with ``faf``, ``grpmax``, ``fafmax``, ``inbreeding_coeff`` and
        the ``faf_meta`` global.
    """
    freq_meta = ht.index_globals().freq_meta
    excluded = GEN_ANC_GROUPS_TO_REMOVE_FOR_GRPMAX["v5"]
    faf_exprs, faf_meta_exprs, grpmax_exprs, fafmax_exprs = [], [], {}, {}
    for dataset, subset in (("gnomad", None), ("aou", "aou")):
        faf, faf_meta = faf_expr(ht.freq, freq_meta, ht.locus, excluded, subset=subset)
        grpmax_exprs[dataset] = grpmax_expr(ht.freq, freq_meta, excluded, subset=subset)
        fafmax_exprs[dataset] = gen_anc_faf_max_expr(faf, faf_meta, subset=subset)
        faf_exprs.append(faf)
        faf_meta_exprs.append(faf_meta)
    ht = ht.annotate(
        faf=hl.flatten(faf_exprs),
        grpmax=hl.struct(**grpmax_exprs),
        fafmax=hl.struct(**fafmax_exprs),
        # freq[1] is raw: the merge keeps v4's order, adj then raw.
        inbreeding_coeff=bi_allelic_site_inbreeding_expr(callstats_expr=ht.freq[1]),
    )
    return ht.annotate_globals(faf_meta=hl.flatten(faf_meta_exprs))

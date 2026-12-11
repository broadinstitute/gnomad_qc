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

from collections.abc import Callable

import hail as hl
from gnomad.sample_qc.sex import adjust_sex_ploidy
from gnomad.utils.annotations import (
    _read_reduction_globals,
    age_hists_expr,
    expand_strata_array_from_leaves,
    qual_hist_expr,
)
from gnomad.utils.filtering import filter_arrays_by_meta
from gnomad.utils.release import make_freq_index_dict_from_meta

from gnomad_qc.resource_utils import check_resource_existence
from gnomad_qc.v5.annotations.annotation_utils import annotate_adj_no_dp
from gnomad_qc.v5.annotations.batch_fanout import (
    apply_path_suffix,
    parse_region_interval,
    spans_sex_chromosome,
    split_intervals,
)
from gnomad_qc.v5.resources.annotations import group_membership
from gnomad_qc.v5.resources.basics import get_aou_vds
from gnomad_qc.v5.resources.meta import meta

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

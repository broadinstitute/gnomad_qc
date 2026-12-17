"""
Hail Batch relay fan-out for the v5 annotation scripts.

A Query-on-Batch run has one driver, and a driver crash loses everything it was
computing. The scripts therefore cut the genome into chunks and run each chunk from
its own small, non-spot Batch job (a "relay") that starts a QoB driver inside its
container. A crash then costs one chunk, and a rerun skips the chunks that already
have a ``_SUCCESS`` marker. The orchestrator that submits the relays never starts
Hail.

Chunk outputs are stored under a hash of the chunk layout. The layout is sampled
without a fixed seed, so each regeneration moves the cut points, and a chunk left
behind by an older layout must not be taken for a finished chunk of the new one.
"""

import argparse
import hashlib
import json
import logging
import os
import re
import subprocess
from datetime import datetime, timezone
from typing import Any, Callable, Dict, List, NamedTuple, Optional, Sequence, Set, Tuple

import hail as hl
import hailtop.batch as hb
import hailtop.fs as hfs
from gnomad.utils.file_utils import file_exists

from gnomad_qc.v5.resources.constants import BATCH_REGIONS, BATCH_TMP_BUCKET

logger = logging.getLogger("v5_batch_fanout")

BATCH_REMOTE_TMPDIR = f"gs://{BATCH_TMP_BUCKET}"
# Built from info_ht.Dockerfile. The relays run its Hail, 0.2.140.
DEFAULT_BATCH_IMAGE = (
    "us-central1-docker.pkg.dev/broad-mpg-gnomad/images/"
    "gnomad-qc-deps:20261117-hail0.2.140-aiohttp3.13.2-py312"
)


class RelayJobSpec(NamedTuple):
    """One relay job for :func:`submit_relay_batch`."""

    name: str
    cpu: float
    memory: str
    storage: str
    attempts: int
    command: str


# ---------------------------------------------------------------------------
# Relay containers
# ---------------------------------------------------------------------------


def resolve_commit() -> str:
    """
    Return the gnomad_qc commit the relay containers should check out.

    The ``GNOMAD_QC_COMMIT`` environment variable takes precedence so an orchestrator
    that itself runs inside a Batch job, where the checkout is a tarball with no
    ``.git`` directory, can still pin the relays.

    :return: Full commit hash.
    """
    return os.getenv("GNOMAD_QC_COMMIT") or (
        subprocess.check_output(["git", "rev-parse", "HEAD"]).decode().strip()
    )


def resolve_methods_commit(ref: str) -> str:
    """
    Return the gnomad_methods commit ``ref`` points to now.

    Relays download gnomad_methods when they start, so a branch name would let one
    run mix commits if the branch moved.

    :param ref: Branch, tag or full commit hash.
    :return: Full commit hash.
    """
    if re.fullmatch(r"[0-9a-f]{40}", ref):
        return ref
    # Exact names: a bare name also matches every ref that ends in "/<name>". The
    # "^{}" entry is the commit behind an annotated tag.
    names = [f"refs/heads/{ref}", f"refs/tags/{ref}^{{}}", f"refs/tags/{ref}"]
    out = subprocess.check_output(
        [
            "git",
            "ls-remote",
            "https://github.com/broadinstitute/gnomad_methods.git",
            *names,
        ]
    )
    found = dict(reversed(line.split()) for line in out.decode().splitlines())
    for name in names:
        if name in found:
            return found[name]
    raise ValueError(
        f"gnomad_methods has no branch or tag named {ref}; pass a branch, a tag or"
        " a full 40-character commit hash."
    )


def build_setup_command(
    commit: str,
    gcp_billing_project: str = "broad-mpg-gnomad",
    methods_branch: str = "main",
    hail_version: Optional[str] = None,
) -> str:
    """
    Return the shell prefix every relay runs before the script.

    Both repos change faster than the image, so the relay downloads them at the
    pinned commit and branch when it starts. The Hail config file sets the Batch
    billing project and scratch directory for the nested QoB driver, and together
    with the ``quota_project_id`` patch gives Hail's GCS client a requester-pays
    project, which a bare container has no gcloud config to supply.

    :param commit: gnomad_qc commit to check out.
    :param gcp_billing_project: Requester-pays project.
    :param methods_branch: gnomad_methods branch or commit to check out.
    :param hail_version: If set, reinstall this Hail version in the container;
        otherwise the image's Hail is used. The relay's Python Hail sets the QoB
        JAR, so this pins everything. WARNING: the pin is also a floor for every
        HT the pipeline reads. Hail's table format is not backward compatible,
        so lowering the pin without rewriting the input HTs breaks the fan-out.
    :return: Shell command string ending in a newline.
    """
    qc_tarball = f"https://github.com/broadinstitute/gnomad_qc/archive/{commit}.tar.gz"
    methods_tarball = (
        "https://github.com/broadinstitute/gnomad_methods/archive/"
        f"{methods_branch}.tar.gz"
    )
    methods_dir_suffix = methods_branch.replace("/", "-")
    config_body = (
        "[batch]\n"
        "billing_project = gnomad-production\n"
        f"remote_tmpdir = {BATCH_REMOTE_TMPDIR}\n"
        "[gcs_requester_pays]\n"
        f"project = {gcp_billing_project}\n"
    )
    pin = (
        "/opt/venv/bin/pip install --quiet --upgrade --force-reinstall --no-deps"
        f" hail=={hail_version}\n"
        if hail_version
        else ""
    )
    return (
        "set -euxo pipefail\n"
        "mkdir -p ~/.config/hail\n"
        "cat > ~/.config/hail/config.ini <<'HAILCFG'\n"
        f"{config_body}"
        "HAILCFG\n"
        # TODO: drop this GSA-key patch once Hail propagates
        # gcs_requester_pays_configuration to the QoB driver pod.
        f"python3 -c \"import json, os; p='/gsa-key/key.json';"
        f" d=json.load(open(p)); d['quota_project_id']='{gcp_billing_project}';"
        f" json.dump(d, open(p+'.new','w')); os.replace(p+'.new', p)\"\n"
        f"{pin}"
        f"curl -sSL {methods_tarball} | tar xz -C /tmp\n"
        f"mv /tmp/gnomad_methods-{methods_dir_suffix} /tmp/gnomad_methods\n"
        f"curl -sSL {qc_tarball} | tar xz -C /tmp\n"
        f"mv /tmp/gnomad_qc-{commit} /tmp/gnomad_qc\n"
        "export PYTHONPATH=/tmp/gnomad_qc:/tmp/gnomad_methods:${PYTHONPATH:-}\n"
    )


def relay_context(
    commit: str,
    methods_branch: str,
    batch_billing_project: str,
    batch_remote_tmpdir: Optional[str],
    script_name: str,
    gcp_billing_project: str = "broad-mpg-gnomad",
    hail_version: Optional[str] = None,
) -> Tuple[str, Dict[str, str], str]:
    """
    Return what every relay submission needs: setup command, backend kwargs, script.

    Bundles the three values from one caller-supplied commit so every relay an
    orchestrator submits checks out the same code. The fan-out and the merge are
    separate orchestrator runs and each resolves its own commit.

    :param commit: gnomad_qc commit the relays check out.
    :param methods_branch: gnomad_methods branch or commit the relays check out.
    :param batch_billing_project: Hail Batch billing project for the relay jobs.
    :param batch_remote_tmpdir: ``hb.ServiceBackend`` scratch, or None for Hail's
        configured one.
    :param script_name: Script file name under ``gnomad_qc/v5/annotations``.
    :param gcp_billing_project: Requester-pays project for the relays.
    :param hail_version: Optional Hail pin for :func:`build_setup_command`.
    :return: ``(setup_cmd, backend_kwargs, script_command)``.
    """
    setup_cmd = build_setup_command(
        commit, gcp_billing_project, methods_branch, hail_version
    )
    backend_kwargs = {"billing_project": batch_billing_project}
    if batch_remote_tmpdir:
        backend_kwargs["remote_tmpdir"] = batch_remote_tmpdir
    script = f"python3 /tmp/gnomad_qc/gnomad_qc/v5/annotations/{script_name}"
    return setup_cmd, backend_kwargs, script


def qob_sizing_flags(args: argparse.Namespace) -> List[str]:
    """
    Return the QoB driver and worker sizing flags for a relay command.

    The orchestrator takes the sizes as ``--chunk-driver-cores`` and its three
    siblings and hands them to each relay as the plain ``--driver-cores`` and
    siblings, which the relay's own Hail init reads. Merge relays reuse the chunk
    sizing.

    :param args: Parsed CLI args with ``chunk_driver_cores``, ``chunk_driver_memory``,
        ``chunk_worker_cores`` and ``chunk_worker_memory``.
    :return: One ``--flag value`` string per size that is set.
    """
    flags = []
    for attr, flag in (
        ("chunk_driver_cores", "--driver-cores"),
        ("chunk_driver_memory", "--driver-memory"),
        ("chunk_worker_cores", "--worker-cores"),
        ("chunk_worker_memory", "--worker-memory"),
    ):
        value = getattr(args, attr, None)
        if value is not None and value != "":
            flags.append(f"{flag} {value}")
    return flags


def jobs_that_never_started(batch: Any) -> Set[str]:
    """
    Return the names of jobs that errored before their container started.

    Only these are safe to resubmit: nothing ran, so no memory was used and no QoB
    batch was launched. The worker must have reported the image pull and no run. A
    job with no status, as when its machine died (one way running out of memory
    shows up), is never included.

    :param batch: Finished ``hailtop.batch_client`` Batch.
    :return: Job names.
    """
    names = set()
    for job in batch.jobs():
        if job["state"] != "Error":
            continue
        status = batch.get_job(job["job_id"]).status().get("status") or {}
        main = (status.get("container_statuses") or {}).get("main") or {}
        timing = main.get("timing") or {}
        if "pulling" in timing and "running" not in timing:
            names.add(job["name"])
    return names


def submit_relay_batch(
    batch_image: str,
    backend_kwargs: Dict[str, str],
    batch_name: str,
    job_specs: Sequence[RelayJobSpec],
    log_label: str,
    *,
    dry_run: bool,
    resubmit_unstarted: bool = True,
) -> Optional[int]:
    """
    Submit one Hail Batch of relay jobs and wait for it.

    Relays are non-spot because a preempted relay leaves the QoB batch it was
    waiting on running with nobody to collect it. For the same reason callers
    normally ask for one attempt: a Batch retry cannot cancel that orphaned batch
    and would run alongside it. Jobs that errored before their container started
    (see :func:`jobs_that_never_started`) cannot have left one, so they are
    resubmitted once.

    :param batch_image: Docker image for the relay containers.
    :param backend_kwargs: kwargs for ``hb.ServiceBackend``.
    :param batch_name: Hail Batch name.
    :param job_specs: Jobs to submit; nothing is submitted when empty.
    :param log_label: Noun for log messages ("chunk", "merge").
    :param dry_run: Validate the batch without running it.
    :param resubmit_unstarted: Resubmit jobs that never started. Default is True.
    :return: Batch id, or None when nothing ran.
    """
    if not job_specs:
        logger.info(
            "No pending %s jobs for %s; nothing submitted.", log_label, batch_name
        )
        return None
    backend = hb.ServiceBackend(**backend_kwargs)
    try:
        batch = hb.Batch(name=batch_name, backend=backend)
        for spec in job_specs:
            j = batch.new_job(name=spec.name)
            j.image(batch_image)
            j.cpu(spec.cpu)
            j.memory(spec.memory)
            j.storage(spec.storage)
            j.regions(BATCH_REGIONS)
            j.spot(False)
            j.n_max_attempts(spec.attempts)
            j.command(spec.command)
        logger.info(
            "Submitting Hail Batch '%s': %d %s jobs (dry_run=%s)",
            batch_name,
            len(job_specs),
            log_label,
            dry_run,
        )
        submitted = batch.run(dry_run=dry_run)
        unstarted = (
            jobs_that_never_started(submitted)
            if submitted is not None and resubmit_unstarted
            else set()
        )
    finally:
        backend.close()
    if unstarted:
        logger.warning(
            "%d %s job(s) of '%s' errored before their container started;"
            " resubmitting once: %s",
            len(unstarted),
            log_label,
            batch_name,
            sorted(unstarted),
        )
        submit_relay_batch(
            batch_image,
            backend_kwargs,
            f"{batch_name}_resubmit",
            [spec for spec in job_specs if spec.name in unstarted],
            log_label,
            dry_run=False,
            resubmit_unstarted=False,
        )
    return getattr(submitted, "id", None)


# ---------------------------------------------------------------------------
# Chunk layout and intervals
# ---------------------------------------------------------------------------


def chunk_intervals_hash(data: Dict[str, Any]) -> str:
    """
    Return a 16-hex-char content hash of a chunk layout.

    Every regeneration of the layout moves the cut points, and keying outputs by
    this hash keeps each layout's chunks apart. An embedded ``intervals_hash`` key
    is dropped before hashing, so a JSON that carries its own hash re-hashes to the
    same value.

    :param data: Parsed chunk-intervals JSON.
    :return: First 16 hex chars of the SHA-256 of its canonical serialization.
    """
    payload = {k: v for k, v in data.items() if k != "intervals_hash"}
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode()).hexdigest()[:16]


def test_region_hash(test_region: Sequence[str]) -> str:
    """
    Return the layout hash of a ``--test-region`` run, which has no layout JSON.

    Hashing the region strings keeps two region tests under the same output path
    from seeing each other's chunk as already present. The sub-interval count is
    deliberately left out: the merge and validate steps do not pass it, and it does
    not change the chunk's contents.

    :param test_region: Region strings as passed on the command line.
    :return: ``test_region_`` plus a 16-hex-char hash.
    """
    return f"test_region_{chunk_intervals_hash({'test_region': list(test_region)})}"


def interval_to_list(iv: hl.utils.Interval) -> list:
    """
    Serialize a locus interval for the chunk-intervals JSON.

    :param iv: Locus interval.
    :return: ``[start_contig, start_pos, end_contig, end_pos, includes_start,
        includes_end]``.
    """
    return [
        iv.start.contig,
        iv.start.position,
        iv.end.contig,
        iv.end.position,
        iv.includes_start,
        iv.includes_end,
    ]


def interval_from_list(t: Sequence, reference_genome: str) -> hl.utils.Interval:
    """
    Rebuild a locus interval from its chunk-intervals JSON form.

    :param t: Output of :func:`interval_to_list`.
    :param reference_genome: Reference genome name.
    :return: Locus interval.
    """
    sc, sp, ec, ep, incs, ince = t
    return hl.Interval(
        hl.Locus(sc, sp, reference_genome=reference_genome),
        hl.Locus(ec, ep, reference_genome=reference_genome),
        includes_start=incs,
        includes_end=ince,
    )


def parse_region_interval(
    interval_s: str, reference_genome: str = "GRCh38"
) -> hl.utils.Interval:
    """
    Parse ``contig:start-end`` into a half-open locus interval.

    Half-open so adjacent regions never share a locus.

    :param interval_s: Interval string; commas in positions are allowed.
    :param reference_genome: Reference genome name.
    :return: ``[start, end)`` locus interval.
    """
    contig, span = interval_s.split(":")
    start_pos, end_pos = (int(p.replace(",", "")) for p in span.split("-"))
    return hl.Interval(
        hl.Locus(contig, start_pos, reference_genome=reference_genome),
        hl.Locus(contig, end_pos, reference_genome=reference_genome),
        includes_start=True,
        includes_end=False,
    )


def split_intervals(
    intervals: Sequence[hl.utils.Interval], n: int
) -> List[hl.utils.Interval]:
    """
    Tile each interval into ``n`` equal position slices.

    ``read_vds`` makes one partition per interval it is given, so a region read as
    one interval lands in one partition and its whole aggregation runs on one core.
    The slices tile the input exactly, so no locus is dropped or counted twice: the
    first slice keeps the input's start bound, the last keeps its end bound, and the
    cuts between are half-open. An interval of at most ``n`` positions is kept whole.

    The slices are plain position cuts. A reference block that starts before a slice
    and extends into it belongs to the earlier slice, so a consumer that reads
    reference data through them must widen each slice's leading edge first (see
    ``_expand_leading_edges`` in compute_coverage.py). Variant rows have no such
    overlap.

    :param intervals: Locus intervals.
    :param n: Slices per interval; ``<= 1`` returns the input unchanged.
    :return: The slices, in order.
    """
    if n <= 1:
        return list(intervals)
    out: List[hl.utils.Interval] = []
    for iv in intervals:
        contig, rg = iv.start.contig, iv.start.reference_genome
        start, end = iv.start.position, iv.end.position
        if end - start <= n:
            out.append(iv)
            continue
        step = (end - start) // n
        bounds = [start + i * step for i in range(n)] + [end]
        out.extend(
            hl.Interval(
                hl.Locus(contig, bounds[i], reference_genome=rg),
                hl.Locus(contig, bounds[i + 1], reference_genome=rg),
                includes_start=iv.includes_start if i == 0 else True,
                includes_end=iv.includes_end if i == n - 1 else False,
            )
            for i in range(n)
        )
    return out


def spans_sex_chromosome(
    intervals: Optional[Sequence[hl.utils.Interval]], chrom: Optional[str] = None
) -> bool:
    """
    Return whether a read scope can include chrX or chrY.

    The sex-ploidy adjustment changes nothing on autosomes, so a scope that cannot
    touch chrX or chrY may skip it. A read with no scope counts as spanning.

    :param intervals: Read intervals, or None. When given, they decide the answer
        and ``chrom`` is ignored.
    :param chrom: Single contig, or None. Used only when ``intervals`` is empty;
        this path assumes GRCh38 contig names.
    :return: True unless the scope is known to exclude both sex contigs.
    """
    if intervals:
        rg = intervals[0].start.reference_genome
        sex = set(rg.x_contigs) | set(rg.y_contigs)
        order = {c: k for k, c in enumerate(rg.contigs)}
        # An interval may span several contigs (partition bounds are not
        # contig-aligned), so take every contig from its start to its end.
        contigs: Set[str] = set()
        for iv in intervals:
            contigs.update(
                rg.contigs[order[iv.start.contig] : order[iv.end.contig] + 1]
            )
        return bool(contigs & sex)
    if chrom:
        rg = hl.get_reference("GRCh38")
        return chrom in set(rg.x_contigs) | set(rg.y_contigs)
    return True


def select_chunks_for_contig(
    chunk_contigs: Sequence[Optional[str]], chrom: Optional[str]
) -> List[int]:
    """
    Return the chunk indices on ``chrom``, or every index when ``chrom`` is None.

    :param chunk_contigs: Contig of each chunk, by index.
    :param chrom: Contig to keep, or None.
    :return: Eligible chunk indices.
    """
    if not chrom:
        return list(range(len(chunk_contigs)))
    eligible = [i for i, c in enumerate(chunk_contigs) if c == chrom]
    if not eligible:
        raise ValueError(
            f"No chunks on --chrom {chrom}; the layout covers"
            f" {sorted(c for c in set(chunk_contigs) if c)}."
        )
    return eligible


def load_chunk_layout(path: str) -> Dict[str, Any]:
    """
    Read a chunk layout JSON driver-side, with no QoB job.

    :param path: Layout path, see :func:`chunk_intervals_path`.
    :return: Parsed layout. ``chunks`` holds ``{"contig", "intervals"}`` per chunk
        index, with intervals in :func:`interval_to_list` form, and
        ``reference_genome`` names their reference genome; the writer may store
        more keys beside them.
    """
    if not file_exists(path):
        raise FileNotFoundError(
            f"Chunk layout not found at {path}; run compute_coverage.py"
            " --write-chunk-intervals first."
        )
    with hfs.open(path) as f:
        return json.load(f)


def fold_chunk_layout(data: Dict[str, Any], n_chunks: Optional[int]) -> Dict[str, Any]:
    """
    Fold consecutive chunks of a layout into about ``n_chunks`` larger chunks.

    A consumer whose work per chunk is small pays mostly the fixed relay and QoB
    driver cost of each job, so fewer, larger jobs are cheaper. A folded chunk reads
    the union of its parts and never crosses a contig, so per-locus results are
    unchanged. The folded layout hashes differently, so its chunks live in their own
    directory.

    :param data: Parsed chunk layout.
    :param n_chunks: Target chunk count. None, or at least the current count, returns
        the layout unchanged.
    :return: Layout with the folded ``chunks``. The other keys are kept as written
        and describe the layout before folding.
    """
    n_input = len(data["chunks"])
    if n_chunks is None or n_chunks >= n_input:
        return data
    if n_chunks < 1:
        raise ValueError(f"n_chunks must be >= 1, got {n_chunks}")
    per_job = -(-n_input // n_chunks)
    grouped: List[Dict[str, Any]] = []
    for c in data["chunks"]:
        if (
            grouped
            and grouped[-1]["contig"] == c["contig"]
            and grouped[-1]["_n"] < per_job
        ):
            grouped[-1]["intervals"].extend(c["intervals"])
            grouped[-1]["_n"] += 1
        else:
            grouped.append(
                {"contig": c["contig"], "intervals": list(c["intervals"]), "_n": 1}
            )
    for g in grouped:
        del g["_n"]
    return {**data, "chunks": grouped}


def chunk_read_intervals(data: Dict[str, Any], idx: int) -> List[hl.utils.Interval]:
    """
    Return one chunk's read intervals from a layout.

    :param data: Parsed chunk layout.
    :param idx: Chunk index, as the orchestrator dispatched it. An index outside the
        layout means the fan-out and the layout are out of sync.
    :return: Locus intervals of chunk ``idx``.
    """
    chunks = data["chunks"]
    if not 0 <= idx < len(chunks):
        raise ValueError(
            f"chunk index {idx} is out of range for a layout of {len(chunks)} chunks;"
            " the fan-out and the layout are out of sync."
        )
    rg = data["reference_genome"]
    return [interval_from_list(t, rg) for t in chunks[idx]["intervals"]]


# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------


def apply_path_suffix(path: str, suffix: Optional[str]) -> str:
    """
    Insert ``_<suffix>`` before the ``.ht`` extension; unchanged when ``suffix`` is empty.

    :param path: HT path ending in ``.ht``.
    :param suffix: Suffix without the leading underscore.
    :return: Suffixed path.
    """
    if not suffix:
        return path
    return path.rstrip("/").removesuffix(".ht") + f"_{suffix}.ht"


def combine_suffix(*parts: Optional[str]) -> Optional[str]:
    """
    Join the non-empty parts with underscores, so each scope writes its own path.

    :param parts: Suffix fragments; empty ones are skipped.
    :return: Joined suffix, or None when every part is empty.
    """
    kept = [p for p in parts if p]
    return "_".join(kept) if kept else None


def _base(ht_path: str) -> str:
    return ht_path.rstrip("/").removesuffix(".ht")


def chunk_intervals_path(ht_path: str) -> str:
    """
    Return the chunk layout JSON path beside the final HT.

    Coverage writes it once with ``--write-chunk-intervals``; every orchestrator and
    worker of either script reads it from here.

    :param ht_path: Final HT path the layout was built for, without a suffix.
    :return: ``<ht>_chunk_intervals.json``.
    """
    return f"{_base(ht_path)}_chunk_intervals.json"


def chunk_path(ht_path: str, idx: int, intervals_hash: str) -> str:
    """
    Return the per-chunk HT path beside the final HT.

    :param ht_path: Final HT path the chunks will be merged into.
    :param idx: Chunk index.
    :param intervals_hash: Layout hash namespacing the chunk directory.
    :return: ``<ht>_chunks/<hash>/<idx:08d>.chunk.ht``.
    """
    return f"{_base(ht_path)}_chunks/{intervals_hash}/{idx:08d}.chunk.ht"


def group_path(
    ht_path: str, level: int, group_idx: int, tree_tag: str, intervals_hash: str
) -> str:
    """
    Return a merge-tree intermediate HT path.

    Level, tree shape and layout hash are all in the directory so a rerun with a
    different tree or layout writes fresh instead of reusing stale groups.

    :param ht_path: Final HT path.
    :param level: Merge-tree level, 1-indexed.
    :param group_idx: Group index within the level.
    :param tree_tag: Tree-shape tag the caller builds from its own tree parameters,
        e.g. coverage passes ``pp3_gs500`` (partitions per chunk, group size).
        Two consumers may use different tags; each must keep its own tag stable
        or its finished groups stop being found.
    :param intervals_hash: Layout hash.
    :return: ``<ht>_merge_groups_<tag>/<hash>/L<level>_<group>.ht``.
    """
    return (
        f"{_base(ht_path)}_merge_groups_{tree_tag}/{intervals_hash}/"
        f"L{level:02d}_{group_idx:08d}.ht"
    )


def failed_chunks_path(ht_path: str, intervals_hash: str) -> str:
    """
    Return the failed-chunk manifest path for one layout.

    :param ht_path: Final HT path.
    :param intervals_hash: Layout hash.
    :return: ``<ht>_chunks/<hash>/_failed_chunks.json``.
    """
    return f"{_base(ht_path)}_chunks/{intervals_hash}/_failed_chunks.json"


def list_present_chunk_indices(ht_path: str, intervals_hash: str) -> Set[int]:
    """
    Return the chunk indices that have a ``_SUCCESS`` marker.

    One listing is cheaper than one GCS stat per chunk, and looking for ``_SUCCESS``
    rather than the chunk directory means a half-written chunk is rerun. A missing
    directory lists as empty.

    :param ht_path: Final HT path.
    :param intervals_hash: Layout hash.
    :return: Completed chunk indices.
    """
    present: Set[int] = set()
    for entry in hfs.ls(f"{_base(ht_path)}_chunks/{intervals_hash}/*/_SUCCESS"):
        m = re.search(r"/(\d+)\.chunk\.ht/_SUCCESS$", entry.path)
        if m:
            present.add(int(m.group(1)))
    return present


def new_run_id() -> str:
    """
    Return a UTC timestamp id for one orchestrator run.

    :return: ``run-YYYYmmddTHHMMSSZ``.
    """
    return "run-" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def write_failed_chunks_manifest(
    ht_path: str,
    intervals_hash: str,
    failed: Sequence[int],
    n_dispatched: int,
    run_id: str,
    commit: str,
    app_name: Optional[str],
    waves: Sequence[Dict[str, Any]],
) -> str:
    """
    Record which dispatched chunks did not land.

    A rerun of the fan-out resumes from the missing chunks on its own. The manifest
    is a durable record of what ran and what failed, which the logs are not, so it
    is written even when every chunk landed (``n_failed`` 0 with the run id and
    batch ids). Successive runs on one layout overwrite the same file.

    :param ht_path: Final HT path.
    :param intervals_hash: Layout hash.
    :param failed: Dispatched chunk indices with no ``_SUCCESS``.
    :param n_dispatched: Chunks dispatched by this run.
    :param run_id: This orchestrator run's id.
    :param commit: gnomad_qc commit the relays ran.
    :param app_name: ``--app-name`` the relays used.
    :param waves: Per-wave records: wave number, batch id, chunks dispatched and
        chunks that failed.
    :return: Manifest path.
    """
    path = failed_chunks_path(ht_path, intervals_hash)
    payload = {
        "run_id": run_id,
        "written_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "commit": commit,
        "app_name": app_name,
        "intervals_hash": intervals_hash,
        "n_dispatched": n_dispatched,
        "n_failed": len(failed),
        "failed_chunk_indices": sorted(failed),
        "waves": list(waves),
    }
    with hfs.open(path, "w") as f:
        f.write(json.dumps(payload, indent=2) + "\n")
    return path


def check_resume_commits(
    ht_path: str, intervals_hash: str, commits: Dict[str, str], overwrite: bool
) -> None:
    """
    Stop a resumed fan-out whose code commits differ from the finished chunks'.

    A merge that compares code commits refuses chunks from two runs, so this fails
    before more chunks are paid for. The commits are kept beside the chunks.

    :param ht_path: Final HT path.
    :param intervals_hash: Layout hash.
    :param commits: Repository name to the commit this run's relays check out.
    :param overwrite: Whether this run rebuilds every chunk.
    :return: None.
    """
    path = f"{_base(ht_path)}_chunks/{intervals_hash}/_code_commits.json"
    resuming = not overwrite and list_present_chunk_indices(ht_path, intervals_hash)
    if resuming and hfs.exists(path):
        with hfs.open(path) as f:
            previous = json.load(f)
        if previous != commits:
            raise SystemExit(
                f"The finished chunks ran {previous} but this run would use"
                f" {commits}, and the merge refuses chunks from different commits."
                " Rerun on the earlier commits (check out that gnomad_qc commit and"
                " pass that gnomad_methods commit to --methods-branch), or pass"
                " --overwrite to rebuild every chunk."
            )
    with hfs.open(path, "w") as f:
        f.write(json.dumps(commits, indent=2) + "\n")


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------


def dispatch_in_waves(
    pending: Sequence[int],
    wave_size: int,
    submit_wave: Callable[[List[int], Optional[str]], Optional[int]],
    present_indices: Callable[[], Set[int]],
    *,
    dry_run: bool,
    on_wave_complete: Optional[
        Callable[[List[int], List[Dict[str, Any]]], None]
    ] = None,
    retry_passes: int = 0,
) -> Tuple[List[int], List[Dict[str, Any]]]:
    """
    Submit pending chunks in sequential waves and report the ones that did not land.

    Waves run one at a time. They cap how many relays, and so how many nested QoB
    drivers, run at once, and Hail Batch's process-global progress display crashes
    on concurrent ``batch.run()`` calls, so waves must not be submitted in parallel.
    The binding capacity is the shared Hail Batch service's worker pool, not the
    billing project's own GCP quota. A batch run does not raise when a job fails, so
    the chunk directory is listed again after each wave to find the chunks that did
    not land.

    After the last wave, the chunks still missing are re-dispatched up to
    ``retry_passes`` times. This is safe where Batch-level attempts are not: by the
    time a pass runs, every relay from the previous dispatch has exited, so a
    re-dispatch cannot race a live relay's inner QoB batch.

    :param pending: Chunk indices to dispatch.
    :param wave_size: Chunks per wave; ``<= 0`` means one wave.
    :param submit_wave: Submits one wave and returns its batch id. It must honor
        the dry run itself (pass ``dry_run`` on to :func:`submit_relay_batch`);
        this function only stops after the first wave. Retry passes get the
        labels ``retry1``, ``retry2``, ...
    :param present_indices: Lists the chunk indices with ``_SUCCESS``.
    :param dry_run: Stop after the first wave without checking its outputs.
    :param on_wave_complete: Called after each wave and each retry pass with the
        failed indices and wave records so far, e.g. to rewrite the failed-chunk
        manifest so it survives an orchestrator death. Not called on a dry run.
        The lists are this function's live accumulators: read them, do not keep
        or change them.
    :param retry_passes: Re-dispatch passes for missing chunks after the waves.
    :return: ``(failed indices, wave records)``; the failed list is what is still
        missing after the last retry pass. Both are empty when nothing was pending
        and on a dry run, so a caller must check ``dry_run`` before treating an
        empty failed list as "every chunk landed".
    """
    if not pending:
        return [], []
    if wave_size <= 0 or wave_size >= len(pending):
        waves = [list(pending)]
    else:
        waves = [
            list(pending[i : i + wave_size]) for i in range(0, len(pending), wave_size)
        ]
    n_waves = len(waves)
    logger.info(
        "Dispatching %d pending chunks in %d sequential wave(s).", len(pending), n_waves
    )
    failed: List[int] = []
    records: List[Dict[str, Any]] = []
    for wi, wave in enumerate(waves, start=1):
        label = f"w{wi:03d}of{n_waves:03d}" if n_waves > 1 else None
        logger.info(
            "Wave %d/%d: submitting %d chunks (indices %d..%d).",
            wi,
            n_waves,
            len(wave),
            wave[0],
            wave[-1],
        )
        batch_id = submit_wave(wave, label)
        if dry_run:
            logger.info("Dry run: stopping after wave 1 of %d.", n_waves)
            return [], []
        present = present_indices()
        wave_failed = [i for i in wave if i not in present]
        failed.extend(wave_failed)
        records.append(
            {
                "wave": wi,
                "batch_id": batch_id,
                "n_dispatched": len(wave),
                "failed_chunk_indices": wave_failed,
            }
        )
        if wave_failed:
            logger.warning(
                "Wave %d/%d complete but %d/%d chunk(s) MISSING after run: %s%s",
                wi,
                n_waves,
                len(wave_failed),
                len(wave),
                wave_failed[:25],
                " ..." if len(wave_failed) > 25 else "",
            )
        else:
            logger.info(
                "Wave %d/%d complete; all %d chunks present.", wi, n_waves, len(wave)
            )
        if on_wave_complete is not None:
            on_wave_complete(failed, records)

    for pass_no in range(1, max(retry_passes, 0) + 1):
        if not failed:
            break
        retry = sorted(set(failed))
        logger.info(
            "Retry pass %d/%d: re-dispatching %d missing chunk(s): %s%s",
            pass_no,
            retry_passes,
            len(retry),
            retry[:25],
            " ..." if len(retry) > 25 else "",
        )
        batch_id = submit_wave(retry, f"retry{pass_no}")
        present = present_indices()
        still_missing = [i for i in retry if i not in present]
        failed[:] = still_missing
        records.append(
            {
                "wave": f"retry{pass_no}",
                "batch_id": batch_id,
                "n_dispatched": len(retry),
                "failed_chunk_indices": still_missing,
            }
        )
        if still_missing:
            logger.warning(
                "Retry pass %d/%d complete; %d chunk(s) STILL missing: %s%s",
                pass_no,
                retry_passes,
                len(still_missing),
                still_missing[:25],
                " ..." if len(still_missing) > 25 else "",
            )
        else:
            logger.info(
                "Retry pass %d/%d complete; all chunks present.", pass_no, retry_passes
            )
        if on_wave_complete is not None:
            on_wave_complete(failed, records)
    return failed, records


def run_chunk_fanout(
    ht_path: str,
    intervals_hash: str,
    eligible: Sequence[int],
    make_job: Callable[[int], RelayJobSpec],
    submit: Callable[[str, List[RelayJobSpec], str], Optional[int]],
    batch_base: str,
    wave_size: int,
    commit: str,
    app_name: Optional[str],
    *,
    overwrite: bool,
    dry_run: bool,
    retry_passes: int = 0,
) -> List[int]:
    """
    Dispatch the chunks of one layout that have no ``_SUCCESS`` yet and record misses.

    This is the orchestrator shape the scripts share: list the finished chunks,
    dispatch the rest in waves with :func:`dispatch_in_waves`, rewrite the
    failed-chunk manifest after every wave so it survives an orchestrator death, and
    log the outcome. The caller supplies only the per-chunk job and the submission.

    :param ht_path: Final HT path the chunks are namespaced under.
    :param intervals_hash: Layout hash.
    :param eligible: Chunk indices in scope, after any ``--chrom`` filter.
    :param make_job: ``idx -> RelayJobSpec`` for one chunk.
    :param submit: ``(batch_name, job_specs, log_label) -> batch id``. It must honor
        the dry run itself, by passing ``dry_run`` on to :func:`submit_relay_batch`.
    :param batch_base: Batch name; a wave label is appended with an underscore.
    :param wave_size: Chunks per wave; ``<= 0`` means one wave.
    :param commit: gnomad_qc commit the relays run, recorded in the manifest.
    :param app_name: ``--app-name`` the relays use, recorded in the manifest.
    :param overwrite: Dispatch every eligible chunk, finished or not.
    :param dry_run: Validate the first wave without running it. Nothing is listed
        or written afterwards.
    :param retry_passes: Re-dispatch passes for missing chunks after the waves.
    :return: Chunk indices still missing at the end. Empty when every chunk landed,
        when nothing was pending, and on a dry run.
    """
    present = (
        set() if overwrite else list_present_chunk_indices(ht_path, intervals_hash)
    )
    pending = [i for i in eligible if i not in present]
    logger.info(
        "Fan-out: %d eligible chunk(s), %d pending, %d already complete.",
        len(eligible),
        len(pending),
        len(eligible) - len(pending),
    )
    if not pending:
        return []
    run_id = new_run_id()
    logger.info("Fan-out run id: %s (stamped into the failed-chunk manifest).", run_id)

    def submit_wave(wave: List[int], label: Optional[str]) -> Optional[int]:
        return submit(
            combine_suffix(batch_base, label), [make_job(i) for i in wave], "chunk"
        )

    def write_manifest(failed: List[int], records: List[Dict[str, Any]]) -> None:
        # Retry passes re-dispatch chunks the numbered waves already counted, so
        # count chunks from the numbered waves only.
        n_sent = sum(r["n_dispatched"] for r in records if isinstance(r["wave"], int))
        write_failed_chunks_manifest(
            ht_path, intervals_hash, failed, n_sent, run_id, commit, app_name, records
        )

    failed, records = dispatch_in_waves(
        pending,
        wave_size,
        submit_wave=submit_wave,
        present_indices=lambda: list_present_chunk_indices(ht_path, intervals_hash),
        dry_run=dry_run,
        on_wave_complete=write_manifest,
        retry_passes=retry_passes,
    )
    if dry_run:
        return []
    if failed:
        logger.warning(
            "Fan-out finished with %d of %d dispatched chunk(s) missing after %d relay"
            " job(s) in total; see %s (run_id=%s). Rerun the fan-out to retry them.",
            len(failed),
            len(pending),
            sum(r["n_dispatched"] for r in records),
            failed_chunks_path(ht_path, intervals_hash),
            run_id,
        )
    else:
        logger.info(
            "Fan-out finished: all %d dispatched chunk(s) present.", len(pending)
        )
    return failed


def orchestrate_tree_merge(
    inputs: Sequence[str],
    final_output_path: str,
    group_path_fn: Callable[[int, int], str],
    merge_group_size: int,
    overwrite: bool,
    final_coalesce_to: Optional[int],
    batch_prefix: str,
    job_prefix: str,
    setup_cmd: str,
    script: str,
    common_flags: str,
    merge_cpu: float,
    merge_memory: str,
    merge_storage: str,
    final_merge_storage: str,
    submit: Callable[[str, List[RelayJobSpec], str], Optional[int]],
    attempts: int = 1,
) -> None:
    """
    Union ``inputs`` into ``final_output_path`` with a tree of relay merge jobs.

    With thousands of chunks, one job that unions everything would need a huge
    input list and too much memory, so the merge is a tree. Each level groups its
    inputs ``merge_group_size`` at a time and submits one ``--run-merge`` job per
    group; a group whose HT already exists is skipped unless ``overwrite`` is set.
    The last level is a single job that writes the final HT, and it always runs and
    overwrites, so a caller that wants to keep an existing final HT checks for it
    before calling.

    :param inputs: Chunk HT paths, in order.
    :param final_output_path: Final HT path.
    :param group_path_fn: ``(level, group_idx) -> intermediate HT path``.
    :param merge_group_size: Inputs per merge job.
    :param overwrite: Recompute intermediate groups that already exist.
    :param final_coalesce_to: ``--merge-coalesce-to`` for the final job, or None.
    :param batch_prefix: Batch name prefix; level and ``final`` are appended.
    :param job_prefix: Job name prefix.
    :param setup_cmd: Relay shell prefix from :func:`build_setup_command`.
    :param script: Script command inside the relay container.
    :param common_flags: Flags appended to every ``--run-merge`` command.
    :param merge_cpu: CPU per merge job.
    :param merge_memory: Memory class per merge job.
    :param merge_storage: Storage per intermediate merge job.
    :param final_merge_storage: Storage for the final merge job.
    :param submit: ``(batch_name, job_specs, log_label) -> batch id``.
    :param attempts: Batch attempts per merge job. Default 1.
    :return: None.
    """
    if not inputs:
        raise ValueError("orchestrate_tree_merge: no inputs to merge.")
    if merge_group_size < 2:
        raise ValueError(
            f"merge_group_size must be at least 2, got {merge_group_size}; a smaller"
            " tree never converges."
        )
    gs = merge_group_size
    shape = [len(inputs)]
    while shape[-1] > gs:
        shape.append((shape[-1] + gs - 1) // gs)
    logger.info(
        "Merge tree (group_size=%d): %s -> 1 final HT (%d intermediate level(s))",
        gs,
        " -> ".join(str(n) for n in shape),
        len(shape) - 1,
    )

    def merge_job(
        name: str, output: str, group_inputs: Sequence[str], coalesce, storage
    ):
        coalesce_flag = (
            f" --merge-coalesce-to {coalesce}" if coalesce is not None else ""
        )
        return RelayJobSpec(
            name=name,
            cpu=merge_cpu,
            memory=merge_memory,
            storage=storage,
            attempts=attempts,
            command=(
                f"{setup_cmd}{script} --run-merge --merge-output {output}{coalesce_flag}"
                f" --merge-inputs {' '.join(group_inputs)} {common_flags}"
            ),
        )

    def check_written(paths: Sequence[str], step_label: str) -> None:
        """
        Raise if any of the outputs a batch should have written is missing.

        :param paths: Output paths to check.
        :param step_label: Name of the merge step, used in the error message.
        """
        missing = [p for p in paths if not file_exists(p)]
        if missing:
            raise FileNotFoundError(
                f"{len(missing)} of {len(paths)} {step_label} output(s) missing"
                f" after the batch (first: {missing[0]}); rerun to retry."
            )

    inputs = list(inputs)
    level = 1
    while len(inputs) > gs:
        groups = [inputs[i : i + gs] for i in range(0, len(inputs), gs)]
        out_paths = [group_path_fn(level, idx) for idx in range(len(groups))]
        pending = [
            idx
            for idx in range(len(groups))
            if overwrite or not file_exists(out_paths[idx])
        ]
        logger.info(
            "Level %d: %d groups, %d pending, %d already complete (%d -> %d inputs)",
            level,
            len(groups),
            len(pending),
            len(groups) - len(pending),
            len(inputs),
            len(groups),
        )
        specs = [
            merge_job(
                f"{job_prefix}_L{level:02d}_{idx:06d}",
                out_paths[idx],
                groups[idx],
                len(groups[idx]),
                merge_storage,
            )
            for idx in pending
        ]
        # A failed batch does not raise, so check the outputs before building on them.
        if submit(f"{batch_prefix}_L{level:02d}", specs, "merge") is not None:
            check_written(out_paths, f"level {level} merge group")
        inputs = out_paths
        level += 1

    logger.info("Final merge: %d inputs -> %s", len(inputs), final_output_path)
    final = merge_job(
        f"{job_prefix}_final",
        final_output_path,
        inputs,
        final_coalesce_to,
        final_merge_storage,
    )
    if submit(f"{batch_prefix}_final", [final], "final-merge") is not None:
        check_written([final_output_path], "final HT")


def union_and_write_hts(
    input_paths: Sequence[str],
    output_path: str,
    coalesce_to: Optional[int] = None,
    same_globals: Optional[Sequence[str]] = None,
) -> None:
    """
    Union HTs that share a schema and globals, and write the result.

    Needs a running Hail context. ``Table.union`` keeps the globals of the first
    input, which loses nothing because every chunk was built from the same inputs
    and carries the same globals.

    :param input_paths: HT paths to union.
    :param output_path: Destination path, overwritten.
    :param coalesce_to: ``naive_coalesce`` target before writing, or None.
    :param same_globals: Global fields that must be equal in every input; the write
        errors if they are not. Default is None.
    :return: None.
    """
    logger.info(
        "Merging %d HTs -> %s (coalesce_to=%s)",
        len(input_paths),
        output_path,
        coalesce_to,
    )
    hts = [hl.read_table(p) for p in input_paths]
    if coalesce_to is not None:
        # Coalesce each input before the union, because coalescing only the result
        # doesn't save the union from setting up every input partition.
        per_input = max(1, coalesce_to // len(hts))
        hts = [ht.naive_coalesce(per_input) for ht in hts]
    merged = hl.Table.union(*hts)
    if same_globals and len(hts) > 1:
        first = merged.globals.select(*same_globals)
        same = hl.all(
            [ht.index_globals().select(*same_globals) == first for ht in hts[1:]]
        )
        merged = merged.annotate_globals(
            **{
                same_globals[0]: (
                    hl.case()
                    .when(same, merged.globals[same_globals[0]])
                    .or_error(f"Inputs differ in globals {list(same_globals)}.")
                )
            }
        )
    if coalesce_to is not None:
        merged = merged.naive_coalesce(coalesce_to)
    merged.write(output_path, overwrite=True)
    logger.info("Wrote merged HT to %s", output_path)

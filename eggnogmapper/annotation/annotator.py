##
## CPCantalapiedra 2019

from os.path import isfile as pisfile
import sys
import time
from collections import defaultdict, Counter

from ..emapperException import EmapperException
from ..common import get_call_info, get_data_path, get_eggnogdb_file, ITYPE_PROTS, ITYPE_CDS
from ..utils import colorify
from ..search.hmmer.hmmer_seqio import iter_fasta_seqs

from .db_sqlite import get_eggnog_db
from .ncbitaxa.ncbiquery import get_ncbi
from .pfam.pfam_modes import run_pfam_mode, PFAM_REALIGN_REALIGN, PFAM_REALIGN_DENOVO

from . import output

ANNOTATIONS_HEADER = output.ANNOTATIONS_HEADER

PFAM_COL = -1 # position of PFAMs annotations in list of annotations

##
class Annotator:
    
    annot = report_orthologs = None

    no_file_comments = cpu = None

    # options for pfam hmmpgmd searches
    num_servers = num_workers = timeout_load_server = cpus_per_worker = port = end_port = None

    annot_score = annot_evalue = None
    target_taxa = target_orthologs = excluded_taxa = None

    pfam_realign = trans_table = temp_dir = None
    md5 = None

    resume = None

    ##
    def __init__(self, args, annot, excel, report_orthologs):
        """Initialise Annotator from parsed CLI args.

        Args:
            args: ``argparse.Namespace`` produced by ``emapper.py``.
            annot: Whether functional annotation is requested.
            excel: Whether Excel output is requested.
            report_orthologs: Whether the orthologs file is requested.
        """
        self.annot = annot
        self.report_orthologs = report_orthologs
        self.excel = excel

        self.no_file_comments = args.no_file_comments
        self.cpu = args.cpu
        self.num_servers = args.num_servers
        self.num_workers = args.num_workers
        self.timeout_load_server = args.timeout_load_server
        self.cpus_per_worker = args.cpus_per_worker
        self.port = args.port
        self.end_port = args.end_port
        self.annot_score = args.annot_score
        self.annot_evalue = args.annot_evalue

        # --tax_scope: "auto" | "auto-broad" | <clade_name_or_taxid>
        self.tax_scope = args.tax_scope

        # --donor_pool: "closest" | "union"
        self.donor_pool = getattr(args, "donor_pool", "closest") or "closest"

        # --lazy_cascade: tier-staged lazy cascade for closest donor_pool.
        # Byte-identical output; fetches only the orthologs the cascade
        # consumes. No effect under donor_pool="union".
        self.lazy_cascade = bool(getattr(args, "lazy_cascade", False))

        self.target_taxa = args.target_taxa
        self.target_orthologs = args.target_orthologs
        self.excluded_taxa = args.excluded_taxa

        self.pfam_realign = args.pfam_realign

        self.trans_table = args.trans_table
        self.itype = args.itype

        self.temp_dir = args.temp_dir

        self.md5 = args.md5

        # Phase 7.1c: opt-in drop log. When True, Annotator opens
        # dropped_file and writes one row per filtered hit.
        self.report_dropped = bool(getattr(args, "report_dropped", False))

        # File-based seed inputs are ALWAYS sorted by seed ortholog id
        # before annotation (byte-identical to the previous default; the
        # opt-out `--unsorted_seeds` was removed). The `sort_entries` flag
        # is retained in the output header for provenance.
        self.sort_entries = True

        # Seeds annotated per worker sub-batch (bulk-queried together).
        self.annot_batch_size = max(1, int(getattr(args, "annot_batch_size", 125) or 125))

        self.resume = args.resume

        # Annotation cache: on-by-default; disabled by --no_annotation_cache.
        self.use_annotation_cache = not getattr(args, "no_annotation_cache", False)

        # Provenance string written into the output header.  Set to a safe
        # default here; overwritten eagerly by _prepare_annotation_cache(),
        # which is called from _annotate() before _applied_filters() is read
        # by output.output_annotations().
        self._annotation_cache_provenance: str = "not_used (not_evaluated)"

        return

    def _go_namespace_split(self) -> bool:
        """Whether GO will be cascaded per-namespace (MF/BP/CC) rather than in
        the legacy combined mode. True iff a go-basic.obo is resolvable."""
        from .batch_annotate import resolve_go_obo_path
        obo = resolve_go_obo_path()
        return bool(obo) and pisfile(obo)

    def _applied_filters(self) -> dict:
        """Return a dict of the resolved annotation-stage filter values.

        Written to the ``## applied filters:`` block in the
        ``.emapper.annotations`` file.  Defaults are recorded as their
        actual resolved values so a reader does not need to know
        emapper's defaults to interpret the file.

        Returns:
            Mapping of filter name → resolved value.
        """
        return {
            "tax_scope": self.tax_scope,
            "donor_pool": self.donor_pool,
            "lazy_cascade": self.lazy_cascade,
            "target_orthologs": self.target_orthologs,
            "target_taxa": self.target_taxa,
            "excluded_taxa": self.excluded_taxa,
            "annot_evalue": self.annot_evalue,
            "annot_score": self.annot_score,
            "pfam_realign": self.pfam_realign,
            "sort_entries": self.sort_entries,
            # Records whether GO used the per-namespace (MF/BP/CC) cascade or
            # the legacy combined fallback, so the two modes are reproducibly
            # distinguishable from the output file alone (not just a log line).
            "go_namespace_split": self._go_namespace_split(),
            # Annotation cache provenance: "used" | "not_used (<reason>)".
            # Written to the output header for auditing.  Set eagerly by
            # _prepare_annotation_cache() before this dict is captured.
            "annotation_cache": self._annotation_cache_provenance,
        }


    def _prepare_annotation_cache(self, eggnog_db: object) -> None:
        """Open the annotation cache and evaluate the gate eagerly.

        Must be called from ``_annotate()`` (which is NOT a generator) BEFORE
        the output chain reads ``_applied_filters()``.  Stashes results on
        ``self`` so ``_annotate_batched`` (a generator; runs lazily) can pick
        them up without re-opening.

        Side-effects (always set, even on failure):
            self._annot_cache_available (bool): True iff the annotcache package
                imported successfully.
            self._annot_cache_handle (Optional[AnnotCache]): open cache or None.
            self._annot_cache_gate (Optional[CacheGateResult]): gate decision or
                None when the package is unavailable.
            self._annotation_cache_provenance (str): human-readable decision
                string; written into the output header.

        Args:
            eggnog_db: The open eggnog DB object (unused here; accepted so the
                caller's call site mirrors future needs and reads clearly).

        Note:
            Any unexpected exception is caught broadly; the cache is disabled
            for the run and the engine-only fallback is used transparently.
        """
        # FIX (orchestrator fix-pass, Bug 1): cache-open + gate-evaluation
        # extracted from _annotate_batched so provenance is set before
        # _applied_filters() is captured by output.output_annotations().

        # Safe defaults — always overwritten below.
        self._annot_cache_available: bool = False
        self._annot_cache_handle = None
        self._annot_cache_gate = None

        try:
            from .batch_annotate import resolve_go_obo_path
            from eggnogmapper.annotation.annotcache import AnnotCache, CacheGateResult
            from eggnogmapper.annotation.annotcache.meta import GateInputs
            from eggnogmapper.annotation.annotcache.identity import (
                resolve_obo_sha256,
                fingerprint_db,
            )

            self._annot_cache_available = True
        except ImportError:
            self._annotation_cache_provenance = (
                "not_used (annotcache_package_unavailable)"
            )
            print(
                colorify(
                    "annotation cache: not_used (annotcache_package_unavailable)",
                    "yellow",
                ),
                file=sys.stderr,
            )
            return

        if not self.use_annotation_cache:
            gate = CacheGateResult(False, "disabled_by_cli")
            self._annotation_cache_provenance = "not_used (disabled_by_cli)"
            self._annot_cache_gate = gate
            print(
                colorify("annotation cache: not_used (disabled_by_cli)", "lblue"),
                file=sys.stderr,
            )
            return

        try:
            go_ns = self._go_namespace_split()
            obo_path = resolve_go_obo_path() if go_ns else None

            try:
                db_fingerprint = fingerprint_db(get_eggnogdb_file())
            except Exception as _id_err:
                print(
                    colorify(
                        f"annotcache: cannot compute DB fingerprint ({_id_err}); "
                        "cache disabled for this run.",
                        "yellow",
                    ),
                    file=sys.stderr,
                )
                db_fingerprint = ""

            gate_inputs = GateInputs(
                tax_scope=self.tax_scope,
                donor_pool=self.donor_pool,
                target_orthologs=self.target_orthologs,
                target_taxa=self.target_taxa,
                excluded_taxa=self.excluded_taxa,
                go_namespace_split=go_ns,
                obo_sha256=resolve_obo_sha256(obo_path) if go_ns else None,
                eggnog_db_fingerprint=db_fingerprint,
                report_orthologs=bool(self.report_orthologs),
                pfam_realign=self.pfam_realign,
                md5=bool(self.md5),
            )

            cache_file = get_eggnogdb_file() + ".annotcache"
            cache = AnnotCache.open(cache_file)
            if cache is not None:
                gate = cache.evaluate_gate(gate_inputs)
            else:
                gate = CacheGateResult(False, "no_cache_file")

            provenance = "used" if gate.usable else f"not_used ({gate.reason})"
            self._annotation_cache_provenance = provenance
            self._annot_cache_handle = cache
            self._annot_cache_gate = gate
            print(
                colorify(f"annotation cache: {provenance}", "lblue"), file=sys.stderr
            )

        except Exception as _prep_err:
            print(
                colorify(
                    f"annotcache: unexpected error during cache preparation "
                    f"({_prep_err}); cache disabled for this run.",
                    "yellow",
                ),
                file=sys.stderr,
            )
            self._annotation_cache_provenance = "not_used (prepare_error)"
            self._annot_cache_handle = None
            self._annot_cache_gate = CacheGateResult(False, "prepare_error")

    ##
    def annotate(self, hits_gen_func, annot_file, excel_file, orthologs_file,
                 pfam_file, queries_file, dropped_file=None):

        annots_generator = None
        ncbi = None
        _resumed_ref = [0]
        # Phase 7.1c: opt-in drop log. Opened once here and threaded into
        # `_annotate_batched`; the file is closed via try/finally so a
        # crash mid-run still leaves a valid (partial) .dropped file.
        self._dropped_handle = None
        self._dropped_writer = None
        if self.report_dropped and dropped_file is not None:
            _drop_mode = "a" if self.resume else "w"
            self._dropped_handle = open(dropped_file, _drop_mode)
            if not self.resume:
                self._dropped_handle.write(
                    "#query\treason\tseed_ortholog\tevalue\tscore\n"
                )

            def _writer(query, reason, seed, evalue, score):
                self._dropped_handle.write(
                    f"{query}\t{reason}\t{seed}\t{evalue}\t{score}\n"
                )

            self._dropped_writer = _writer
        
        try:
            if self.report_orthologs == True or self.annot == True:            
                ##
                # md5 hashes
                if self.md5 == True:
                    print(colorify("Creating md5 hashes of input sequences", 'green'))
                    
                    if self.itype == ITYPE_PROTS:
                        translate = False
                    elif self.itype == ITYPE_CDS:
                        translate = True
                        
                    md5_queries = md5_seqs(queries_file, translate, self.trans_table)
                else:
                    md5_queries = None

                md5_field = (self.md5 == True and md5_queries is not None)

                ##
                # Prepare taxa restrictions
                # target_taxa are used to restrict the species from which to retrieve co-ortholog proteins
                # the opposite is excluded_taxa
                # In both cases, we need to normalize the list of taxa, if any
                
                if self.target_taxa is not None:
                    ncbi = get_ncbi(usemem = False)
                    self.target_taxa = normalize_target_taxa(self.target_taxa, ncbi)
                    
                if self.excluded_taxa is not None:
                    ncbi = get_ncbi(usemem = False)
                    self.excluded_taxa = normalize_target_taxa(self.excluded_taxa, ncbi)

                if ncbi is not None: ncbi.close() # close it, so that for orthologs we can load it into memory
                
                ##
                # Annotations

                # If resume, create generator of previous annotations
                annots_parser = None
                if self.resume == True:
                    _resume_file = annot_file if self.annot else orthologs_file
                    if not pisfile(_resume_file):
                        print(
                            colorify(
                                f"[resume] WARNING: {_resume_file} not found;"
                                " annotating all hits from scratch.",
                                "yellow",
                            ),
                            file=sys.stderr,
                        )
                    else:
                        print(
                            colorify(
                                f"[resume] Reusing existing annotations: {_resume_file}",
                                "blue",
                            ),
                            file=sys.stderr,
                        )
                        annots_parser = parse_annotations(self.annot, annot_file,
                                                          self.report_orthologs, orthologs_file)
                
                # Obtain annotations
                annots_generator = self._annotate(hits_gen_func, annots_parser)

                ##
                # PFAM realign
                # Note that this needs all the annotations at once,
                # and therefore breaks the generators pipeline
                if (self.annot == True and
                    self.pfam_realign in [PFAM_REALIGN_REALIGN, PFAM_REALIGN_DENOVO] and
                    annots_generator is not None):

                    if self.itype == ITYPE_PROTS:
                        translate = False
                    elif self.itype == ITYPE_CDS:
                        translate = True
                        
                    annots_generator = run_pfam_mode(self.pfam_realign, annots_generator,
                                                     queries_file, self.resume,
                                                     translate, self.trans_table,
                                                     self.cpu, self.num_servers,
                                                     self.num_workers, self.timeout_load_server,
                                                     self.cpus_per_worker,
                                                     self.port, self.end_port,
                                                     self.temp_dir, pfam_file)
                
                ##
                # Output
                
                if self.annot == True:
                    annots_generator = output.output_annotations(annots_generator,
                                                                 annot_file,
                                                                 self.resume,
                                                                 self.no_file_comments,
                                                                 md5_field,
                                                                 md5_queries,
                                                                 applied_filters=self._applied_filters())

                    if self.excel == True:
                        annots_generator = output.output_excel(annots_generator,
                                                               excel_file,
                                                               self.resume,
                                                               self.no_file_comments,
                                                               md5_field,
                                                               md5_queries)
                        
                    
                if self.report_orthologs == True:
                    try:
                        _eggnog_db = get_eggnog_db()
                    except Exception:
                        _eggnog_db = None
                    annots_generator = output.output_orthologs(annots_generator,
                                                               orthologs_file,
                                                               self.resume,
                                                               self.no_file_comments,
                                                               eggnog_db=_eggnog_db,
                                                               applied_filters=self._applied_filters())

                # Count resumed (skip=True) items before stripping the flag.
                # The counter is a mutable [int] so run_generator can read it
                # after the generator is exhausted to compute accurate q/s.
                annots_generator = _count_resumed(annots_generator, _resumed_ref)

                # unpack the annotations removing the "exists" or "skip"
                # boolean used when --resume
                annots_generator = unpack_annotations(annots_generator)

        finally:
            if ncbi is not None: ncbi.close()

        # Phase 7.1c: close the .dropped file when the lazy `annots_generator`
        # chain is fully consumed (the consumer drives iteration, not us).
        if self._dropped_handle is not None:
            annots_generator = self._close_dropped_after(annots_generator)

        return annots_generator, _resumed_ref

    def _close_dropped_after(self, gen):
        """Wrap a generator so the drop-log file is closed only after the
        consumer finishes iterating. Without this the early `finally`
        above (kept for ncbi back-compat) would close the handle while
        downstream batches are still being processed."""
        handle = self._dropped_handle
        try:
            yield from gen
        finally:
            if handle is not None and not handle.closed:
                handle.close()


    def _annotate(self, hits_gen_func, annots_parser):
        """Dispatch annotation through the v7 batch path.

        v5 databases are rejected at AnnotDB.__init__ time
        (eggnogmapper.annotation.db_sqlite); legacy per-hit and dbmem
        paths were removed in Phase 2.
        """
        print(colorify("Functional annotation of hits...", "lgreen"), file=sys.stderr)
        if not self._go_namespace_split():
            print(colorify(
                "  WARNING: go-basic.obo not found — GO terms will use the LEGACY "
                "combined cascade (no MF/BP/CC namespace split). This differs from "
                "reference GO output. Fix: place go-basic.obo in --data_dir or set "
                "EGGNOG_GO_OBO. Mode recorded as go_namespace_split=False in the "
                "output header.", "red"), file=sys.stderr)
        eggnog_db = get_eggnog_db()
        # FIX (orchestrator fix-pass, Bug 1): evaluate cache gate eagerly here
        # so self._annotation_cache_provenance is set before annotate() calls
        # self._applied_filters() to wire the output header.
        self._prepare_annotation_cache(eggnog_db)
        return self._annotate_batched(hits_gen_func, annots_parser, eggnog_db)


    ##
    def _annotate_batched(self, hits_gen_func, annots_parser, eggnog_db):
        """Batch annotation: pre-fetch DB data per batch, CPU work in parallel.

        Only for v7+ integer-encoded databases.
        """
        from .batch_annotate import get_lineage_cache, _get_engine
        from eggnogmapper.annotator.e7.ceiling import TaxScopeCeilingResolver
        from ..common import get_ncbitaxadb_file

        # Build the per-seed ceiling resolver once for the whole run.
        taxa_db = get_ncbitaxadb_file()
        lineage_cache = get_lineage_cache()
        ceiling_resolver = TaxScopeCeilingResolver.build(
            lineage_cache=lineage_cache,
            mode=self.tax_scope,
            taxa_db_path=taxa_db,
        )

        mode_display = self.tax_scope
        print(
            colorify(
                f"tax_scope ceiling mode: {mode_display!r} "
                f"(donor_pool={self.donor_pool!r})",
                "lblue",
            ),
            file=sys.stderr,
        )

        # ------------------------------------------------------------------ #
        # Dispatch: cache-aware path or engine-only fallback                  #
        # ------------------------------------------------------------------ #
        # FIX (orchestrator fix-pass, Bug 1): cache + gate are now set
        # eagerly by _prepare_annotation_cache() (called from _annotate()
        # before _applied_filters() is read), so the output header reflects
        # the real gate decision rather than the "not_evaluated" default.
        _annotcache_available: bool = getattr(self, "_annot_cache_available", False)
        cache = getattr(self, "_annot_cache_handle", None)
        gate = getattr(self, "_annot_cache_gate", None)

        if _annotcache_available:
            from eggnogmapper.annotation.annotcache import CacheGateResult
            from eggnogmapper.annotation.annotcache.dispatcher import dispatch_batched

            if gate is None:
                gate = CacheGateResult(False, "prepare_error")
            cache_arg = cache if (gate is not None and gate.usable) else None
            try:
                yield from dispatch_batched(
                    self,
                    hits_gen_func,
                    annots_parser,
                    eggnog_db,
                    cache=cache_arg,
                    gate=gate,
                    ceiling_resolver=ceiling_resolver,
                )
            finally:
                if cache is not None:
                    cache.close()
        else:
            # Annotcache package not available: run the original engine-only
            # loop directly (copy of the pre-cache dispatch logic).
            from .batch_annotate import annotate_batch

            n_workers = max(int(getattr(self, "cpu", 1) or 1), 1)
            pool = None
            _orig_sigterm = _orig_sigint = None

            if n_workers > 1:
                import multiprocessing
                import signal as _signal
                from eggnogmapper.annotator.e7.annotate import (
                    _register_worker_engine,
                    _worker_init_after_fork,
                )

                engine = _get_engine(
                    eggnog_db, ceiling_resolver, self.donor_pool, self.lazy_cascade
                )
                _register_worker_engine(engine)
                ctx = multiprocessing.get_context("fork")
                pool = ctx.Pool(n_workers, initializer=_worker_init_after_fork)
                print(
                    colorify(f"Annotation pool: {n_workers} workers (fork)", "lblue"),
                    file=sys.stderr,
                )

                def _pool_signal_handler(signum, frame, _pool=pool):
                    try:
                        if _orig_sigterm is not None:
                            _signal.signal(_signal.SIGTERM, _orig_sigterm)
                        if _orig_sigint is not None:
                            _signal.signal(_signal.SIGINT, _orig_sigint)
                        _pool.terminate()
                    except Exception:
                        pass
                    import os as _os
                    _os.kill(_os.getpid(), signum)

                try:
                    _orig_sigterm = _signal.signal(_signal.SIGTERM, _pool_signal_handler)
                    _orig_sigint = _signal.signal(_signal.SIGINT, _pool_signal_handler)
                except (ValueError, OSError):
                    pass

            sub_batch_size = self.annot_batch_size
            target = max(1000, n_workers * sub_batch_size * 2)
            batch = []

            def _dispatch(b):
                return annotate_batch(
                    b,
                    eggnog_db,
                    annot=self.annot,
                    target_orthologs=self.target_orthologs,
                    target_taxa=self.target_taxa,
                    excluded_taxa=self.excluded_taxa,
                    seed_ortholog_score=self.annot_score,
                    seed_ortholog_evalue=self.annot_evalue,
                    ceiling_resolver=ceiling_resolver,
                    donor_pool=self.donor_pool,
                    lazy_cascade=self.lazy_cascade,
                    pool=pool,
                    dropped_writer=self._dropped_writer,
                    sub_batch_size=sub_batch_size,
                )

            try:
                distinct = 0
                last_seed = None
                line_cap = target * 20
                for args_tuple in self.iter_hit_lines(hits_gen_func, annots_parser):
                    if args_tuple[-1] is not None:
                        yield ((args_tuple[0], args_tuple[-1]), True)
                        continue
                    seed = args_tuple[0][1]
                    if seed != last_seed:
                        if distinct >= target or len(batch) >= line_cap:
                            yield from _dispatch(batch)
                            batch = []
                            distinct = 0
                        distinct += 1
                        last_seed = seed
                    batch.append(args_tuple)

                if batch:
                    yield from _dispatch(batch)

            except EmapperException:
                raise
            except Exception as e:
                import traceback

                traceback.print_exc()
                raise EmapperException(f"Error: batch annotation failed. " + str(e))
            finally:
                import signal as _sig
                import threading as _thr

                for _snum, _orig in (
                    (_sig.SIGTERM, _orig_sigterm),
                    (_sig.SIGINT, _orig_sigint),
                ):
                    if _orig is not None:
                        try:
                            _sig.signal(_snum, _orig)
                        except (ValueError, OSError):
                            pass

                if pool is not None:
                    pool.close()
                    _t = _thr.Thread(target=pool.join, daemon=True)
                    _t.start()
                    _t.join(timeout=120)
                    if _t.is_alive():
                        print(
                            colorify(
                                "WARNING: annotation workers did not exit within"
                                " 120 s; force-terminating.",
                                "red",
                            ),
                            file=sys.stderr,
                        )
                        pool.terminate()
                        pool.join()

        return

    
    ##
    def iter_hit_lines(self, hits_gen_func, annots_parser):
        """Iterate over hits, pairing each with any previously-annotated entry.

        For ``--resume`` runs, ``annots_parser`` provides previously
        computed annotations; matching hits are passed through without
        re-annotating.

        Args:
            hits_gen_func: Iterable of ``[query_name, seed, evalue, score, …]``
                hit tuples from the search phase.
            annots_parser: Generator from ``parse_annotations`` for
                ``--resume`` mode, or ``None``.

        Yields:
            Tuple ``(hit, annot, annot_score, annot_evalue,
            target_taxa, target_orthologs, excluded_taxa,
            data_path, annotation)`` where ``annotation`` is
            the previously computed annotation (or ``None``).
        """
        curr_annot = None
        if annots_parser is not None:
            try:
                curr_annot = next(annots_parser)
            except StopIteration:
                curr_annot = None

        for hit in hits_gen_func:

            annotation = None

            if curr_annot is not None:
                if hit[0] == curr_annot[0]:
                    annotation = curr_annot
                    try:
                        curr_annot = next(annots_parser)
                    except StopIteration:
                        curr_annot = None

            yield_tuple = (
                hit,
                self.annot,
                self.annot_score,
                self.annot_evalue,
                self.target_taxa,
                self.target_orthologs,
                self.excluded_taxa,
                get_data_path(),
                annotation,
            )

            yield yield_tuple

        return

##
def unpack_annotations(annots):
    for (hit, annotation), skip in annots:
        yield hit, annotation

def _count_resumed(annots, counter):
    """Pass-through wrapper that counts skip=True (resumed) items."""
    for (hit, annotation), skip in annots:
        if skip:
            counter[0] += 1
        yield (hit, annotation), skip

##
def parse_annotations(annot, annot_file, report_orthologs, orthologs_file):
    
    if annot == True:
        expected_ncols = len(output.ANNOTATIONS_WHOLE_HEADER)
        checked = False
        with open(annot_file, 'r') as annot_f:
            for line in annot_f:
                if line.startswith("#"):
                    # Guard: refuse to resume a file written under a different
                    # column schema (e.g. an older 25-column build); the
                    # positional parser below would otherwise misread columns
                    # silently. Fail loudly instead.
                    if line.startswith("#query\t"):
                        ncols = len(line.rstrip("\n").split("\t"))
                        if ncols != expected_ncols:
                            raise EmapperException(
                                f"Cannot --resume '{annot_file}': it has a "
                                f"{ncols}-column header but this build writes "
                                f"{expected_ncols} columns (annotations schema "
                                f"changed). Rerun with --override to regenerate.")
                    continue
                if not checked:
                    ncols = len(line.rstrip("\n").split("\t"))
                    if ncols != expected_ncols:
                        raise EmapperException(
                            f"Cannot --resume '{annot_file}': data rows have "
                            f"{ncols} columns but this build writes "
                            f"{expected_ncols} (annotations schema changed). "
                            f"Rerun with --override to regenerate.")
                    checked = True

                hit, annotation = parse_annotation_line(line)
                
                # this assumes the annotated hit it is also present
                # in orthologs_file
                yield annotation
            
    elif report_orthologs == True:
        
        prev_query = None
        with open(orthologs_file, 'r') as orth_f:
            for line in orth_f:
                if line.startswith("#"): continue

                # just yield that query already exists in file.
                # NB: the query is the first TAB-separated column, not line[0]
                # (which is the first character) — the latter broke the resume
                # lockstep and duplicated every ortholog row on --resume.
                query_name = line.split('\t', 1)[0].strip()
                if prev_query is not None and query_name != prev_query:
                    annotation = (prev_query, None, None, None,
                                  None, None, None, None, None)
                    yield annotation

                prev_query = query_name
                
            # last query
            if prev_query is not None:
                annotation = (prev_query, None, None, None,
                              None, None, None, None, None)
                yield annotation
                
    else:
        pass # no annotations then
    
    return

def parse_annotation_line(line):
    """Parse one data line from a 22-column *.emapper.annotations file.

    Column layout (22-column schema, v3 2026-08-12):
      0  query
      1  seed_ortholog
      2  evalue
      3  score
      4  eggNOG_OGs
      5  tax_ceiling
      6  farthest_donor_lineage
      7  COG_category
      8  Preferred_name … 20  PFAMs   (13 annotation-category fields)
      21 annotation_confidence

    NOTE: --resume across the schema boundary (a partial run written by an
    older 25-column build resumed under this build) is NOT supported.
    Resuming against an old 25-column file will misread columns silently.
    Regenerate from scratch when upgrading.

    Returns:
        Tuple ``(hit, annotation)`` where ``annotation`` is the full
        14-element tuple expected by ``output_annotations_row``.
    """
    hit = None
    annotation = None

    data = list(map(str.strip, line.split("\t")))

    query_name = data[0]
    best_hit_name = data[1]
    best_hit_evalue = float(data[2])
    best_hit_score = float(data[3])
    hit = [query_name, best_hit_name, best_hit_evalue, best_hit_score]

    annotations = defaultdict(Counter)

    # Annotation-category fields start at data[8] (Preferred_name … PFAMs).
    for i, field in enumerate(data[8:]):
        if i < len(ANNOTATIONS_HEADER):
            field_name = ANNOTATIONS_HEADER[i]
            annotations[field_name] = field.split(",")

    # data[5]=tax_ceiling, data[6]=farthest_donor_lineage, data[7]=COG_category.
    # og_desc is no longer in the file; set to "-" to keep the 3-tuple shape.
    tax_ceiling = data[5]
    farthest_donor_lineage = data[6]
    og_cat_desc = ("-", data[7], "-")

    # max_annot_lvl is no longer emitted; use "-" as a neutral placeholder.
    max_annot_lvl = "-"

    match_nog_names = data[4].split(",")

    all_orthologies = None
    annot_orthologs = None

    # annotation_confidence is in data[21] when present.
    annotations_confidence = None
    farthest_donor_taxid = "-"

    annotation = (query_name, best_hit_name, best_hit_evalue, best_hit_score,
                  annotations,
                  og_cat_desc, max_annot_lvl, match_nog_names,
                  all_orthologies, annot_orthologs,
                  annotations_confidence,
                  tax_ceiling,
                  farthest_donor_taxid,
                  farthest_donor_lineage)

    return hit, annotation


##
def normalize_target_taxa(target_taxa, ncbi):
    """
    Receives a list of taxa IDs and/or taxa names and returns a set of expanded taxids numbers
    """
    expanded_taxa = set()
    
    for taxon in target_taxa:
        taxid = ""
        try:
            taxid = int(taxon)
        except ValueError:
            taxid = ncbi.get_name_translator([taxon])[taxon][0]
        else:
            taxon = ncbi.get_taxid_translator([taxid])[taxid]

        if taxid is not None:
            species = ncbi.get_descendant_taxa(taxid, intermediate_nodes = True)
            for sp in species:
                expanded_taxa.add(sp)

    return expanded_taxa


def md5_seqs(fasta_file, translate, trans_table):
    from hashlib import md5
    md5_queries = {}
        
    for name, seq in iter_fasta_seqs(fasta_file, translate=translate, trans_table=trans_table):
        md5_seq = md5(seq.encode('utf-8')).hexdigest()
        md5_queries[name] = md5_seq
            
    return md5_queries

## END

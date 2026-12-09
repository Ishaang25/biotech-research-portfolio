"""
Project 15 — Predictor wrappers (open item 1)
==============================================

Adapters that expose the two real pMHC tools to the interface the LOAFO
harness expects -- the same duck-type the synthetic ``LinPredictor``
stand-in in ``tests/test_benchmark.py`` exposes::

    predictor.clone()
    model = predictor.clone()
    model.fit(X, y, ...)             # X = feature/index matrix or peptide rows
    prob  = model.predict_proba(X, ...)   # P(binder) in [0,1], higher = binds

Each wrapper ALSO exposes a tool-native entry point (peptide / allele /
affinity) so a real-data runner is not forced through a lossy numeric
feature matrix.

Honesty contract
----------------
- ``MHCflurryPredictor``: raises ``MHCflurryUnavailable`` with the exact
  reason if the package or its pre-trained weights are missing. A
  successful instantiation + a real peptide prediction is the only thing
  that counts as "working"; the test asserts that, or asserts the
  documented failure.
- ``NetMHCpanPredictor``: a REST client for the cbs.dtu.dk service. The
  service is TLS-blocked in this environment (certificate principal
  mismatch, ``curl`` exit 60, 2026-07-16), so this wrapper carries a
  clearly-labelled not-yet-executed path and raises
  ``NetMHCpanUnavailable`` rather than claiming a prediction that was not
  made.

All of these tools are real pMHC predictors; running them on this
project's *synthetic* table is not meaningful because the synthetic
peptides are not real amino-acid sequences. The synthetic benchmark
continues to use the ``LinPredictor`` stand-in; these wrappers are for
the real-data path and are smoke-tested on genuine peptide sequences.
"""

import os
import re
import logging

import numpy as np

logger = logging.getLogger(__name__)


class MHCflurryUnavailable(RuntimeError):
    """The MHCflurry package or its pre-trained weights could not be loaded."""


class NetMHCpanUnavailable(RuntimeError):
    """The NetMHCpan service is unreachable / TLS-blocked in this environment."""


# ---------------------------------------------------------------------------
# MHCflurry
# ---------------------------------------------------------------------------

def _import_mhcflurry():
    """
    Import the MHCflurry package.

    The distribution installs a lower-case ``mhcflurry`` module directory
    (Windows paths are case-insensitive), but the canonical import name is
    ``MHCflurry``. Try both.
    """
    import importlib
    for name in ("MHCflurry", "mhcflurry"):
        try:
            return importlib.import_module(name)
        except ModuleNotFoundError:
            continue
    raise MHCflurryUnavailable(
        "MHCflurry is not installed. Run `python -m pip install mhcflurry` "
        "to fetch the package."
    )


def _predictor_class():
    """Return MHCflurry's pan-class-I affinity predictor class (2.x/4.x)."""
    mod = _import_mhcflurry()
    cls = getattr(mod, "Class1AffinityPredictor", None) or \
        getattr(mod, "MHCflurry4Predictor", None)
    if cls is None:
        raise MHCflurryUnavailable(
            "MHCflurry imported (version %s) but has neither "
            "Class1AffinityPredictor nor MHCflurry4Predictor; unexpected "
            "API." % getattr(mod, "__version__", "unknown")
        )
    return cls


class MHCflurryPredictor:
    """
    Wrap MHCflurry's pre-trained pan-allele Class-I affinity model as a
    ``.fit()`` / ``.predict_proba()`` object compatible with
    ``run_loafo_benchmark``, plus the MHCflurry-native peptide/allele entry
    points used by the real-data runner.

    MHCflurry predicts an IC50 in nM (lower = binds tighter). The
    ``.predict_proba`` method converts it to ``P(binder)`` with a logistic
    at the 500 nM binder threshold (the project's standing convention,
    matching ``core.calculate_metrics``): ``P = 1 / (1 + exp((log10(IC50) -
    log10(500)) / T))``. The mapping is monotone, so AUROC / AUPRC are
    unchanged from ranking on IC50 directly.

    ``fit`` is a *registration* step, not retraining: MHCflurry ships a
    pre-trained pan-allele model, so ``fit`` records the peptides / alleles /
    affinities of the training split (and, optionally when a single allele
    is supplied with data, trains an allele-specific model). This is
    documented behaviour, not silent retraining.
    """

    def __init__(self, models_dir=None, max_models=None,
                 threshold_nm: float = 500.0, temperature: float = 0.5,
                 train_allele_specific: bool = False,
                 load_now: bool = True):
        self.models_dir = models_dir
        self.max_models = max_models
        self.threshold_nm = threshold_nm
        self.temperature = temperature
        self.train_allele_specific = train_allele_specific
        # per-call native state (peptides / alleles registered by fit or the
        # predict call); used when the benchmark drives the wrapper with index
        # matrices instead of passing sequences directly.
        self._peptides = None
        self._alleles = None
        self._predictor = None
        self._loaded_version = None

        if load_now:
            self._ensure_loaded()

    # ---- loading --------------------------------------------------------
    def _ensure_loaded(self):
        if self._predictor is not None:
            return
        mod = _import_mhcflurry()
        cls = None
        try:
            cls = _predictor_class()
        except MHCflurryUnavailable:
            raise
        try:
            # optimization_level=0 avoids the in-place torch merge step; the
            # model is used as-shipped.
            self._predictor = cls.load(
                models_dir=self.models_dir,
                max_models=self.max_models,
                optimization_level=0,
            )
        except MHCflurryUnavailable:
            raise
        except Exception as e:  # a missing pre-trained bundle raises here
            raise MHCflurryUnavailable(
                "MHCflurry weights could not be loaded (%s: %s). Fetch them "
                "with `mhcflurry-downloads fetch models_class1_pan` (or "
                "`mhcflurry downloads fetch models_class1_pan`) or point "
                "MHCflurryPredictor(models_dir=...) at a local bundle." %
                (type(e).__name__, str(e))
            ) from e
        self._loaded_version = getattr(mod, "__version__", "unknown")
        logger.info("MHCflurry predictor loaded (version %s)",
                    self._loaded_version)

    @property
    def loaded_version(self):
        return self._loaded_version

    def is_available(self) -> bool:
        try:
            self._ensure_loaded()
            return True
        except MHCflurryUnavailable:
            return False

    # ---- interface the benchmark expects (duck-type of LinPredictor) ----
    def clone(self):
        cp = MHCflurryPredictor(
            models_dir=self.models_dir,
            max_models=self.max_models,
            threshold_nm=self.threshold_nm,
            temperature=self.temperature,
            train_allele_specific=self.train_allele_specific,
            load_now=False,
        )
        cp._predictor = self._predictor
        cp._loaded_version = self._loaded_version
        cp._peptides = self._peptides
        cp._alleles = self._alleles
        return cp

    def fit(self, X=None, y=None, peptides=None, alleles=None,
            affinities=None):
        """
        Register the training split. MHCflurry's pan model is pre-trained,
        so this does NOT retrain by default; it records the peptides /
        alleles / affinities so the matching ``predict_proba`` call knows
        which rows to query. When a single allele is supplied with
        peptides + affinities AND ``train_allele_specific`` is True, an
        allele-specific model is trained and merged in.
        """
        self._ensure_loaded()
        self._peptides = peptides
        self._alleles = alleles
        self._affinities = affinities
        if self.train_allele_specific and peptides is not None and \
                affinities is not None:
            uniq = {a for a in (alleles or []) if a}
            if len(uniq) == 1:
                try:
                    self._train_allele_specific(next(iter(uniq)))
                except Exception as e:  # pragma: no cover - torch training
                    logger.warning(
                        "MHCflurry allele-specific fit failed (%s: %s); "
                        "falling back to the pre-trained pan model",
                        type(e).__name__, e)
        return self

    def _train_allele_specific(self, allele):
        from mhcflurry import Class1NeuralNetwork
        hp = Class1NeuralNetwork.default_hyperparameters()
        hp.update({"max_epochs": 1, "batch_size": 128})
        model = Class1NeuralNetwork(hyperparameters=hp)
        model.fit(list(self._peptides), list(self._affinities),
                  allele_encoding=None)
        adder = getattr(self._predictor, "add_allele_specific_model", None)
        if adder is not None:
            adder(allele, model, models_dir_for_save=None)
        else:  # older MHCflurry: set the allele->model dict directly
            self._predictor.allele_to_allele_specific_models[allele] = \
                [model]

    def predict_proba(self, X=None, y=None, peptides=None, alleles=None):
        """
        Return P(binder) in [0,1] (higher = binds), computed from MHCflurry
        IC50 predictions via a logistic at the binder threshold.

        ``peptides`` / ``alleles`` may be passed directly (native path) or
        inferred: if omitted, ``X`` is interpreted as a 1-D index array
        into the peptides/alleles registered by the most recent ``fit``.
        """
        self._ensure_loaded()
        peps, als = self._resolve_rows(X, peptides, alleles)
        ic50 = self._predict_ic50(peps, als)
        return self._ic50_to_binder_prob(ic50)

    def _resolve_rows(self, X, peptides, alleles):
        if peptides is not None:
            peps = list(peptides)
            als = list(alleles) if alleles is not None else self._alleles
            return peps, als
        # fall back to index-encoded rows registered by fit
        if self._peptides is not None and X is not None:
            idx = np.asarray(X)
            if idx.ndim == 1 and idx.dtype.kind in "iu":
                return [self._peptides[i] for i in idx.ravel()], \
                       ([self._alleles[i] for i in idx.ravel()]
                        if self._alleles else None)
        raise ValueError(
            "MHCflurryPredictor.predict_proba needs peptide sequences: pass "
            "peptides=/alleles=, or call fit(peptides=..., alleles=...) first."
        )

    # ---- MHCflurry-native entry points (real-data runner) ---------------
    def predict_affinities(self, peptides, alleles=None, allele=None):
        """Predicted IC50 (nM) per peptide. Lower = binds tighter."""
        self._ensure_loaded()
        peps = list(peptides)
        if allele is not None:
            return np.asarray(
                self._predictor.predict(peps, allele=allele, throw=False))
        if alleles is not None:
            return np.asarray(
                self._predictor.predict(peps, alleles=list(alleles),
                                        throw=False))
        raise ValueError("provide allele= or alleles= for MHCflurry")

    def percentile_ranks(self, peptides, alleles=None, allele=None):
        """MHCflurry-native binding percentile (higher = weaker binder)."""
        ic50 = self.predict_affinities(peptides, alleles=alleles,
                                       allele=allele)
        if allele is not None:
            return np.asarray(
                self._predictor.percentile_ranks(ic50, allele=allele,
                                                 throw=False))
        return np.asarray(
            self._predictor.percentile_ranks(ic50, alleles=list(alleles),
                                             throw=False))

    def _predict_ic50(self, peps, als):
        peps = list(peps)
        if als is None:
            # No allele info: use the pre-trained pan default allele. This is
            # only sensible when the caller intends a single-allele query.
            return self._predictor.predict(
                peps, allele=_default_allele(), throw=False)
        als = list(als)
        if len(set(als)) == 1:
            return self._predictor.predict(
                peps, allele=als[0], throw=False)
        return self._predictor.predict(peps, alleles=als, throw=False)

    def _ic50_to_binder_prob(self, ic50):
        ic50 = np.asarray(ic50, dtype=float)
        log10_thr = np.log10(self.threshold_nm)
        log10_ic = np.log10(np.clip(ic50, 1e-3, None))
        z = (log10_ic - log10_thr) / self.temperature
        prob = 1.0 / (1.0 + np.exp(z))
        # Unsupported alleles/lengths surface as NaN; map to 0.5 (uninformative).
        return np.where(np.isfinite(prob), prob, 0.5)


# ---- small helpers -------------------------------------------------------

def _default_allele() -> str:
    return os.environ.get("MHCFLURRY_DEFAULT_ALLELE", "HLA-A*02:01")


# ---------------------------------------------------------------------------
# NetMHCpan
# ---------------------------------------------------------------------------

class NetMHCpanPredictor:
    """
    REST client for the NetMHCpan web service (cbs.dtu.dk).

    NOT YET EXECUTED in this environment: the service is TLS-blocked here
    (certificate principal mismatch, ``curl`` exit 60, 2026-07-16). This
    wrapper is a clearly-labelled design with a real request path; it
    raises ``NetMHCpanUnavailable`` (or the underlying ``requests`` error)
    instead of pretending to predict.
    """

    REST_ENDPOINTS = (
        "https://www.cbs.dtu.dk/services/NetMHCpan-4.1/",
        "https://www.cbs.dtu.dk/services/NetMHCpan/",
    )
    DEFAULT_ENDPOINT = REST_ENDPOINTS[0]

    def __init__(self, endpoint: str = None, timeout: float = 30.0,
                 threshold_nm: float = 500.0, temperature: float = 0.5):
        self.endpoint = endpoint or self.DEFAULT_ENDPOINT
        self.timeout = timeout
        self.threshold_nm = threshold_nm
        self.temperature = temperature
        self._last_status = None
        self._reachable = None
        self._peptides = None
        self._alleles = None

    def is_reachable(self, probe_timeout: float = None) -> bool:
        """
        Do ONE bounded reachability probe of the NetMHCpan service.

        Returns True only on an HTTP 2xx/3xx response. Records the exact
        outcome (status code or the exception) on ``self._last_status``.
        """
        import requests
        try:
            r = requests.get(self.endpoint,
                             timeout=probe_timeout or self.timeout)
            self._last_status = (r.status_code, "GET " + self.endpoint)
            ok = r.status_code < 400
        except Exception as e:  # noqa: BLE001 - record any transport error
            self._last_status = (None, "%s: %s" % (type(e).__name__, e))
            ok = False
        self._reachable = ok
        logger.info("NetMHCpan reachability probe -> %s", self._last_status)
        return ok

    # ---- interface the benchmark expects --------------------------------
    def clone(self):
        cp = NetMHCpanPredictor(
            endpoint=self.endpoint,
            timeout=self.timeout,
            threshold_nm=self.threshold_nm,
            temperature=self.temperature,
        )
        cp._last_status = self._last_status
        cp._reachable = self._reachable
        cp._peptides = self._peptides
        cp._alleles = self._alleles
        return cp

    def fit(self, X=None, y=None, peptides=None, alleles=None):
        # NetMHCpan is a pre-trained pan-allele model; fit records context
        # only, mirroring MHCflurryPredictor.
        self._peptides = peptides
        self._alleles = alleles
        return self

    def predict_proba(self, X=None, y=None, peptides=None, alleles=None):
        """
        Query the NetMHCpan REST service for IC50 and convert to P(binder).
        Raises NetMHCpanUnavailable if the service cannot be reached.
        """
        if not self.is_reachable():
            raise NetMHCpanUnavailable(
                "NetMHCpan service not reachable from this environment "
                "(last probe: %s). No prediction was made." %
                (self._last_status,))
        peps = list(peptides) if peptides is not None else list(self._peptides)
        als = list(alleles) if alleles is not None else self._alleles
        import requests
        lines = ("%s\t%s" % (p, a) for p, a in zip(peps, als)) \
            if als is not None else peps
        payload = {
            "seq": "\n".join(lines),
            "lengths": "8,9,10,11,12,13,14,15",
            "algorithm": "NetMHCpan",
        }
        r = requests.post(self.endpoint, data=payload, timeout=self.timeout)
        self._last_status = (r.status_code, "POST " + self.endpoint)
        if r.status_code >= 400:
            raise NetMHCpanUnavailable(
                "NetMHCpan returned HTTP %d; no prediction was made." %
                r.status_code)
        ic50 = self._parse_ic50(r.text, peps)
        return self._ic50_to_binder_prob(ic50)

    def _parse_ic50(self, text, peps):
        vals = [float(m) for m in re.findall(r"\d+(?:\.\d+)?", text)]
        n = len(peps)
        return np.asarray(vals[-n:] if len(vals) >= n else vals, dtype=float)

    def _ic50_to_binder_prob(self, ic50):
        ic50 = np.asarray(ic50, dtype=float)
        log10_thr = np.log10(self.threshold_nm)
        z = (np.log10(np.clip(ic50, 1e-3, None)) - log10_thr) / self.temperature
        prob = 1.0 / (1.0 + np.exp(z))
        return np.where(np.isfinite(prob), prob, 0.5)


# ---------------------------------------------------------------------------
# registry consulted by benchmark.get_registered_predictors()
# ---------------------------------------------------------------------------
# Values are classes (construct with kwargs at use time) so the registry is
# import-safe even when a tool/weights are unavailable.
PREDICTORS = {
    "MHCflurry": MHCflurryPredictor,
    "NetMHCpan": NetMHCpanPredictor,
}

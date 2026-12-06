from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from mtase_motif.util import MtaseMotifError


DEFAULT_DB_DIR = Path.home() / ".cache" / "mtase-motif" / "db"
DEFAULT_KNOWN_MOTIF_POLICY = "motif-aware"
# Translation tables accepted by the supported Prodigal 2.x CLI.
PRODIGAL_GENETIC_CODES = frozenset(range(1, 26)) - {7, 8, 17, 18, 19, 20}


def validate_known_motif_depth(depth: Optional[int], policy: str) -> None:
    if depth is None:
        return
    if type(depth) is not int or depth < 1:
        raise MtaseMotifError("--known-motif-max-depth must be a positive integer")
    if policy != "motif-aware":
        raise MtaseMotifError("--known-motif-max-depth requires the motif-aware policy")


@dataclass(frozen=True)
class MotifThresholds:
    max_evalue: float = 1e-5
    min_pident: float = 30.0
    min_qcov: float = 50.0
    min_tcov: float = 50.0
    related_min_pident: float = 60.0
    related_min_qcov: float = 80.0
    related_min_tcov: float = 80.0
    family_transfer_max_evalue: float = 1e-40
    family_transfer_min_pident: float = 50.0
    family_transfer_min_qcov: float = 80.0
    family_transfer_min_tcov: float = 80.0
    family_transfer_min_support: int = 2
    family_hint_max_evalue: float = 1e-12
    family_hint_min_bits: float = 70.0
    family_hint_min_pident: float = 20.0
    family_hint_min_qcov: float = 85.0
    family_hint_min_tcov: float = 40.0


MOTIF_THRESHOLD_PROFILES: dict[str, MotifThresholds] = {
    "specific": MotifThresholds(
        max_evalue=1e-10,
        min_pident=40.0,
        min_qcov=70.0,
        min_tcov=70.0,
        related_min_pident=70.0,
        related_min_qcov=90.0,
        related_min_tcov=90.0,
        family_transfer_max_evalue=1e-50,
        family_transfer_min_pident=55.0,
        family_transfer_min_qcov=85.0,
        family_transfer_min_tcov=85.0,
        family_transfer_min_support=2,
        family_hint_max_evalue=1e-20,
        family_hint_min_bits=90.0,
        family_hint_min_pident=28.0,
        family_hint_min_qcov=90.0,
        family_hint_min_tcov=50.0,
    ),
    "balanced": MotifThresholds(),
    "sensitive": MotifThresholds(
        max_evalue=1e-3,
        min_pident=25.0,
        min_qcov=35.0,
        min_tcov=30.0,
        related_min_pident=50.0,
        related_min_qcov=60.0,
        related_min_tcov=60.0,
        family_transfer_max_evalue=1e-20,
        family_transfer_min_pident=35.0,
        family_transfer_min_qcov=60.0,
        family_transfer_min_tcov=45.0,
        family_transfer_min_support=1,
        family_hint_max_evalue=1e-6,
        family_hint_min_bits=50.0,
        family_hint_min_pident=18.0,
        family_hint_min_qcov=60.0,
        family_hint_min_tcov=30.0,
    ),
}


def expand_path(path: Path) -> Path:
    return Path(path).expanduser().resolve()


def resolve_motif_thresholds(
    profile: str,
    *,
    max_evalue: Optional[float] = None,
    min_pident: Optional[float] = None,
    min_qcov: Optional[float] = None,
    min_tcov: Optional[float] = None,
    related_min_pident: Optional[float] = None,
    related_min_qcov: Optional[float] = None,
    related_min_tcov: Optional[float] = None,
    family_transfer_max_evalue: Optional[float] = None,
    family_transfer_min_pident: Optional[float] = None,
    family_transfer_min_qcov: Optional[float] = None,
    family_transfer_min_tcov: Optional[float] = None,
    family_transfer_min_support: Optional[int] = None,
    family_hint_max_evalue: Optional[float] = None,
    family_hint_min_bits: Optional[float] = None,
    family_hint_min_pident: Optional[float] = None,
    family_hint_min_qcov: Optional[float] = None,
    family_hint_min_tcov: Optional[float] = None,
) -> MotifThresholds:
    profile_key = profile.strip().lower()
    if profile_key not in MOTIF_THRESHOLD_PROFILES:
        known = ", ".join(sorted(MOTIF_THRESHOLD_PROFILES))
        raise MtaseMotifError(f"Unknown motif sensitivity profile {profile!r}. Choose one of: {known}")

    base = MOTIF_THRESHOLD_PROFILES[profile_key]
    thresholds = MotifThresholds(
        max_evalue=base.max_evalue if max_evalue is None else float(max_evalue),
        min_pident=base.min_pident if min_pident is None else float(min_pident),
        min_qcov=base.min_qcov if min_qcov is None else float(min_qcov),
        min_tcov=base.min_tcov if min_tcov is None else float(min_tcov),
        related_min_pident=base.related_min_pident
        if related_min_pident is None
        else float(related_min_pident),
        related_min_qcov=base.related_min_qcov if related_min_qcov is None else float(related_min_qcov),
        related_min_tcov=base.related_min_tcov if related_min_tcov is None else float(related_min_tcov),
        family_transfer_max_evalue=base.family_transfer_max_evalue
        if family_transfer_max_evalue is None
        else float(family_transfer_max_evalue),
        family_transfer_min_pident=base.family_transfer_min_pident
        if family_transfer_min_pident is None
        else float(family_transfer_min_pident),
        family_transfer_min_qcov=base.family_transfer_min_qcov
        if family_transfer_min_qcov is None
        else float(family_transfer_min_qcov),
        family_transfer_min_tcov=base.family_transfer_min_tcov
        if family_transfer_min_tcov is None
        else float(family_transfer_min_tcov),
        family_transfer_min_support=base.family_transfer_min_support
        if family_transfer_min_support is None
        else int(family_transfer_min_support),
        family_hint_max_evalue=base.family_hint_max_evalue
        if family_hint_max_evalue is None
        else float(family_hint_max_evalue),
        family_hint_min_bits=base.family_hint_min_bits if family_hint_min_bits is None else float(family_hint_min_bits),
        family_hint_min_pident=base.family_hint_min_pident
        if family_hint_min_pident is None
        else float(family_hint_min_pident),
        family_hint_min_qcov=base.family_hint_min_qcov if family_hint_min_qcov is None else float(family_hint_min_qcov),
        family_hint_min_tcov=base.family_hint_min_tcov if family_hint_min_tcov is None else float(family_hint_min_tcov),
    )
    validate_motif_thresholds(thresholds)
    return thresholds


def validate_motif_thresholds(thresholds: MotifThresholds) -> None:
    evalue_fields = {
        "motif max e-value": thresholds.max_evalue,
        "REBASE family transfer max e-value": thresholds.family_transfer_max_evalue,
        "REBASE family hint max e-value": thresholds.family_hint_max_evalue,
    }
    for label, value in evalue_fields.items():
        if value < 0:
            raise MtaseMotifError(f"{label} must be non-negative")

    percent_fields = {
        "motif min identity": thresholds.min_pident,
        "motif min query coverage": thresholds.min_qcov,
        "motif min target coverage": thresholds.min_tcov,
        "related min identity": thresholds.related_min_pident,
        "related min query coverage": thresholds.related_min_qcov,
        "related min target coverage": thresholds.related_min_tcov,
        "REBASE family transfer min identity": thresholds.family_transfer_min_pident,
        "REBASE family transfer min query coverage": thresholds.family_transfer_min_qcov,
        "REBASE family transfer min target coverage": thresholds.family_transfer_min_tcov,
        "REBASE family hint min identity": thresholds.family_hint_min_pident,
        "REBASE family hint min query coverage": thresholds.family_hint_min_qcov,
        "REBASE family hint min target coverage": thresholds.family_hint_min_tcov,
    }
    for label, value in percent_fields.items():
        if value < 0 or value > 100:
            raise MtaseMotifError(f"{label} must be between 0 and 100")

    if thresholds.family_transfer_min_support < 1:
        raise MtaseMotifError("REBASE family transfer min support must be at least 1")
    if thresholds.family_hint_min_bits < 0:
        raise MtaseMotifError("REBASE family hint min bits must be non-negative")


@dataclass(frozen=True)
class DbLayout:
    db_dir: Path

    @property
    def manifest_path(self) -> Path:
        return self.db_dir / "manifest.json"

    @property
    def manifests_dir(self) -> Path:
        return self.db_dir / "manifests"

    @property
    def hmms_dir(self) -> Path:
        return self.db_dir / "hmms"

    @property
    def pfam_dir(self) -> Path:
        return self.hmms_dir / "pfam"

    @property
    def tigrfams_dir(self) -> Path:
        return self.hmms_dir / "tigrfams"

    @property
    def rebase_dir(self) -> Path:
        return self.db_dir / "rebase"

    def ensure_dirs(self) -> None:
        self.db_dir.mkdir(parents=True, exist_ok=True)
        self.manifests_dir.mkdir(parents=True, exist_ok=True)
        self.pfam_dir.mkdir(parents=True, exist_ok=True)
        self.tigrfams_dir.mkdir(parents=True, exist_ok=True)
        self.rebase_dir.mkdir(parents=True, exist_ok=True)


@dataclass(frozen=True)
class RunConfig:
    genome_fasta: Path
    db_dir: Path
    out_dir: Path
    proteins_faa: Optional[Path] = None
    list_loci: bool = False
    keep_work: bool = False
    methylation_support_tsv: Optional[Path] = None
    known_motifs_tsv: Optional[Path] = None
    known_motif_policy: str = DEFAULT_KNOWN_MOTIF_POLICY
    methylation_rescue_unresolved: bool = False
    rebase_search_backend: str = "auto"
    motif_sensitivity: str = "balanced"
    motif_max_evalue: Optional[float] = None
    motif_min_pident: Optional[float] = None
    motif_min_qcov: Optional[float] = None
    motif_min_tcov: Optional[float] = None
    related_min_pident: Optional[float] = None
    related_min_qcov: Optional[float] = None
    related_min_tcov: Optional[float] = None
    rebase_family_max_evalue: Optional[float] = None
    rebase_family_min_pident: Optional[float] = None
    rebase_family_min_qcov: Optional[float] = None
    rebase_family_min_tcov: Optional[float] = None
    rebase_family_min_support: Optional[int] = None
    rebase_hint_max_evalue: Optional[float] = None
    rebase_hint_min_bits: Optional[float] = None
    rebase_hint_min_pident: Optional[float] = None
    rebase_hint_min_qcov: Optional[float] = None
    rebase_hint_min_tcov: Optional[float] = None
    genetic_code: int = 11
    known_motif_max_depth: Optional[int] = None

    def motif_thresholds(self) -> MotifThresholds:
        return resolve_motif_thresholds(
            self.motif_sensitivity,
            max_evalue=self.motif_max_evalue,
            min_pident=self.motif_min_pident,
            min_qcov=self.motif_min_qcov,
            min_tcov=self.motif_min_tcov,
            related_min_pident=self.related_min_pident,
            related_min_qcov=self.related_min_qcov,
            related_min_tcov=self.related_min_tcov,
            family_transfer_max_evalue=self.rebase_family_max_evalue,
            family_transfer_min_pident=self.rebase_family_min_pident,
            family_transfer_min_qcov=self.rebase_family_min_qcov,
            family_transfer_min_tcov=self.rebase_family_min_tcov,
            family_transfer_min_support=self.rebase_family_min_support,
            family_hint_max_evalue=self.rebase_hint_max_evalue,
            family_hint_min_bits=self.rebase_hint_min_bits,
            family_hint_min_pident=self.rebase_hint_min_pident,
            family_hint_min_qcov=self.rebase_hint_min_qcov,
            family_hint_min_tcov=self.rebase_hint_min_tcov,
        )

    def normalized(self) -> "RunConfig":
        known_motif_policy = self.known_motif_policy.strip().lower()
        validate_known_motif_depth(self.known_motif_max_depth, known_motif_policy)
        if known_motif_policy not in {"evidence-weighted", "motif-aware"}:
            raise MtaseMotifError(
                "Unknown known-motif policy. Choose evidence-weighted or motif-aware."
            )
        if type(self.genetic_code) is not int or self.genetic_code not in PRODIGAL_GENETIC_CODES:
            raise MtaseMotifError(
                f"Unsupported Prodigal genetic code {self.genetic_code!r}. "
                "Use a translation table from 1–25, excluding 7, 8 and 17–20."
            )
        rebase_search_backend = self.rebase_search_backend.strip().lower()
        if rebase_search_backend not in {"auto", "mmseqs", "blastp"}:
            raise MtaseMotifError(
                "Unknown REBASE search backend "
                f"{self.rebase_search_backend!r}. Choose one of: auto, mmseqs, blastp"
            )
        self.motif_thresholds()

        return RunConfig(
            genome_fasta=expand_path(self.genome_fasta),
            db_dir=expand_path(self.db_dir),
            out_dir=expand_path(self.out_dir),
            proteins_faa=expand_path(self.proteins_faa) if self.proteins_faa else None,
            list_loci=bool(self.list_loci),
            keep_work=bool(self.keep_work),
            methylation_support_tsv=expand_path(self.methylation_support_tsv)
            if self.methylation_support_tsv
            else None,
            known_motifs_tsv=expand_path(self.known_motifs_tsv)
            if self.known_motifs_tsv
            else None,
            methylation_rescue_unresolved=bool(self.methylation_rescue_unresolved),
            known_motif_policy=known_motif_policy,
            known_motif_max_depth=self.known_motif_max_depth,
            rebase_search_backend=rebase_search_backend,
            motif_sensitivity=self.motif_sensitivity.strip().lower(),
            motif_max_evalue=self.motif_max_evalue,
            motif_min_pident=self.motif_min_pident,
            motif_min_qcov=self.motif_min_qcov,
            motif_min_tcov=self.motif_min_tcov,
            related_min_pident=self.related_min_pident,
            related_min_qcov=self.related_min_qcov,
            related_min_tcov=self.related_min_tcov,
            rebase_family_max_evalue=self.rebase_family_max_evalue,
            rebase_family_min_pident=self.rebase_family_min_pident,
            rebase_family_min_qcov=self.rebase_family_min_qcov,
            rebase_family_min_tcov=self.rebase_family_min_tcov,
            rebase_family_min_support=self.rebase_family_min_support,
            rebase_hint_max_evalue=self.rebase_hint_max_evalue,
            rebase_hint_min_bits=self.rebase_hint_min_bits,
            rebase_hint_min_pident=self.rebase_hint_min_pident,
            rebase_hint_min_qcov=self.rebase_hint_min_qcov,
            rebase_hint_min_tcov=self.rebase_hint_min_tcov,
            genetic_code=self.genetic_code,
        )

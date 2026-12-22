"""Public query parameters and 1-based inclusive genomic coordinates."""

from dataclasses import dataclass, fields, replace
from pathlib import Path
import re
import tomllib


class QueryError(ValueError):
    """The request is invalid or exceeds the interactive workload budget."""


class RegionTooLarge(QueryError):
    """The reference models remain available when the observation query is too large."""


class Unavailable(RuntimeError):
    """The selected release cannot safely supply a result."""


class Ambiguous(QueryError):
    def __init__(self, choices):
        super().__init__("Multiple matching genes. Choose a stable gene ID.")
        self.choices = choices


class NoMatch(QueryError):
    """No gene has this name. choices holds the closest names, which can be empty."""

    def __init__(self, message, choices=()):
        super().__init__(message)
        self.choices = list(choices)


def configuration(path):
    if not path:
        raise Unavailable("Set JUNCTIONATLAS_CONFIG or pass a TOML path.")
    path = Path(path).expanduser().resolve()
    with path.open("rb") as stream:
        cfg = tomllib.load(stream)
    for key in (
        "raw",
        "catalog",
        "gtf",
        "hgnc",
        "fai",
        "mouse_config",
        "mm10_config",
        "source_catalog",
        "lifted",
    ):
        if key in cfg:
            cfg[key] = str((path.parent / cfg[key]).resolve())
    if not {"catalog", "release", "raw"}.issubset(cfg):
        raise Unavailable("Configuration requires catalog, release and raw.")
    if cfg.get("species", "human") not in ("human", "mouse"):
        raise Unavailable("The configured species must be human or mouse.")
    return cfg


ASSEMBLIES = {
    "hg38": "GRCh38",
    "grch38": "GRCh38",
    "mm10": "GRCm38",
    "grcm38": "GRCm38",
    "mm39": "GRCm39",
    "grcm39": "GRCm39",
}


def resolve_config(path, species=None, assembly=None):
    """Select only admin-configured catalogs. Require consistent species and assembly."""
    config = configuration(path)
    if species and species not in ("mouse", "human"):
        raise QueryError("Choose human or mouse.")
    if assembly:
        assembly = ASSEMBLIES.get(assembly.lower())
        if not assembly:
            raise QueryError("Choose GRCh38, GRCm39 or GRCm38.")
        expected = "human" if assembly == "GRCh38" else "mouse"
        if species and species != expected:
            raise QueryError("Species and assembly disagree.")
        species = expected
    if species == "mouse" and config.get("species", "human") == "human":
        key = "mm10_config" if assembly == "GRCm38" else "mouse_config"
        if key in config:
            config = configuration(config[key])
    actual = config.get("species", "human")
    if species and actual != species:
        raise QueryError("This species is unavailable in this installation.")
    if (
        assembly
        and config.get("assembly", "GRCm38" if actual == "mouse" else "GRCh38")
        != assembly
    ):
        raise QueryError("The requested assembly is unavailable.")
    return config


def junction_key(row):
    return f"{row['chrom']}:{row['lo']}-{row['hi']}:{row['strand']}"


def parse_region(value):
    match = re.fullmatch(
        r"([a-zA-Z0-9_.-]+)\s*:\s*([0-9,]+)\s*[-–]\s*([0-9,]+)\s*(?:\(([+.-])\)|:?([+.-]))?",
        value.strip(),
    )
    if not match:
        raise QueryError(
            "Use chr8:79613938-79615701 (+) with 1-based intron coordinates."
        )
    chrom, start, end, strand, suffix = match.groups()
    if re.fullmatch(r"(?:chr)?(?:[0-9]+|X|Y|M)", chrom, re.I):
        chrom = "chr" + chrom.lower().removeprefix("chr").upper()

    def number(s):
        if not re.fullmatch(r"(?:[0-9]+|[0-9]{1,3}(?:,[0-9]{3})+)", s):
            raise QueryError("Invalid thousands separator.")
        return int(s.replace(",", ""))

    lo, hi = number(start), number(end)
    if not 1 <= lo <= hi <= 4294967295:
        raise QueryError("Expected 1 ≤ start ≤ end within unsigned 32-bit coordinates.")
    return dict(chrom=chrom, lo=lo, hi=hi, strand=strand or suffix or "")


def normalize_coordinates(value):
    """Rewrite pasted coordinates as chr8:100-200:+, or return None for other text.

    Accepts spaces, tabs, underscores, colons or .. between the parts, and either
    order of the two positions. A missing colon requires a chromosome name, so
    gene names with numbers are left alone.
    """
    match = re.fullmatch(
        r"([A-Za-z0-9_.-]+?)(\s*:\s*|[\s_]+)([0-9,]+)\s*(?:\.\.|[-–—:_]|\s)\s*([0-9,]+)"
        r"(?:[\s:_]*\(?([+.\-−])\)?)?",
        value.strip(),
    )
    if not match:
        return None
    chrom, separator, start, end, strand = match.groups()
    if ":" not in separator and not re.fullmatch(
        r"chr\w+|[0-9]{1,2}|X|Y|MT?", chrom, re.I
    ):
        return None
    if re.fullmatch(r"(?:chr)?MT", chrom, re.I):
        chrom = "chrM"
    if any(
        "," in part and not re.fullmatch(r"[0-9]{1,3}(?:,[0-9]{3})+", part)
        for part in (start, end)
    ):
        return None
    first, second = (int(part.replace(",", "")) for part in (start, end))
    lo, hi = sorted((first, second))
    text = f"{chrom}:{lo}-{hi}" + (f":{strand.replace('−', '-')}" if strand else "")
    loc = parse_region(text)
    return f"{loc['chrom']}:{lo}-{hi}" + (f":{loc['strand']}" if loc["strand"] else "")


def bed_interval(lo, hi):
    return (lo - 1, hi)


COHORTS = {"bulk": "srav3h", "smartseq": "srav3h", "ccle": "srav3h", "gtex": "gtexv2"}
MODES = ("auto", "exact", "contained", "overlap")
RANKS = (
    "balanced",
    "prevalent",
    "either",
    "outside",
    "recurring",
    "all",
    "uncatalogued",
)
SORTS = (
    "position",
    "length",
    "reference",
    "site_class",
    "runs",
    "runs2",
    "delta",
    "group_count",
    "reads",
    "median",
    "samples",
    "studies",
    "donors",
    "repeated",
)
MOTIFS = ("any", "canonical", "noncanonical")
SNAPTRON_FLAGS = ("any", "annotated", "unannotated")
DETECTED = ("any", "yes", "no")
MAX_LENGTH = 4294967295
MAX_SELECTED_RUNS = 150
# A blank form field means "use the default" for these filters.
BLANK_IS_DEFAULT = {
    "motif",
    "snaptron",
    "compare_detected",
    "min_studies",
    "min_length",
    "max_length",
}


def parse_sort(value, allowed):
    """Return (name, descending) for "", "name" or "-name"; reject anything else."""
    if not value:
        return "", False
    desc = value.startswith("-")
    name = value[1:] if desc else value
    if name not in allowed:
        raise QueryError("Invalid sort. Use one of: " + ", ".join(allowed) + ".")
    return name, desc


def parse_rail_ids(value):
    """Parse the unsigned run identifiers used by the compilation catalog."""
    if value == "":
        return []
    if not isinstance(value, str) or len(value) > 11 * MAX_SELECTED_RUNS:
        raise QueryError(f"Select at most {MAX_SELECTED_RUNS} runs per cohort.")
    parts = value.split(",")
    if len(parts) > MAX_SELECTED_RUNS:
        raise QueryError(f"Select at most {MAX_SELECTED_RUNS} runs per cohort.")
    if any(not re.fullmatch(r"[0-9]{1,10}", part.strip()) for part in parts):
        raise QueryError("Run IDs must be comma-separated unsigned decimal integers.")
    selected = [int(part) for part in parts]
    if any(rail_id > 4294967295 for rail_id in selected) or len(set(selected)) != len(
        selected
    ):
        raise QueryError("Run IDs must be unique unsigned 32-bit integers.")
    return selected


def validate_filter(cohort, field):
    fields = {
        "gtex": ("tissue",),
        "ccle": ("study", "cell_line", "cancer_type"),
    }
    if field not in fields.get(cohort, ("study", "cell_line")):
        raise QueryError("Choose a filter available for this cohort.")


@dataclass(frozen=True)
class Query:
    q: str
    mode: str = "auto"
    cohort: str = "bulk"
    compare: str = "auto"
    study: str = ""
    tissue: str = ""
    cell_line: str = ""
    study2: str = ""
    tissue2: str = ""
    cell_line2: str = ""
    min_reads: int = 4
    min_runs: int = 1
    rank: str = "balanced"
    site_class: str = "any"
    novel_order: str = "support"
    page: int = 1
    size: int = 25
    pin: str = ""
    transcript: str = ""
    strand: str = ""
    sort: str = ""
    motif: str = "any"
    snaptron: str = "any"
    compare_detected: str = "any"
    min_studies: int = 1
    min_length: int = 1
    max_length: int = MAX_LENGTH
    cancer_type: str = ""
    cancer_type2: str = ""
    rail_ids: str = ""
    rail_ids2: str = ""

    def __post_init__(self):
        for f in fields(self):
            val = getattr(self, f.name)
            if f.name in ("rail_ids", "rail_ids2"):
                parse_rail_ids(val)
                continue
            if f.type is str and (
                not isinstance(val, str) or len(val) > 512 or "\0" in val
            ):
                raise QueryError("Invalid search parameter.")
            if f.type is int and (type(val) is not int or not 1 <= val <= 4294967295):
                raise QueryError(f"Invalid {f.name}. Use a positive integer.")
        if not self.q.strip() or len(self.q) > 160:
            raise QueryError("Enter a gene, transcript or genomic region.")
        if self.cohort not in COHORTS or (
            self.compare not in ("", "auto") and self.compare not in COHORTS
        ):
            raise QueryError("Unknown cohort.")
        if not self.compare and self.rail_ids2:
            raise QueryError("Select a comparison cohort for the second group of runs.")
        if (
            self.rank not in RANKS
            or self.site_class not in ("any", "pairing", "donor", "acceptor", "both")
            or self.novel_order not in ("support", "recurrence", "position")
            or self.mode not in MODES
            or self.strand not in ("", "+", "-", ".")
        ):
            raise QueryError("Invalid rank, mode or strand.")
        if (
            self.motif not in MOTIFS
            or self.snaptron not in SNAPTRON_FLAGS
            or self.compare_detected not in DETECTED
        ):
            raise QueryError("Invalid novel candidate filter.")
        parse_sort(self.sort, SORTS)
        if self.min_length > self.max_length:
            raise QueryError("The minimum length exceeds the maximum length.")
        if self.size > 200 or self.page > 1000000:
            raise QueryError("Page size is limited to 200.")
        if self.pin:
            parse_region(self.pin)

    @classmethod
    def from_params(cls, values):
        params = {}
        for f in fields(cls):
            if f.name in values:
                v = values[f.name]
                if f.name in BLANK_IS_DEFAULT and isinstance(v, str) and not v.strip():
                    continue
                if f.type is int:
                    try:
                        v = int(v)
                    except (TypeError, ValueError):
                        raise QueryError(f"Invalid {f.name}.") from None
                params[f.name] = v
        return cls(**{"q": "", **params})

    def second(self):
        return replace(
            self,
            cohort=self.compare,
            compare="",
            study=self.study2,
            tissue=self.tissue2,
            cell_line=self.cell_line2,
            cancer_type=self.cancer_type2,
            rail_ids=self.rail_ids2,
            rail_ids2="",
        )

    def filters(self):
        options = {
            "study": self.study,
            "tissue": self.tissue,
            "cell_line": self.cell_line,
            "cancer_type": self.cancer_type,
        }
        for field, value in options.items():
            if value:
                validate_filter(self.cohort, field)
        filters = {
            k: list(dict.fromkeys(i.strip() for i in v.split("|") if i.strip()))
            for k, v in options.items()
            if v
        }
        if self.rail_ids:
            filters["rail_ids"] = parse_rail_ids(self.rail_ids)
        return filters

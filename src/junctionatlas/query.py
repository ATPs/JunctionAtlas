"""Public query parameters and 1-based inclusive genomic coordinates."""

from dataclasses import dataclass, fields, replace
from pathlib import Path
import re
import tomllib


class QueryError(ValueError):
    """The request is invalid or exceeds the interactive workload budget."""


class Unavailable(RuntimeError):
    """The selected release cannot safely supply a result."""


class Ambiguous(QueryError):
    def __init__(self, choices):
        super().__init__("Multiple matching genes. Choose a stable gene ID.")
        self.choices = choices


def configuration(path):
    if not path:
        raise Unavailable("Set JUNCTIONATLAS_CONFIG or pass a TOML path.")
    path = Path(path).expanduser().resolve()
    with path.open("rb") as stream:
        cfg = tomllib.load(stream)
    for key in ("raw", "catalog", "gtf", "hgnc", "fai"):
        if key in cfg:
            cfg[key] = str((path.parent / cfg[key]).resolve())
    if not {"catalog", "release", "raw"}.issubset(cfg):
        raise Unavailable("Configuration requires catalog, release and raw.")
    return cfg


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


def bed_interval(lo, hi):
    return (lo - 1, hi)


COHORTS = {"bulk": "srav3h", "smartseq": "srav3h", "ccle": "srav3h", "gtex": "gtexv2"}
MODES = ("auto", "exact", "contained", "overlap")
RANKS = ("balanced", "prevalent", "outside", "recurring", "all")


@dataclass(frozen=True)
class Query:
    q: str
    mode: str = "auto"
    cohort: str = "bulk"
    compare: str = "gtex"
    study: str = ""
    tissue: str = ""
    cell_line: str = ""
    study2: str = ""
    tissue2: str = ""
    cell_line2: str = ""
    min_reads: int = 4
    min_runs: int = 1
    rank: str = "balanced"
    page: int = 1
    size: int = 25
    pin: str = ""
    transcript: str = ""
    strand: str = ""

    def __post_init__(self):
        for f in fields(self):
            val = getattr(self, f.name)
            if f.type is str and (
                not isinstance(val, str) or len(val) > 512 or "\0" in val
            ):
                raise QueryError("Invalid search parameter.")
            if f.type is int and (type(val) is not int or not 1 <= val <= 4294967295):
                raise QueryError(f"Invalid {f.name}. Use a positive integer.")
        if not self.q.strip() or len(self.q) > 160:
            raise QueryError("Enter a gene, transcript or GRCh38 region.")
        if self.cohort not in COHORTS or (self.compare and self.compare not in COHORTS):
            raise QueryError("Unknown human cohort.")
        if (
            self.rank not in RANKS
            or self.mode not in MODES
            or self.strand not in ("", "+", "-", ".")
        ):
            raise QueryError("Invalid rank, mode or strand.")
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
        )

    def filters(self):
        options = {
            "study": self.study,
            "tissue": self.tissue,
            "cell_line": self.cell_line,
        }
        for field, value in options.items():
            if value and ((field == "tissue") != (self.cohort == "gtex")):
                raise QueryError(
                    "GTEx uses tissue filters. Human SRA uses study and cell-line filters."
                )
        return {
            k: list(dict.fromkeys(i.strip() for i in v.split("|") if i.strip()))
            for k, v in options.items()
            if v
        }

"""Retrieve the three published comparison tables and verify their exact bytes."""

from dataclasses import dataclass
import hashlib
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

REPO = "NeuroGenomicsAndInformatics/GWAS-project"
COMMIT = "3515bb22c1cdc4258801726824ae43c62f6473de"
BASE = f"https://raw.githubusercontent.com/{REPO}/{COMMIT}/Input_Files"
# The third and fourth fields form part of the key. Do not infer effect allele.
ID_PATTERN = (
    r"^chr(?P<chrom>[1-9]|1[0-9]|2[0-2]):(?P<pos>[1-9][0-9]*):"
    r"(?P<a>[ACGT]+):(?P<b>[ACGT]+)$"
)


@dataclass(frozen=True)
class Source:
    filename: str
    column: str
    sha256: str

    @property
    def url(self):
        return f"{BASE}/{self.filename}"


SOURCES = {
    "abeta": Source(
        "Abeta42_sub.csv", "Z_AB",
        "e7e8331d9cf1122bc122d40e3e7141c2046af48fbcde97ca24f639f08cee1de3",
    ),
    "ptau": Source(
        "pTau_sub.csv", "Z_pTau",
        "c61524a3370131f6c6cd47b0e4e1f453b979e496c91adf2586eaeaaf844e74a7",
    ),
    "dx": Source(
        "Diagnosis_sub.csv", "Z_Diagnosis",
        "5c315e1ec60ac07aea70b8314cc7d4e39bfe8b329f8277e8e6d25d54d3d9976c",
    ),
}


def read_bytes(folder: Path, source: Source, offline: bool) -> bytes:
    """Check cached files too. Never overwrite a mismatched cache entry."""
    path = folder / source.filename
    cached = path.is_file()
    if cached:
        data = path.read_bytes()
    elif offline:
        raise FileNotFoundError(f"Missing {path}. Run once without --offline.")
    else:
        with urlopen(source.url, timeout=30) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != source.sha256:
        raise ValueError(f"SHA-256 mismatch for {source.filename}. Check the source or cache.")
    if not cached:
        folder.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as out:
            out.write(data)
    return data


def parse(data: bytes, source: Source) -> pd.DataFrame:
    """Return a validated frame indexed by the complete allele-bearing ID."""
    raw = pd.read_csv(BytesIO(data), dtype={"ID": "string"})
    required = ["ID", source.column, "P", "Nominated gene"]
    if list(raw.columns) != required or raw.empty:
        raise ValueError(f"Unexpected schema or empty file in {source.filename}")
    if raw.ID.isna().any() or raw.ID.duplicated().any():
        raise ValueError(f"Missing or duplicate ID in {source.filename}")
    if not raw.ID.str.fullmatch(ID_PATTERN).all():
        raise ValueError(f"Malformed variant ID in {source.filename}")
    fields = raw.ID.str.extract(ID_PATTERN)
    if fields.a.eq(fields.b).any():
        raise ValueError(f"Identical alleles in {source.filename}")
    raw[["chrom", "pos"]] = fields[["chrom", "pos"]].astype("int64")
    raw["snv"] = fields.a.str.len().eq(1) & fields.b.str.len().eq(1)
    raw = raw.rename(columns={source.column: "stat", "Nominated gene": "gene"})
    for col in ["stat", "P"]:
        raw[col] = pd.to_numeric(raw[col], errors="raise")
        if not np.isfinite(raw[col]).all():
            raise ValueError(f"Invalid {col} in {source.filename}")
    if not raw.P.between(0, 1, inclusive="right").all():
        raise ValueError(f"P outside (0, 1] in {source.filename}")
    return raw.set_index("ID").sort_index()


def load_inputs(folder: Path, offline: bool) -> dict[str, pd.DataFrame]:
    return {key: parse(read_bytes(folder, src, offline), src) for key, src in SOURCES.items()}

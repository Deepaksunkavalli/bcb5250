"""Download the pinned Illumina benchmark. No genotypes are written to results."""

from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
import shutil

COMMIT = "84011695b2ff2406c16a335106db6831fb67fdfe"
BASE_URL = f"https://raw.githubusercontent.com/Illumina/hap.py/{COMMIT}/example/happy"
TRUTH = "PG_NA12878_chr21.vcf.gz"
QUERY = "NA12878_chr21.vcf.gz"
BED = "PG_Conf_chr21.bed.gz"
DIGESTS = {
    TRUTH: "a69c13262fbe21c690bf8c3ab33977bd0257c70777a50d6a79bcfac2e88298e7",
    QUERY: "93ba1801c0a65ecf20eaf73e9383636d3fda5a3d013caa9b2037aad25ab3f38e",
    BED: "bc94994a5cac62c2f88c306f2e2c1c8d9d21772438f8494fdd6096c2880ebc87",
}


def verify(path: Path, expected: str):
    digest = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {path.name}")


def prepare(folder: Path, offline=False):
    folder.mkdir(parents=True, exist_ok=True)
    for filename, expected in DIGESTS.items():
        target = folder / filename
        if target.is_file():
            verify(target, expected)
            continue
        if offline:
            raise FileNotFoundError(f"Missing {target}. Run once without --offline.")
        with NamedTemporaryFile(dir=folder, delete=False) as tmp:
            staging = Path(tmp.name)
        try:
            with urlopen(f"{BASE_URL}/{filename}", timeout=60) as source, staging.open("wb") as out:
                shutil.copyfileobj(source, out)
            verify(staging, expected)
            staging.replace(target)
        finally:
            staging.unlink(missing_ok=True)

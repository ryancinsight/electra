"""Registry and source identity checks shared by release and consumer verification."""
import hashlib

REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"


def sha256(path):
    with path.open("rb") as archive:
        return hashlib.file_digest(archive, "sha256").hexdigest()


def check_vcs(vcs, revision, directory, filename):
    if (
        vcs["git"]["sha1"] != revision
        or vcs["git"].get("dirty")
        or vcs["path_in_vcs"] != directory
    ):
        raise ValueError(f"{filename}: unexpected Git revision, path or dirty source")

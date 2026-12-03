"""Exercise the consumer verifier against source, version and archive drift."""
import importlib.util
import io
import json
from pathlib import Path
import sys
import tarfile
from tempfile import TemporaryDirectory
import unittest

scripts = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(scripts))
spec = importlib.util.spec_from_file_location(
    "verify_consumer_packages", scripts / "verify-consumer-packages.py"
)
verifier = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verifier)
REVISION = "a" * 40


class ConsumerPackages(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        self.consumer = {"id": "consumer", "name": "cfd-1d", "version": "0.3.0", "source": verifier.REGISTRY}
        self.provider = {"id": "provider", "name": "electra-network", "version": "0.9.7", "source": verifier.REGISTRY}
        self.metadata = {
            "packages": [self.consumer, self.provider],
            "resolve": {"nodes": [
                {"id": "consumer", "deps": [{"pkg": "provider", "dep_kinds": [{"kind": None}]}]},
                {"id": "provider", "deps": []},
            ]},
        }
        consumer = self.directory / "cfd-1d-0.3.0.crate"
        consumer.write_bytes(b"registered consumer archive")
        prefix = "electra-network-0.9.7"
        provider = self.directory / f"{prefix}.crate"
        self.provider_archive = provider
        identity = json.dumps({
            "git": {"sha1": REVISION}, "path_in_vcs": "crates/electra-network",
        }).encode()
        with tarfile.open(provider, "w:gz") as archive:
            member = tarfile.TarInfo(f"{prefix}/.cargo_vcs_info.json")
            member.size = len(identity)
            archive.addfile(member, io.BytesIO(identity))
        self.lock = {"package": [
            dict(self.consumer, checksum=verifier.sha256(consumer)),
            dict(self.provider, checksum=verifier.sha256(provider)),
        ]}

    def verify(self, version="0.9.7", revision=REVISION):
        return verifier.verify(
            self.metadata, self.lock, "cfd-1d", version, revision, self.directory,
        )

    def test_identifies_both_registry_archives(self):
        self.assertEqual(len(self.verify()), 2)

    def test_rejects_a_source_override(self):
        self.provider["source"] = None
        with self.assertRaisesRegex(ValueError, "expected the crates.io source"):
            self.verify()

    def test_rejects_wrong_version_or_revision(self):
        with self.assertRaisesRegex(ValueError, "expected exactly one direct"):
            self.verify(version="0.9.8")
        with self.assertRaisesRegex(ValueError, "unexpected Git revision"):
            self.verify(revision="b" * 40)

    def test_rejects_changed_archive_before_inspection(self):
        self.provider_archive.write_bytes(b"unexpected archive bytes")
        with self.assertRaisesRegex(ValueError, "archive checksum differs"):
            self.verify()

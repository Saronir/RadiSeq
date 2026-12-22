"""Run the README example from a fresh install, without touching user outputs."""

import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def test_install(executable):
    with tempfile.TemporaryDirectory(prefix="radiseq-example-") as tmp:
        install = Path(tmp)
        shutil.copy2(executable, install / "RadiSeq")
        (install / "radiSeqData").symlink_to(ROOT / "radiSeqData", target_is_directory=True)
        work = install / "example_test"
        work.mkdir()
        for name in (
            "TestParameters.txt",
            "test_fasta.fa",
            "test_sdd.txt",
            "test_sdd2.txt",
            "test_actualDose.txt",
            "test_actualDose2.txt",
        ):
            shutil.copy2(ROOT / "example_test" / name, work)

        env = {key: value for key, value in os.environ.items() if not key.startswith("RADISEQ_")}

        def run(**settings):
            return subprocess.run(
                ["../RadiSeq", "./TestParameters.txt"],
                cwd=work,
                env={**env, **settings},
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=60,
            )

        # A typo in an explicit data directory must never select different profiles.
        bad = run(RADISEQ_DATA_DIR=str(install / "missing"))
        assert bad.returncode and "RADISEQ_DATA_DIR" in bad.stdout, bad.stdout
        assert not (work / "output").exists()

        # Error messages must identify the assignment in a user's file.
        config = work / "TestParameters.txt"
        original = config.read_text()
        config.write_text("# invalid value on line two\ntotal_thread_budget = invalid\n")
        invalid = run()
        assert invalid.returncode and "TestParameters.txt:2: total_thread_budget" in invalid.stdout
        config.write_text(original)

        result = run()
        assert result.returncode == 0, result.stdout
        out = work / "output"
        report = json.loads((out / "simulation_manifest.json").read_text())
        assert report["status"] == "complete" and report["reference_length_policy"] == "exact"
        assert len(report["reads_per_cell"]) == 2
        for cell, count in enumerate(report["reads_per_cell"]):
            assert count > 0 and count % 2 == 0
            for mate in (1, 2):
                with gzip.open(out / f"CELL_{cell}_R{mate}.fastq.gz") as stream:
                    assert sum(1 for _ in stream) == 4 * (count // 2)

        # Samples are disposable here, but a repeated command must protect a real run.
        again = run()
        assert again.returncode and "already contains simulation_manifest.json" in again.stdout
    print("PASS bundled example, data lookup, short-contig mapping and rerun protection")


if __name__ == "__main__":
    test_install(sys.argv[1] if len(sys.argv) > 1 else ROOT / "RadiSeq")

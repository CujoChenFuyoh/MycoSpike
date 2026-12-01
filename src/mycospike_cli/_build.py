"""Package the versioned workflow and its scripts in the wheel.

The checkout is the only maintained source. pip/build call this PEP 517 hook.
"""
from pathlib import Path
import shutil
from setuptools.command.build import build
from setuptools.command.build_py import build_py

ROOT = Path(__file__).resolve().parents[2]


class BuildMycoSpike(build):
    def finalize_options(self):
        # A checkout upgraded in place may still have the previous
        # distribution under build/lib. Never package that old build tree.
        if self.build_base == "build":
            self.build_base = str(Path("build") / "mycospike")
        super().finalize_options()


class BuildWorkflow(build_py):
    def run(self):
        super().run()
        # Editable installs use the root sources via core_root(), not a stale copy.
        if self.editable_mode:
            return
        build_root = Path(self.build_lib).resolve()
        destination = build_root / "mycospike_cli" / "_workflow"
        # This directory contains generated resources only. A previous release's
        # build cache must not put removed workflow entries into a new wheel.
        if destination.is_symlink() or not destination.resolve().is_relative_to(build_root):
            raise RuntimeError("Unsafe workflow build destination: " + str(destination))
        if destination.exists():
            shutil.rmtree(destination)
        names = (ROOT / "src/mycospike_cli/core_files.txt").read_text(encoding="utf-8").splitlines()
        for name in names:
            if not name or name.startswith("#"):
                continue
            source = ROOT / name
            if not source.is_file() or source.is_symlink():
                raise RuntimeError("Missing/unsafe core source: " + name)
            target = destination / name
            target.parent.mkdir(parents=True, exist_ok=True)
            self.copy_file(str(source), str(target))

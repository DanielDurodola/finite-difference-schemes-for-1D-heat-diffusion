"""Run the full experiment suite and record environment metadata."""
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
import json
from pathlib import Path
import platform
import sys

from heat_diffusion.experiments import run_all_experiments


def _package_version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return "not-installed"


if __name__ == "__main__":
    root = Path("results")
    print("[1/2] Running numerical experiments...", flush=True)
    results = run_all_experiments(root)

    metadata = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "python_version": sys.version,
        "platform": platform.platform(),
        "packages": {
            name: _package_version(name)
            for name in ("numpy", "scipy", "pandas", "matplotlib", "pytest")
        },
        "experiments": list(results),
        "timing_note": "Wall-clock measurements are environment-dependent.",
    }
    (root / "data" / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    for name, frame in results.items():
        print(f"  {name}: {len(frame)} records", flush=True)

    print("[2/2] Complete. CSV data and run metadata are ready.", flush=True)
    print("Run `python scripts/generate_figures.py` to regenerate the figures.", flush=True)

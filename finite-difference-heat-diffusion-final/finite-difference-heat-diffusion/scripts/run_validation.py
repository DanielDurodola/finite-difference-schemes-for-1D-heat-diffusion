from pathlib import Path
from heat_diffusion.experiments import run_validation
print(run_validation(Path("results")).to_string(index=False))

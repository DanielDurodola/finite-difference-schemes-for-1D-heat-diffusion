"""Generate all manuscript figures from the existing CSV datasets."""
from pathlib import Path
from heat_diffusion.plotting import generate_figures

if __name__ == "__main__":
    generate_figures(Path("results"))
    print("All figures regenerated in results/figures.")

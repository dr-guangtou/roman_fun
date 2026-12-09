"""Render documentation flowcharts from TikZ sources.

Every ``scripts/flowcharts/<name>.tex`` except ``flowchart_style.tex`` is compiled
with pdflatex inside ``scripts/flowcharts/`` so ``\\input{flowchart_style}`` resolves.
Intermediate PDFs live in a temporary directory and are rendered at 300 dpi to
``figures/flowcharts/<name>.png`` via pdftoppm.

Usage: ``uv run --locked python scripts/build_flowcharts.py [<name> ...]`` (default: all).
"""

import argparse
import subprocess
import tempfile
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
SOURCES = REPOSITORY_ROOT / "scripts" / "flowcharts"
FIGURES = REPOSITORY_ROOT / "figures" / "flowcharts"
STYLE_NAME = "flowchart_style"
RESOLUTION_DPI = 300


def render(name: str, build_folder: Path) -> Path:
    result = subprocess.run(
        [
            "pdflatex",
            "-interaction=nonstopmode",
            "-halt-on-error",
            f"-output-directory={build_folder}",
            f"{name}.tex",
        ],
        cwd=SOURCES,
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        tail = "\n".join(result.stdout.splitlines()[-25:])
        raise RuntimeError(f"pdflatex failed for {name}:\n{tail}")
    FIGURES.mkdir(parents=True, exist_ok=True)
    output_stem = FIGURES / name
    subprocess.run(
        [
            "pdftoppm",
            "-png",
            "-r",
            str(RESOLUTION_DPI),
            "-singlefile",
            str(build_folder / f"{name}.pdf"),
            str(output_stem),
        ],
        check=True,
    )
    return output_stem.with_suffix(".png")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("names", nargs="*", help="Flowchart names (default: all)")
    arguments = parser.parse_args()
    names = arguments.names or sorted(
        path.stem for path in SOURCES.glob("*.tex") if path.stem != STYLE_NAME
    )
    if not names:
        print("No flowchart .tex sources found yet.")
        return
    with tempfile.TemporaryDirectory(prefix="roman_fun_flowcharts_") as folder:
        for name in names:
            print(render(name, Path(folder)))


if __name__ == "__main__":
    main()

"""Plot Montreal pedestrianization projects by implementation year."""

from pathlib import Path
import re

import contextily as cx
import geopandas as gpd
import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "raw" / "projetpietonnisation2017.geojson"
OUTPUT = ROOT / "figures" / "pedestrianization_projects_by_year.png"
YEAR_COLUMN = "ANNEE_IMPLANTATION_1"


def year_sort_key(value: str) -> tuple[int, str]:
    """Sort year labels by their first four-digit year, then by label."""
    match = re.search(r"\d{4}", value)
    return (int(match.group()) if match else float("inf"), value)


def main() -> None:
    """Read the project data and save the colored location map."""
    projects = gpd.read_file(SOURCE)
    projects[YEAR_COLUMN] = (
        projects[YEAR_COLUMN]
        .fillna("Unknown")
        .astype(str)
        .replace("", "Unknown")
    )
    projects = projects.to_crs(epsg=3857)

    categories = sorted(projects[YEAR_COLUMN].unique(), key=year_sort_key)
    projects[YEAR_COLUMN] = projects[YEAR_COLUMN].astype(
        pd.CategoricalDtype(categories=categories, ordered=True)
    )

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    figure, axis = plt.subplots(figsize=(11, 12))
    projects.plot(
        ax=axis,
        column=YEAR_COLUMN,
        categorical=True,
        cmap="turbo",
        markersize=70,
        edgecolor="black",
        linewidth=0.5,
        alpha=0.9,
        legend=True,
        legend_kwds={
            "title": "Implementation year",
            "loc": "center left",
            "bbox_to_anchor": (1.02, 0.5),
            "frameon": True,
        },
    )
    cx.add_basemap(
        axis,
        source=cx.providers.Esri.WorldStreetMap,
        alpha=0.55,
        attribution_size=6,
    )
    axis.set_title(
        "Montreal pedestrianization projects by implementation year",
        fontsize=16,
        pad=14,
    )
    axis.set_axis_off()
    figure.tight_layout()
    figure.savefig(OUTPUT, dpi=300, bbox_inches="tight")
    plt.close(figure)
    print(f"Saved {len(projects)} projects to {OUTPUT}")


if __name__ == "__main__":
    main()

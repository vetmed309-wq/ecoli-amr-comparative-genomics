"""Curate raw AMRFinderPlus TSV outputs into structured CSV tables and a binary matrix."""

from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
META_PATH = REPO_ROOT / "metadata" / "metadata_genomes.csv"
RAW_DIR = REPO_ROOT / "amr_analysis" / "raw_tool_outputs"
RESULTS_DIR = REPO_ROOT / "results"


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(META_PATH)
    host_map = dict(zip(meta["sample_id"], meta["host"]))

    frames = []
    for i in range(1, 11):
        sid = f"EC{i:02d}"
        tsv_path = RAW_DIR / f"{sid}_amrfinder.tsv"
        df = pd.read_csv(tsv_path, sep="\t")
        df = df[df["Type"] == "AMR"].copy()
        df["Sample_ID"] = sid
        df["Host"] = host_map[sid]
        df["Feature_class"] = df["Subtype"].map(
            lambda s: "acquired" if s == "AMR" else "point"
        )
        df["Notes"] = df["Method"].map(
            lambda m: "partial hit" if m == "PARTIALX" else ""
        )
        frames.append(df)

    raw_amr = pd.concat(frames, ignore_index=True)

    curated = raw_amr[
        [
            "Sample_ID",
            "Host",
            "Contig id",
            "Element symbol",
            "Feature_class",
            "Subtype",
            "Class",
            "Subclass",
            "Method",
            "% Coverage of reference",
            "% Identity to reference",
            "Notes",
        ]
    ].rename(
        columns={
            "Contig id": "Contig_id",
            "Element symbol": "Element_symbol",
            "% Coverage of reference": "Coverage",
            "% Identity to reference": "Identity",
        }
    )

    curated.to_csv(RESULTS_DIR / "amr_curated.csv", index=False, float_format="%.2f")

    points = curated[curated["Feature_class"] == "point"].copy()
    points.to_csv(RESULTS_DIR / "point_mutations.csv", index=False, float_format="%.2f")

    acq_complete = curated[
        (curated["Feature_class"] == "acquired") & (curated["Method"] != "PARTIALX")
    ]
    sample_cols = [f"EC{i:02d}" for i in range(1, 11)]
    matrix = (
        pd.crosstab(acq_complete["Element_symbol"], acq_complete["Sample_ID"])
        .reindex(columns=sample_cols, fill_value=0)
        .clip(upper=1)
        .sort_index()
    )
    matrix.index.name = "Element_symbol"
    matrix.to_csv(RESULTS_DIR / "presence_absence_matrix.csv")

    print(f"Curated AMR rows: {len(curated)}")
    print(f"Point mutations:  {len(points)}")
    print(f"Matrix shape:     {matrix.shape[0]} genes x {matrix.shape[1]} isolates")


if __name__ == "__main__":
    main()

"""Generate summary counts, class-grouped matrix, Figure 1, and Figure 2."""

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap

REPO_ROOT = Path(__file__).resolve().parent.parent
META_PATH = REPO_ROOT / "metadata" / "metadata_genomes.csv"
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"

FIGURES_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# Load metadata, curated table, and matrix
meta = pd.read_csv(META_PATH)
cur = pd.read_csv(RESULTS_DIR / "amr_curated.csv")
mat = pd.read_csv(RESULTS_DIR / "presence_absence_matrix.csv", index_col=0)

cols = [f"EC{i:02d}" for i in range(1, 11)]
mat = mat[cols]

# Verify counts table
acq_non_partial = cur[(cur["Feature_class"] == "acquired") & (cur["Method"] != "PARTIALX")]
partial_df = cur[(cur["Feature_class"] == "acquired") & (cur["Method"] == "PARTIALX")]
pts_df = cur[cur["Feature_class"] == "point"]

summary_rows = []
for sid in cols:
    mrow = meta[meta["sample_id"] == sid].iloc[0]
    raw_acq = int((acq_non_partial["Sample_ID"] == sid).sum())
    uniq_acq = int(mat[sid].sum())
    n_partial = int((partial_df["Sample_ID"] == sid).sum())
    n_pts = int((pts_df["Sample_ID"] == sid).sum())
    summary_rows.append(
        {
            "Sample_ID": sid,
            "Group": mrow["group"],
            "Host": mrow["host"],
            "Sample_type": mrow["sample_type"],
            "Raw_acquired_hits": raw_acq,
            "Unique_acquired_genes": uniq_acq,
            "Partial_hits_excluded": n_partial,
            "Point_mutations": n_pts,
        }
    )
summary_df = pd.DataFrame(summary_rows)
summary_df.to_csv(RESULTS_DIR / "acquired_gene_counts_summary.csv", index=False)
print(summary_df.to_string(index=False))

# ==========================================
# FIGURE 1: Bar Chart of Unique Acquired AMR Genes per Isolate
# ==========================================
plt.rcParams["font.family"] = "DejaVu Sans"
fig, ax = plt.subplots(figsize=(10.5, 5.8), dpi=300)

host_colors = {"dog": "#2563EB", "cat": "#7C3AED", "chicken": "#D97706"}
colors = [host_colors[h] for h in summary_df["Host"]]

x = np.arange(len(cols))
bars = ax.bar(
    x,
    summary_df["Unique_acquired_genes"],
    width=0.64,
    color=colors,
    edgecolor="#1E293B",
    linewidth=0.8,
    zorder=3,
)

ax.axvspan(-0.5, 4.5, color="#EFF6FF", alpha=0.55, zorder=1)
ax.axvspan(4.5, 9.5, color="#FFFBEB", alpha=0.55, zorder=1)
ax.axvline(4.5, color="#64748B", linestyle="--", linewidth=1.2, zorder=2)

comp_mean = summary_df[summary_df["Group"] == "Companion"]["Unique_acquired_genes"].mean()
poul_mean = summary_df[summary_df["Group"] == "Poultry"]["Unique_acquired_genes"].mean()
ax.hlines(comp_mean, -0.45, 4.45, colors="#1D4ED8", linestyles=":", linewidth=1.6, zorder=2)
ax.hlines(poul_mean, 4.55, 9.45, colors="#B45309", linestyles=":", linewidth=1.6, zorder=2)

for bar, (_, row) in zip(bars, summary_df.iterrows()):
    h = bar.get_height()
    ax.text(
        bar.get_x() + bar.get_width() / 2,
        h + 0.45,
        f"{int(h)}",
        ha="center",
        va="bottom",
        fontsize=10,
        fontweight="bold",
        color="#0F172A",
        zorder=5,
    )

ax.text(2.0, 23.2, "Companion Animals (n = 5)", ha="center", va="center", fontsize=11, fontweight="bold", color="#1E3A8A")
ax.text(2.0, 21.7, f"Mean = {comp_mean:.1f} genes (dotted line)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#1D4ED8")
ax.text(7.0, 23.2, "Poultry (n = 5)", ha="center", va="center", fontsize=11, fontweight="bold", color="#78350F")
ax.text(7.0, 21.7, f"Mean = {poul_mean:.1f} genes (dotted line)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#B45309")

x_labels = [f"{r['Sample_ID']}\n({r['Host']})" for _, r in summary_df.iterrows()]
ax.set_xticks(x)
ax.set_xticklabels(x_labels, fontsize=9.5, color="#0F172A")
ax.set_ylim(0, 24.5)
ax.set_xlim(-0.55, 9.55)
ax.set_ylabel("Number of Unique Acquired AMR Genes", fontsize=10.5, fontweight="bold", color="#0F172A")
ax.set_xlabel("E. coli Genome Isolate (Host)", fontsize=10.5, fontweight="bold", color="#0F172A", labelpad=8)
ax.set_title(
    "Figure 1. Unique Acquired Antimicrobial Resistance Genes Detected per E. coli Genome",
    fontsize=12.5,
    fontweight="bold",
    color="#0F172A",
    pad=28,
)

ax.yaxis.grid(True, linestyle="-", alpha=0.25, color="#94A3B8", zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

legend_handles = [
    mpatches.Patch(facecolor="#2563EB", edgecolor="#1E293B", label="Dog (EC01–EC03)"),
    mpatches.Patch(facecolor="#7C3AED", edgecolor="#1E293B", label="Cat (EC04–EC05)"),
    mpatches.Patch(facecolor="#D97706", edgecolor="#1E293B", label="Chicken (EC06–EC10)"),
]
ax.legend(
    handles=legend_handles,
    loc="upper center",
    bbox_to_anchor=(0.5, 1.095),
    ncol=3,
    frameon=True,
    facecolor="white",
    edgecolor="#CBD5E1",
    fontsize=9,
)

fig.text(
    0.5,
    0.012,
    "Note: Counts represent unique acquired AMR gene symbols per genome (AMRFinderPlus v4.2.7, DB 2026-05-15.1).\n"
    "Partial hits (PARTIALX: blaTEM in EC03, catB3 in EC04), intra-genome duplicate copies, point mutations, and biocide/stress genes are excluded.",
    ha="center",
    va="bottom",
    fontsize=8,
    color="#475569",
    style="italic",
)

plt.tight_layout(rect=[0, 0.06, 1, 0.98])
plt.savefig(FIGURES_DIR / "figure1_amr_genes_per_isolate.png", dpi=300)
plt.close()
print("Saved", FIGURES_DIR / "figure1_amr_genes_per_isolate.png")

# ==========================================
# FIGURE 2: Presence/Absence Heatmap (47 genes x 10 genomes, grouped by gene class)
# ==========================================
class_map = {
    "blaCTX-M-55": "Beta-lactam", "blaCTX-M-15": "Beta-lactam", "blaCTX-M-27": "Beta-lactam",
    "blaNDM-5": "Beta-lactam", "blaKPC-2": "Beta-lactam", "blaOXA-484": "Beta-lactam",
    "blaCMY-2": "Beta-lactam", "blaCMY-145": "Beta-lactam", "blaOXA-1": "Beta-lactam",
    "blaSHV-11": "Beta-lactam", "blaTEM-1": "Beta-lactam", "blaTEM-176": "Beta-lactam",
    "blaTEM-215": "Beta-lactam", "blaTEM": "Beta-lactam",
    "aph(3'')-Ib": "Aminoglycoside", "aph(6)-Id": "Aminoglycoside", "aph(3')-Ia": "Aminoglycoside",
    "aadA1": "Aminoglycoside", "aadA2": "Aminoglycoside", "aadA5": "Aminoglycoside",
    "aac(3)-IId": "Aminoglycoside", "aac(3)-IIe": "Aminoglycoside", "aac(3)-VIa": "Aminoglycoside",
    "aac(6')-Ib-cr5": "Aminoglycoside*", "rmtB1": "Aminoglycoside",
    "tet(A)": "Tetracycline", "tet(B)": "Tetracycline", "tet(X4)": "Tetracycline",
    "sul2": "Sulfonamide", "sul1": "Sulfonamide", "sul3": "Sulfonamide",
    "dfrA14": "Trimethoprim", "dfrA12": "Trimethoprim", "dfrA17": "Trimethoprim", "dfrA5": "Trimethoprim",
    "floR": "Phenicol", "cmlA1": "Phenicol",
    "mph(A)": "Macrolide", "mrx(A)": "Macrolide", "erm(B)": "Macrolide", "estX-3": "Macrolide", "estT": "Macrolide",
    "qnrS1": "Quinolone",
    "mcr-1.1": "Others", "ble": "Others", "fosA4": "Others", "fosA7.5": "Others",
}


def norm_class(c: str) -> str:
    return c.replace("*", "")


class_order = [
    "Beta-lactam", "Aminoglycoside", "Tetracycline", "Sulfonamide",
    "Trimethoprim", "Phenicol", "Macrolide", "Quinolone", "Others",
]

assert set(mat.index) == set(class_map.keys()), f"Mismatch: {set(mat.index) ^ set(class_map.keys())}"

row_info = []
for g in mat.index:
    c_norm = norm_class(class_map[g])
    prev = int(mat.loc[g].sum())
    row_info.append({"gene": g, "class": c_norm, "class_idx": class_order.index(c_norm), "prev": prev})
row_df = pd.DataFrame(row_info).sort_values(["class_idx", "prev", "gene"], ascending=[True, False, True])

mat_grouped = mat.loc[row_df["gene"]].copy()
mat_grouped.insert(0, "Drug_Class", row_df["class"].values)
mat_grouped.to_csv(RESULTS_DIR / "presence_absence_matrix_grouped.csv")

data_arr = mat_grouped[cols].values.astype(int)
n_genes, n_samples = data_arr.shape

fig = plt.figure(figsize=(11.5, 13.5), dpi=300)
gs = fig.add_gridspec(2, 2, height_ratios=[0.55, 16], width_ratios=[0.45, 10], hspace=0.03, wspace=0.04)

ax_top = fig.add_subplot(gs[0, 1])
ax_cls = fig.add_subplot(gs[1, 0])
ax_hm = fig.add_subplot(gs[1, 1])

host_codes = [0, 0, 0, 1, 1, 2, 2, 2, 2, 2]
cmap_host = ListedColormap(["#2563EB", "#7C3AED", "#D97706"])
ax_top.imshow([host_codes], aspect="auto", cmap=cmap_host, vmin=0, vmax=2)
ax_top.set_xticks([])
ax_top.set_yticks([])
for spine in ax_top.spines.values():
    spine.set_visible(False)
for j, sid in enumerate(cols):
    hname = summary_df.loc[summary_df["Sample_ID"] == sid, "Host"].values[0]
    ax_top.text(j, 0, f"{sid}\n({hname})", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
ax_top.axvline(4.5, color="white", linewidth=3)
ax_top.text(2.0, -0.82, "Companion Animals (n = 5)", ha="center", va="bottom", fontsize=10.5, fontweight="bold", color="#1E3A8A")
ax_top.text(7.0, -0.82, "Poultry (n = 5)", ha="center", va="bottom", fontsize=10.5, fontweight="bold", color="#78350F")

cmap_bin = ListedColormap(["#F1F5F9", "#0F4C81"])
ax_hm.imshow(data_arr, aspect="auto", cmap=cmap_bin, vmin=0, vmax=1, interpolation="nearest")

ax_hm.set_xticks(np.arange(-0.5, n_samples, 1), minor=True)
ax_hm.set_yticks(np.arange(-0.5, n_genes, 1), minor=True)
ax_hm.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
ax_hm.tick_params(which="minor", bottom=False, left=False)
ax_hm.axvline(4.5, color="#0F172A", linewidth=2.2, zorder=5)

class_colors = {
    "Beta-lactam": "#DC2626",
    "Aminoglycoside": "#0284C7",
    "Tetracycline": "#059669",
    "Sulfonamide": "#7C3AED",
    "Trimethoprim": "#DB2777",
    "Phenicol": "#D97706",
    "Macrolide": "#0D9488",
    "Quinolone": "#4F46E5",
    "Others": "#475569",
}

classes_seq = list(row_df["class"].values)
cls_codes = [class_order.index(c) for c in classes_seq]
cmap_cls = ListedColormap([class_colors[c] for c in class_order])
ax_cls.imshow(np.array(cls_codes).reshape(-1, 1), aspect="auto", cmap=cmap_cls, vmin=0, vmax=len(class_order) - 1, interpolation="nearest")
ax_cls.set_xticks([])
ax_cls.set_yticks([])
for spine in ax_cls.spines.values():
    spine.set_visible(False)

start_idx = 0
for idx in range(1, n_genes + 1):
    if idx == n_genes or classes_seq[idx] != classes_seq[start_idx]:
        cname = classes_seq[start_idx]
        mid_y = (start_idx + idx - 1) / 2.0
        ax_cls.text(-0.75, mid_y, f"{cname} ({idx - start_idx})", ha="right", va="center", fontsize=8.5, fontweight="bold", color=class_colors[cname])
        if idx < n_genes:
            ax_hm.axhline(idx - 0.5, color="#334155", linewidth=1.3, zorder=4)
            ax_cls.axhline(idx - 0.5, color="white", linewidth=1.5, zorder=4)
        start_idx = idx

ax_hm.yaxis.tick_right()
ax_hm.set_yticks(np.arange(n_genes))
gene_labels = [f"{g}*" if g == "aac(6')-Ib-cr5" else (f"{g}†" if g == "erm(B)" else g) for g in row_df["gene"]]
ax_hm.set_yticklabels(gene_labels, fontsize=8.5, fontstyle="italic", color="#0F172A")
ax_hm.tick_params(axis="y", length=0, pad=5)

ax_hm.set_xticks(np.arange(n_samples))
ax_hm.set_xticklabels([f"{sid}\n({int(mat[sid].sum())})" for sid in cols], fontsize=9, fontweight="bold", color="#0F172A")
ax_hm.tick_params(axis="x", length=0, pad=5)
ax_hm.set_xlabel("E. coli Isolate (Unique Acquired AMR Gene Count)", fontsize=10, fontweight="bold", color="#0F172A", labelpad=8)

for spine in ax_hm.spines.values():
    spine.set_edgecolor("#CBD5E1")

fig.suptitle(
    "Figure 2. Presence/Absence of 47 Acquired AMR Genes Across Companion Animal and Poultry E. coli Genomes",
    fontsize=12.5,
    fontweight="bold",
    color="#0F172A",
    y=0.975,
)

p_pres = mpatches.Patch(facecolor="#0F4C81", edgecolor="#334155", label="Present (1)")
p_abs = mpatches.Patch(facecolor="#F1F5F9", edgecolor="#CBD5E1", label="Absent (0)")
fig.legend(
    handles=[p_pres, p_abs],
    loc="upper center",
    bbox_to_anchor=(0.50, 0.948),
    ncol=2,
    frameon=True,
    facecolor="white",
    edgecolor="#CBD5E1",
    fontsize=9,
)

fig.text(
    0.5,
    0.012,
    "Note: Binary presence/absence (1 = detected, 0 = not detected) from AMRFinderPlus v4.2.7 (DB 2026-05-15.1), grouped by AMR class.\n"
    "Partial hits (PARTIALX: blaTEM in EC03, catB3 in EC04), point mutations, and biocide/stress genes are excluded.\n"
    "*aac(6')-Ib-cr5 confers aminoglycoside/quinolone resistance; †erm(B) confers MLS resistance; Others = mcr-1.1 (colistin), ble (bleomycin), fosA4/fosA7.5 (fosfomycin).",
    ha="center",
    va="bottom",
    fontsize=7.5,
    color="#475569",
    style="italic",
)

plt.subplots_adjust(left=0.16, right=0.84, top=0.885, bottom=0.095)
plt.savefig(FIGURES_DIR / "figure2_amr_heatmap.png", dpi=300)
plt.close()
print("Saved", FIGURES_DIR / "figure2_amr_heatmap.png")

#!/usr/bin/env python3
"""Create exploratory plots and a spike-in-normalised index from mapping counts."""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
ABUNDANCE = RESULTS / "abundance"
PLOTS = RESULTS / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)

counts = pd.read_csv(ABUNDANCE / "species_abundance.tsv", sep="\t")
spike = pd.read_csv(ABUNDANCE / "spikein_summary.tsv", sep="\t")
metadata = pd.read_csv(ROOT / "metadata" / "samplesheet.csv")[["sample_id", "condition"]]
metadata = metadata.rename(columns={"sample_id": "sample", "condition": "group"})
counts = counts.merge(metadata, on="sample", how="left", validate="one_to_one")
spike = spike.merge(metadata, on="sample", how="left", validate="one_to_one")

microbes = ["Microbe_A", "Microbe_B", "Microbe_C"]

# A within-sample share of independently mapped alignment records. Because each
# reference is mapped independently, these are not mutually exclusive taxonomic
# assignments and should be interpreted as a descriptive index only.
row_totals = counts[microbes].sum(axis=1).replace(0, pd.NA)
shares = counts[microbes].div(row_totals, axis=0).fillna(0) * 100
fig, ax = plt.subplots(figsize=(9, 5.5))
shares.index = counts["sample"]
shares.plot(kind="bar", stacked=True, ax=ax)
ax.set_title("Share of microbial-reference mapped alignments")
ax.set_ylabel("Share of mapped alignment records (%)")
ax.set_xlabel("Sample")
ax.legend(title="Reference", frameon=False)
ax.tick_params(axis="x", rotation=0)
fig.tight_layout()
fig.savefig(PLOTS / "relative_abundance.png", dpi=220)
plt.close(fig)

# Group means are descriptive only (two samples per group; no inferential test).
long = counts.melt(id_vars=["sample", "group"], value_vars=microbes,
                   var_name="Reference", value_name="Mapped_alignment_records")
group_means = long.groupby(["group", "Reference"], as_index=False)["Mapped_alignment_records"].mean()
pivot = group_means.pivot(index="Reference", columns="group", values="Mapped_alignment_records").reindex(microbes)
fig, ax = plt.subplots(figsize=(8, 5))
pivot.plot(kind="bar", ax=ax)
ax.set_title("Case vs Control: mean mapped alignment records")
ax.set_ylabel("Mean mapped alignment records per sample")
ax.set_xlabel("Toy microbial reference")
ax.legend(title="Group", frameon=False)
ax.tick_params(axis="x", rotation=0)
fig.tight_layout()
fig.savefig(PLOTS / "case_vs_control.png", dpi=220)
plt.close(fig)

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.bar(spike["sample"], spike["SpikeIn_Y"])
ax.set_title("Spike-in mapped alignment records")
ax.set_ylabel("Mapped alignment records")
ax.set_xlabel("Sample")
fig.tight_layout()
fig.savefig(PLOTS / "spikein_counts.png", dpi=220)
plt.close(fig)

# Descriptive spike-in normalisation: microbial alignments per 1,000 spike-in
# alignments. This is not an absolute abundance estimate; zero spike-in yields NA.
normalised = counts[["sample", "group"] + microbes].merge(
    spike[["sample", "SpikeIn_Y"]], on="sample", validate="one_to_one")
for microbe in microbes:
    normalised[f"{microbe}_per_1000_spikein"] = (
        normalised[microbe] / normalised["SpikeIn_Y"] * 1000
    ).where(normalised["SpikeIn_Y"] > 0).round(2)
normalised[["sample", "group", "SpikeIn_Y"] +
           [f"{m}_per_1000_spikein" for m in microbes]].to_csv(
    ABUNDANCE / "spikein_normalised_index.tsv", sep="\t", index=False, na_rep="NA")
print(f"Plots written to {PLOTS}")
print(f"Spike-in-normalised index written to {ABUNDANCE / 'spikein_normalised_index.tsv'}")

"""Run from the project root with the featureCounts table and thread count."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.metrics import pairwise_distances
from sklearn.preprocessing import StandardScaler

if len(sys.argv) != 3:
    raise SystemExit("Usage: python pipeline/differential_expression.py star_counts.tsv 4")
threads = int(sys.argv[2])
if threads < 1:
    raise ValueError("Provide at least one thread.")

# Keep the gene IDs and one count column per read group.
counts_df = pd.read_csv(sys.argv[1], sep="\t", comment="#")
star_cols = [c for c in counts_df if c.startswith("dedup/star.bam:")]
counts_subset = counts_df[["Geneid"] + star_cols].copy()
sample_cols = [c.split(":", 1)[1] for c in star_cols]
counts_subset.columns = ["Geneid"] + sample_cols
if len(set(sample_cols)) != 96 or len(sample_cols) != 96:
    raise ValueError("Expected 96 distinct dedup/star.bam: read groups. Check the manifest.")
if counts_subset.Geneid.isna().any() or counts_subset.Geneid.duplicated().any():
    raise ValueError("Missing or duplicated gene IDs.")
counts_numeric = counts_subset[sample_cols]
if not all(pd.api.types.is_integer_dtype(t) for t in counts_numeric.dtypes) or (counts_numeric < 0).any().any():
    raise ValueError("Expected nonnegative integer fragment counts.")

# Apply filters across all libraries before selecting a comparison.
counts_subset["total_counts"] = counts_numeric.sum(axis=1)
counts_summary = counts_subset.loc[counts_subset["total_counts"] >= 10]
positive_counts_mask = counts_numeric.loc[counts_summary.index] > 0
n_positive_samples = positive_counts_mask.sum(axis=1)
genes_to_remove = n_positive_samples[n_positive_samples <= 6].index
counts_filt = counts_summary.drop(index=genes_to_remove).sort_values("Geneid")
counts_m = counts_filt.drop(columns="total_counts").set_index("Geneid")
print("Filtered genes and libraries", counts_m.shape)

# Preserve the original IDs, including any sequencing suffixes.
sample_ids = list(counts_m.columns)
metadata = pd.DataFrame({"sample_id": sample_ids})
parts = metadata["sample_id"].str.extract(
    r"^(?P<age>\d+dpf)-(?P<genotype>AB|fmr1)-(?P<treatment>C|V)-(?P<bio_rep>\d+)"
)
metadata = pd.concat([metadata, parts], axis=1).set_index("sample_id")
groups = metadata.groupby(["age", "genotype", "treatment"]).size()
if len(groups) != 16 or not groups.eq(6).all() or set(metadata.age) != {"1dpf","2dpf","3dpf","5dpf"}:
    raise ValueError(f"Check sample labels. Expected six libraries per group.\n{groups}")

# Compare samples using Euclidean distances between raw count profiles.
X = counts_m.to_numpy().T
sample_names = counts_m.columns.tolist()
D = pairwise_distances(X, metric="euclidean")
dists_df = pd.DataFrame(D, index=sample_names, columns=sample_names)
g = sns.clustermap(dists_df, cmap="viridis", method="average",
                   z_score=None, standard_scale=None, figsize=(8, 8))
g.savefig("heatmap.png", dpi=300)
plt.close(g.fig)

# Log-transform and standardize each gene for exploratory PCA only.
X = np.log10(counts_m.to_numpy() + 1.0).T
scaler = StandardScaler(with_mean=True, with_std=True)
X_scaled = scaler.fit_transform(X)
pca = PCA(n_components=10, random_state=0)
scores = pca.fit_transform(X_scaled)
scores_df = pd.DataFrame(scores[:, :2], index=sample_names, columns=["PC1", "PC2"]).join(metadata)
plt.figure(figsize=(7, 6))
sns.scatterplot(data=scores_df, x="PC1", y="PC2", hue="age", style="genotype", s=100)
plt.xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.2%})")
plt.ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.2%})")
plt.title("PCA of Zebrafish Gene Expression")
plt.tight_layout()
plt.savefig("PCA.png", dpi=300)
plt.close()

# Hold age and genotype constant. Give PyDESeq2 raw integer counts.
metadata_bio = metadata.loc[(metadata["age"] == "5dpf") & (metadata["genotype"] == "fmr1")].copy()
counts_bio = counts_m[metadata_bio.index].astype(int)
print(metadata_bio)

from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

inference = DefaultInference(n_cpus=threads)
dds = DeseqDataSet(counts=counts_bio.T, metadata=metadata_bio,
                   design_factors="treatment", refit_cooks=True, inference=inference)
dds.deseq2()
# Positive log2 fold changes indicate higher expression with cortisol.
stat_res = DeseqStats(dds, contrast=["treatment", "C", "V"], inference=inference)
stat_res.summary()
summary = stat_res.results_df.copy()
summary["gene_id"] = summary.index
summary = summary.reset_index(drop=True)

# Use identical thresholds for the volcano plot and exported gene list.
x = summary["log2FoldChange"].to_numpy()
y = -np.log10(summary["padj"].clip(lower=np.finfo(float).tiny).to_numpy())
sig = (summary["padj"] < 0.05) & (summary["log2FoldChange"].abs() >= 1)
plt.figure(figsize=(6, 4))
plt.axhline(-np.log10(0.05), color="red", linestyle="--", linewidth=1)
for cutoff in [-1, 1]:
    plt.axvline(cutoff, color="gray", linestyle="--", linewidth=1)
plt.scatter(x[~sig], y[~sig], s=3, color="steelblue", alpha=0.7, label="NS")
plt.scatter(x[sig], y[sig], s=6, color="tomato", alpha=0.8, label="DE (padj<0.05 & |LFC|≥1)")
plt.legend(frameon=False)
plt.xlabel("log2FoldChange")
plt.ylabel("-log10(padj)")
plt.title("5 dpf fmr1: Cortisol vs Vehicle")
plt.tight_layout()
plt.savefig("volcano.png", dpi=300)
plt.close()
degs = summary.loc[sig, ["gene_id", "log2FoldChange", "padj"]].sort_values("padj")
degs.to_csv("DEGs_5dpf_fmr1_cortisol_vs_vehicle.csv", index=False)
print("Significant genes", len(degs))

# Visualize the 12 samples after variance stabilization.
dds.vst()
X = dds.layers["vst_counts"]
pca = PCA(n_components=5, random_state=0)
scores = pca.fit_transform(X)
scores_df = pd.DataFrame(scores[:, :2], index=dds.obs_names, columns=["PC1", "PC2"])
scores_df = scores_df.join(metadata_bio[["treatment", "bio_rep"]])
plt.figure(figsize=(7, 6))
sns.scatterplot(data=scores_df, x="PC1", y="PC2", hue="treatment", style="bio_rep", s=80)
plt.legend(bbox_to_anchor=(1.02, 1), loc="upper left")
plt.title("PCA: 5 dpf fmr1 Cortisol vs Vehicle")
plt.tight_layout()
plt.savefig("PCA_VST.png", dpi=300)
plt.close()

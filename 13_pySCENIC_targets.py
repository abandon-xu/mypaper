# 13  pySCENIC 靶基因提取
# %% 在 R2_Analysis 目录下运行。使用 D:/conda/envs/pyscenic/python.exe，按 # %% 单元依次执行
from pathlib import Path
import pandas as pd
import numpy as np

Path("results/SCENIC").mkdir(parents=True, exist_ok=True)
data = Path("D:/conda/envs/pyscenic/data")
import h5py
import ast


# %% 2.1  读取原始 loom 文件中的细胞条码、基因、AUC 和调控子成员
# 用 h5py 只读打开，不重新推断网络。行是基因，列是细胞。
with h5py.File(data / "sce_SCENIC.loom", "r") as loom:
    genes = loom["row_attrs/Gene"].asstr()[:]
    cells = loom["col_attrs/CellID"].asstr()[:]
    auc = pd.DataFrame.from_records(loom["col_attrs/RegulonsAUC"][:])
    members = pd.DataFrame.from_records(loom["row_attrs/Regulons"][:])

auc.index = cells
members.index = genes
print(auc.shape, members.shape)
print(members.columns)
assert auc.index.is_unique and members.index.is_unique
assert auc.columns.equals(members.columns)

# %% 2.2  逐条码复核 第 12 步导出的 AUC
previous = pd.read_csv("results/SCENIC/P1_cell_AUC.csv", index_col="cell", float_precision="round_trip")
assert previous.index.is_unique and len(previous) == 947
assert set(previous.columns) == set(auc.columns)
current = auc.loc[previous.index, previous.columns]
error = np.max(np.abs(previous.to_numpy() - current.to_numpy()))
print("Largest absolute discrepancy in AUC", error)
assert error < 1e-12

# %% 2.3  把行列矩阵转换为 regulon 和基因的长表
long = members.rename_axis("gene").reset_index().melt(
    id_vars="gene", var_name="regulon", value_name="member")
targets = long.loc[long["member"] > 0, ["regulon", "gene"]].copy()
targets["TF"] = targets["regulon"].str.slice(stop=-3)
targets["is_TF_itself"] = targets["gene"] == targets["TF"]
print(targets.groupby("regulon").size())
print(targets.loc[targets["is_TF_itself"]])

# %% 2.4  独立读取 cisTarget 文件，展开每个 motif 对应的带权基因对
# 第 2 行是字段名，第 3 行是 TF、MotifID 两列的补充表头。
motif = pd.read_csv(data / "sce.regulons.csv", header=1, skiprows=[2])
motif = motif.rename(columns={"Unnamed: 0": "TF", "Unnamed: 1": "motif"})
motif["regulon"] = motif["TF"] + np.where(motif["Context"].str.contains("'activating'"), "(+)", "(-)")
motif["pairs"] = motif["TargetGenes"].map(ast.literal_eval)
motif = motif.explode("pairs", ignore_index=True)
motif["gene"] = motif["pairs"].str[0]
motif["weight"] = motif["pairs"].str[1]
motif = motif[["regulon", "TF", "gene", "motif", "weight", "NES", "Annotation", "Context"]]
print(motif.head())
motif.to_csv("results/SCENIC/P2_motif_evidence.csv", index=False, encoding="utf-8-sig")

# %% 2.5  比较两个文件的成员，多个 motif 命中的同一基因只计一次
pairs = motif[["regulon", "gene"]].drop_duplicates()
compare = targets.merge(pairs, on=["regulon", "gene"], how="outer", indicator=True)
print(compare["_merge"].value_counts())
assert compare["_merge"].eq("both").all()
targets = targets.sort_values(["regulon", "gene"])
targets.to_csv("results/SCENIC/P2_members.csv", index=False)
# 原始成员保留，自身出现在成员表中的 TF 不单独当作自己的下游靶基因。
downstream = targets.loc[~targets["is_TF_itself"], ["regulon", "TF", "gene"]]
downstream.to_csv("results/SCENIC/P2_targets.csv", index=False)
counts = targets.groupby("regulon").agg(members=("gene", "size"), self_hits=("is_TF_itself", "sum"))
counts["candidate_targets"] = counts["members"] - counts["self_hits"]
print(counts)
counts.to_csv("results/SCENIC/P2_sizes.csv")
fli = set(downstream.loc[downstream.TF == "FLI1", "gene"])
tfe = set(downstream.loc[downstream.TF == "TFE3", "gene"])
print("TFE3", sorted(tfe), "Shared with FLI1", sorted(fli & tfe))

# %% 2.6  记录原网络输入基因和排名库覆盖范围，供第 14 步使用
ranking = data / "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
import pyarrow as pa
with pa.memory_map(str(ranking), "r") as src:
    columns = pa.ipc.open_file(src).schema.names

coverage = pd.DataFrame({"gene": genes})
coverage["in_ranking"] = coverage["gene"].isin(columns)
coverage.to_csv("results/SCENIC/P2_gene_coverage.csv", index=False)

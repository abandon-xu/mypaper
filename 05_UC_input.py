# 05  UC 单细胞数据准备
# %% 先打开 R2_Analysis 文件夹。在 Python 编辑器中可按 # %% 分段运行。
# 使用本机 D:/conda/envs/pyscenic/python.exe。原始文件只读。
from pathlib import Path
import gzip
import pandas as pd
import numpy as np
import h5py
from scipy import sparse
from scipy.io import mmwrite
from operator import itemgetter

root = Path("E:/UPU/data2")
out = Path("results/UC")
out.mkdir(parents=True, exist_ok=True)

# %% 1. SCP259。保留作者标注的 UC 髓系细胞，先不单独抽取 DC1。
meta = pd.read_csv(root / "meta.tsv", sep="\t", dtype=str)
ids = (root / "Imm.barcodes2.tsv").read_text().splitlines()
genes = (root / "Imm.genes.tsv").read_text().splitlines()
assert meta.NAME.is_unique and len(meta) == len(ids) and set(meta.NAME) == set(ids)
keep = ["CD69- Mast", "CD69+ Mast", "Macrophages", "Cycling Monocytes",
        "Inflammatory Monocytes", "DC2", "DC1"]
sc = meta[meta.Health.isin(["Inflamed", "Non-inflamed"]) & meta.Cluster.isin(keep)].copy()
print(pd.crosstab(sc.Cluster, sc.Health))
assert (sc.Cluster == "DC1").sum() == 294

# %% 2. 数据较大，每次读一个基因。表达矩阵列顺序与注释逐一匹配。
with gzip.open(root / "exprMatrix.tsv.gz", "rb") as f:
    header = f.readline().rstrip(b"\r\n").decode().split("\t")
    if len(header) == len(ids) + 1:
        header = header[1:]
    assert len(header) == len(ids) and set(header) == set(ids)
    wanted = set(sc.NAME)
    idx = [i for i, cell in enumerate(header) if cell in wanted]
    select = itemgetter(*idx)
    sc = sc.set_index("NAME").loc[list(select(header))]
    valid = set(genes)
    names = []
    counts = []
    for row in f:
        gene, values = row.rstrip(b"\r\n").split(b"\t", 1)
        gene = gene.decode()
        if gene not in valid:
            gene = gene.split("|")[-1]
        vals = values.split(b"\t")
        assert len(vals) == len(ids) and gene in valid
        names.append(gene)
        x = np.array(select(vals), dtype=np.float64)
        assert (x >= 0).all() and (x == np.floor(x)).all()
        counts.append(sparse.csr_matrix(x.astype(np.int32)))
        if len(names) % 5000 == 0:
            print(len(names), flush=True)

# %% 3. 恢复原基因顺序，核对每个细胞的总 UMI 和检出基因数。
assert len(names) == len(genes) and set(names) == set(genes)
mat = sparse.vstack(counts, format="csr")
mat = mat[pd.Index(names).get_indexer(genes), :]
assert np.array_equal(mat.sum(axis=0).A1, sc.nUMI.astype(int))
assert np.array_equal(mat.getnnz(axis=0), sc.nGene.astype(int))
print(mat.shape)
mmwrite(str(out / "SCP259.mtx"), mat)
pd.Series(genes).to_csv(out / "SCP259_genes.txt", index=False, header=False)
sc = sc.reset_index().rename(columns={"NAME":"cell", "Cluster":"author", "Health":"condition"})
sc[["cell","author","condition"]].to_csv(out / "SCP259_meta.csv", index=False)

# %% 4. TAURUS。读取作者给出的细胞注释和原始计数。
with h5py.File(root / "myeloid_final.h5ad", "r") as f:
    obs = pd.DataFrame({"cell": f["obs/_index"].asstr()[:]})
    for key in ["Disease", "Treatment", "Ileum_vs_Colon", "final_analysis", "Inflammation"]:
        codes = f["obs"][key]["codes"][:]
        labels = f["obs"][key]["categories"].asstr()[:]
        obs[key] = pd.Categorical.from_codes(codes, labels)
    genes = f["var/_index"].asstr()[:]
    x = f["X"]
    assert x.attrs["encoding-type"] == "csr_matrix"
    mat = sparse.csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]), shape=x.attrs["shape"])
    totals = f["obs/total_counts"][:]
    assert np.array_equal(mat.sum(axis=1).A1, totals)

# %% 5. 仅保留治疗前的 UC 结肠与直肠细胞，转为基因 × 细胞。
ta = obs[(obs.Disease == "UC") & (obs.Treatment == "Pre") &
         obs.Ileum_vs_Colon.isin(["Colon", "Rectum"])].copy()
mat = mat[ta.index, :].T
ta = ta.rename(columns={"final_analysis":"author", "Inflammation":"condition"})
print(pd.crosstab(ta.author, ta.condition))
assert (ta.author == "XCR1pos DC").sum() == 254 and ta.cell.is_unique
assert (mat.data >= 0).all() and (mat.data == np.floor(mat.data)).all()
mmwrite(str(out / "TAURUS.mtx"), mat.astype(np.int32))
pd.Series(genes).to_csv(out / "TAURUS_genes.txt", index=False, header=False)
ta[["cell","author","condition"]].to_csv(out / "TAURUS_meta.csv", index=False)

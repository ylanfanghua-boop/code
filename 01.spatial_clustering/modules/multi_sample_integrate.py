# -*- coding: utf-8 -*-
import sys
import os
#os.environ["OPENBLAS_NUM_THREADS"] = "1"
#os.environ["MKL_NUM_THREADS"] = "1"
#os.environ["NUMEXPR_NUM_THREADS"] = "1"
#os.environ["OMP_NUM_THREADS"] = "1"
# 获取当前脚本的文件目录路径
current_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(current_dir)
sys.path.append(os.path.dirname(current_dir))
import scanpy as sc
import anndata
import pandas as pd
import numpy as np
import math
import matplotlib.pyplot as plt
from Anndata_analysis import Anndata_analysis
import utils
import argparse
import re
from scanpy.plotting._dotplot import DotPlot

class multi_h5ad_analysis(Anndata_analysis):
    """
    用于合并多个 h5ad 文件，进行整合、降维、聚类和差异分析
    """
    def __init__(self, adata, cfg, od, sample, case_samples, control_samples, batch_key=None):
        """
        h5ad_files: anndata对象
        cfg_dict: 配置文件文本路径
        od: 输出目录
        group_name：组名前缀,例如G1
        case_samples：实验组样本名列表 
        control_samples：对照组样本名列表 
        batch_key: 如果使用 Harmony, 指定 batch 信息的列名
        """
        self.case_samples = case_samples
        self.control_samples = control_samples
        self.batch_key = batch_key
        # 初始化父类时，adata 暂时为 None
        super().__init__(adata = adata, cfg = cfg, od = od, sample = sample)

    @staticmethod
    def _single_sample_id(adata, path=None):
        """
        取单个 h5ad 的样本名（用于 batch 列、细胞 ID 后缀、uns['spatial'] 的键）。

        以 orig.ident 中**实际出现**的取值优先：
        orig.ident 是分类变量时 `.cat.categories[0]` 可能是“没有细胞使用的类别”
        （例如文件被 subset 过、或 categories 里残留了旧样本名），与 obs 里的真实值不一致，
        会导致 batch/空间键与 -g 里的样本名对不上。
        同时把异常（多取值、全部为 NaN）打印出来，便于提前发现数据本身的问题。
        """
        col = adata.obs['orig.ident']
        values = [s for s in col.astype(str).unique().tolist()
                  if s.lower() not in ('nan', 'none', '')]
        n_nan = int(col.isna().sum())
        if n_nan:
            utils.print_with_time(
                "[WARNING] {} 的 orig.ident 有 {} 个细胞为空值(NaN)，"
                "这些细胞在后续分组/空间图里会被跳过".format(path or "<h5ad>", n_nan))
        if len(values) == 1:
            return values[0]
        if len(values) > 1:
            utils.print_with_time(
                "[WARNING] {} 的 orig.ident 有多个取值 {}，样本名取 {}；"
                "多样本合并要求每个 h5ad 只含一个样本，请检查该文件".format(
                    path or "<h5ad>", values, values[0]))
            return values[0]
        # 全部为 NaN：退回分类变量的第一个类别（原逻辑）
        utils.print_with_time(
            "[WARNING] {} 的 orig.ident 全为空值(NaN)，样本名退回 categories[0]；"
            "空间图/分组都会对不上，请检查该 h5ad".format(path or "<h5ad>"))
        try:
            return str(col.cat.categories[0])
        except AttributeError:
            return str(col.unique()[0])

    @staticmethod
    def merge_h5ad(h5ad_files):
        """合并多个 h5ad 文件"""
        utils.print_with_time(h5ad_files)
        adatas = [sc.read_h5ad(path) for path in h5ad_files]
        # 为每个样本添加唯一标识 (防止细胞ID重复)
        sample_names = []
        for i, adata in enumerate(adatas):
            sample = multi_h5ad_analysis._single_sample_id(adata, path=h5ad_files[i])
            sample_names.append(sample)
            adata.obs["batch"] = sample  # 添加批次列
            # 合并后 obs 里的样本名（orig.ident）必须与 -g/config 的 group 里的样本名完全一致，
            # 否则 main() 里 astype(CategoricalDtype(categories=new_order)) 会把整列变成 NaN。
            # 统一成字符串类别，避免各文件 categories 类型不一致（如一个是 int）导致对不上。
            if isinstance(adata.obs['orig.ident'].dtype, pd.CategoricalDtype):
                adata.obs['orig.ident'] = adata.obs['orig.ident'].cat.rename_categories(str)
            else:
                adata.obs['orig.ident'] = adata.obs['orig.ident'].astype(str)
            adata.obs_names = adata.obs_names.map(lambda id: f"{id}_{sample}")  # 重命名细胞ID
        utils.print_with_time(
            "[INFO] 参与合并的样本名（必须与 -g/config 的 group 一致）：{}".format(sample_names))
        #设置`join='outer'`（取基因的并集，缺失值填0,同物种多批次 (保留最大基因集)）或`join='inner'`（取交集,跨物种/平台数据 (保证矩阵一致性)）
        adata = adatas[0].concatenate(adatas[1:], batch_key='batch', join="outer", index_unique=None)
        # 清空var，但保留基因名相关列（gene_id / gene_name / real_gene_name 等）：
        # 下游要按它们匹配基因集（线粒体/HVG/SizeFactor_rm），差异分析表也要输出 gene_id + gene_name
        keep_cols = [c for c in Anndata_analysis.GENE_MATCH_COLUMNS if c in adata.var.columns]
        adata.var = adata.var[keep_cols].copy() if keep_cols else adata.var.iloc[:, 0:0]
        # 保证 gene_id 列存在（= 原始基因 ID；差异分析表用它输出基因 ID）
        if Anndata_analysis.GENE_ID_COLUMN not in adata.var.columns:
            adata.var[Anndata_analysis.GENE_ID_COLUMN] = np.asarray(adata.var_names).astype(str)
        # var 合并检查：outer join 取的是基因并集，若各样本基因命名不一致（如有的用基因 ID 有的用基因名），
        # 并集会异常膨胀且大量基因只在部分样本中出现 → 打印并集/交集便于提前发现
        gene_sets = [set(pd.Index(ad.var_names).astype(str)) for ad in adatas]
        union_genes = set().union(*gene_sets)
        inter_genes = set.intersection(*gene_sets) if gene_sets else set()
        utils.print_with_time(
            "[INFO] var 合并（outer 并集）：样本 {} 个，并集 {} 个基因，各样本交集 {} 个；"
            "交集远小于并集时请检查各样本 var_names 命名是否一致".format(
                len(adatas), len(union_genes), len(inter_genes)))
        # 重新计算每个基因的总 UMI 数、检测到的细胞数等（优先 counts 层；外部 h5ad 没有 counts 层时退回 X）
        counts = adata.layers["counts"] if "counts" in adata.layers else adata.X
        adata.var["n_counts"] = np.array(counts.sum(axis=0)).ravel()
        adata.var["n_cells"] = np.array((counts > 0).sum(axis=0)).ravel()
        spatial_dict = {}
        for ad, path, sid in zip(adatas, h5ad_files, sample_names):
            # 获取样本ID（orig.ident 一般是每个样本的标记；与 batch 列保持一致）
            # adata.uns['spatial'] 本身是一个 dict，比如 {'sample1': {...}}
            # 我们直接取出里面的第一个 key
            if not ad.uns.get('spatial'):
                utils.print_with_time(
                    "[WARNING] {} 的 uns['spatial'] 为空，样本 {} 将没有空间信息"
                    "（下游空间图会跳过该样本）".format(path, sid))
                continue
            lib_id = list(ad.uns['spatial'].keys())[0]
            if str(lib_id) != str(sid):
                utils.print_with_time(
                    "[INFO] {} 的 uns['spatial'] 键为 {}，与样本名 {} 不同；"
                    "合并后统一以样本名作为 library_id".format(path, lib_id, sid))
            # 存入新的 dict，以 sid 作为 key
            spatial_dict[sid] = ad.uns['spatial'][lib_id]
        # 合并到大对象里
        adata.uns['spatial'] = spatial_dict
        utils.print_with_time(f"Merged {len(adatas)} datasets. Shape: {adata.shape}")
        return adata

    def normalize_total(self):
        """
        按 config 的 normalize_method 选择归一化方式（仅多样本整合分支使用）：
          - SizeFactor_rm（优先）：
                若 config 配置了 SizeFactor_rm（基因集文件，如叶绿体/线粒体/核糖体等高表达基因），
                则 size factor 只由“核基因”（全部基因剔除 SizeFactor_rm 基因集）的 count 总和决定，
                再用该 size factor 归一化**全部基因**（继承自 Anndata_analysis.normalize_total_by_nuclear_genes）；
                目标总和默认 1e4，可用 SizeFactor_target_sum 覆盖（none/median = 用 size 中位数）。
          - 1e4 / default（默认，即原注释掉的那行）：
                sc.pp.normalize_total(self.adata, target_sum=1e4, inplace=True)
                常规每细胞 1e4（CPM-like）归一化
          - none / median：
                sc.pp.normalize_total(self.adata, target_sum=None, exclude_highly_expressed=False,
                                      max_fraction=0.05, inplace=True)
                按每个细胞自身的 size（total_counts）中位数归一化；
                注意 max_fraction 只在 exclude_highly_expressed=True 时生效（scanpy 语义），
                此模式下**不**排除高表达基因，需要排除时请用 heg
          - heg：
                sc.pp.normalize_total(self.adata, target_sum=None, exclude_highly_expressed=True, inplace=True)
                仅排除高表达基因（单基因占比 > max_fraction，scanpy 默认 0.05）后再按 size 中位数归一化，
                归一化仍作用于全部基因
          - 其他数值（如 1e6）：按该数值作为自定义 target_sum
        未在 config 中配置 normalize_method 时，使用默认值 1e4。
        """
        # 优先：SizeFactor_rm（核基因 size factor 归一化）
        if self.normalize_total_by_nuclear_genes():
            return
        cfg_dict = utils.ConfigParser(self.cfg).get_all()
        method = str(cfg_dict.get('normalize_method') or '1e4').strip()
        m = method.lower()
        if m in ('1e4', 'default', 't', 'true'):
            params = dict(target_sum=1e4)
        elif m in ('none', 'null', 'median', 'f', 'false'):
            params = dict(target_sum=None, exclude_highly_expressed=False, max_fraction=0.05)
        elif m in ('heg', 'exclude_highly_expressed'):
            params = dict(target_sum=None, exclude_highly_expressed=True)
        else:
            try:
                params = dict(target_sum=float(method))
            except ValueError:
                utils.print_with_time(f"[WARNING] 无法识别的 normalize_method='{method}'，回退默认 target_sum=1e4")
                params = dict(target_sum=1e4)
        params['inplace'] = True
        utils.print_with_time(f"Group: {self.sample} normalize_total (normalize_method={method}) params={params}")
        sc.pp.normalize_total(self.adata, **params)

    def preprocess(self):
        """常规预处理：过滤、归一化、log1p、找高变基因"""
        '''
        sc.pp.filter_cells(self.adata, min_genes=min_genes)
        sc.pp.filter_genes(self.adata, min_cells=min_cells)
        '''
        # 配置只解析一次：本阶段用到的参数（variable_Gene / rm_hvg_geneset / add_hvg_geneset /
        # regress_out / nPC）共用同一份快照，省掉重复读文件，也避免同一阶段内参数前后不一致
        cfg_dict = utils.ConfigParser(self.cfg).get_all()
        # 计数矩阵：优先 counts 层；外部工具产出、只有 X 的 h5ad 退化为把 X 当 counts，并补出 counts 层
        if 'counts' in self.adata.layers:
            self.adata.X = self.adata.layers["counts"].copy()
        else:
            utils.print_with_time(
                "[WARNING] 输入对象没有 layers['counts']，改用 X 作为原始 counts 归一化；"
                "若 X 已是归一化后的数据，请先提供 counts 层")
            self.adata.layers["counts"] = self.adata.X.copy()
        # 基因集得分（config: gene_score）：单样本流程一般已算好并随 obs 带到合并后的对象里；
        # 若配置了但列缺失（如合并丢列/直接跑 multi），在归一化之前用 counts 补算一次
        self.ensure_gene_scores()
        # 归一化方式由 config 的 normalize_method 决定（默认 target_sum=1e4）
        self.normalize_total()
        sc.pp.log1p(self.adata)
        # 归一化后统一处理非有限值，并让 X 与 data 层保持一致：差异分析(layer='data')与
        # 气泡图/小提琴图/空间图都读 data 层，data 层残留 NaN 会让 DE 表的 pvals/pct 整列 NaN。
        # 注意 np.nan_to_num 对 scipy 稀疏矩阵是空操作（旧写法等于没做），这里用稀疏/稠密都生效的
        # sanitize_nonfinite（见 Anndata_analysis.sanitize_nonfinite）；0.0001 沿用原 X 的填充值
        self.adata.X, n_nonfinite = self.sanitize_nonfinite(self.adata.X, fill=0.0001)
        if n_nonfinite:
            utils.print_with_time(
                f"[WARNING] 归一化后检测到 {n_nonfinite} 个非有限值(NaN/Inf)，已替换为 0.0001；"
                "通常是细胞总 count 为 0（或输入矩阵本身含 NaN）导致，建议检查输入数据")
        self.adata.layers["data"] = self.adata.X.copy()
        # 识别高度变异基因（n_top_genes 超过基因总数时按基因总数取，避免 scanpy 报错/退化）
        n_top_genes = int(cfg_dict['variable_Gene'])
        if n_top_genes > self.adata.n_vars:
            utils.print_with_time(
                f"[WARNING] variable_Gene={n_top_genes} 大于基因总数 {self.adata.n_vars}，"
                "改为按基因总数取 HVG")
            n_top_genes = int(self.adata.n_vars)
        sc.pp.highly_variable_genes(self.adata, n_top_genes = n_top_genes, flavor = "seurat_v3", layer = "counts")
        # ---------------------------------------------------
        # Remove genes from HVG by user-provided gene set
        # ---------------------------------------------------
        rm_hvg_geneset = cfg_dict.get('rm_hvg_geneset', None)
        if rm_hvg_geneset is not None and os.path.exists(rm_hvg_geneset):
            # 读取待移除基因
            with open(rm_hvg_geneset) as f:
                rm_genes = set(line.strip() for line in f if line.strip())
            # 命中掩码：var_names ∪ var 中的 gene_id/gene_name/real_gene_name 等列
            # （基因集文件里写基因 ID 或基因名都能命中，与“分析基因名”取哪一列无关）
            hvg_mask = np.asarray(self.adata.var['highly_variable']).astype(bool)
            rm_mask = np.asarray(self._gene_present_mask(self.adata, rm_genes)) & hvg_mask
            # 当前被移除的 HVG
            overlap_genes = [str(g) for g in self.adata.var_names[np.where(rm_mask)[0]]]
            # 从HVG中移除
            self.adata.var.loc[rm_mask, 'highly_variable'] = False
            print(f"[INFO] Remove {len(overlap_genes)} genes from HVG")
            print(f"[INFO] Removed genes example: {overlap_genes[:10]}")
        else:
            print("[INFO] No rm_hvg_geneset provided")
        # ---------------------------------------------------
        # Add genes to HVG by user-provided gene set
        # ---------------------------------------------------
        add_hvg_geneset = cfg_dict.get('add_hvg_geneset', None)
        if add_hvg_geneset is not None and os.path.exists(add_hvg_geneset):
            # 读取待添加基因
            with open(add_hvg_geneset) as f:
                add_genes = set(line.strip() for line in f if line.strip())
            # 命中掩码：var_names ∪ var 中的 gene_id/gene_name/real_gene_name 等列
            add_mask = np.asarray(self._gene_present_mask(self.adata, add_genes))
            # 只保留存在于数据中的基因；未命中的记为 missing（与基因集写法无关）
            existing_add_genes = sorted(self._matched_genes(self.adata, add_genes))
            missing_add_genes = add_genes - set(existing_add_genes)
            # 强制标记为 HVG
            if len(existing_add_genes) > 0:
                self.adata.var.loc[add_mask, 'highly_variable'] = True
                print(f"[INFO] Add {len(existing_add_genes)} genes to HVG")
                print(f"[INFO] Added genes example: {existing_add_genes[:10]}")
            if len(missing_add_genes) > 0:
                print(f"[WARNING] {len(missing_add_genes)} genes not found in data and skipped: {list(missing_add_genes)[:10]}")
        else:
            print("[INFO] No add_hvg_geneset provided")
        highly_variable_genes = self.adata.var[self.adata.var['highly_variable']]
        highly_variable_genes.to_csv(os.path.join(self.od, self.sample +'_highly_variable_genes.csv'))
        self.HVG_plot()
        # 多样本整合时默认不做 regress_out（会把真实生物差异与批次/深度差异一起回归掉，且逐基因回归较慢）；
        # 确需回归时在 config 中设 regress_out=T（例如更接近单样本流程）
        regress_out = cfg_dict.get('regress_out', None) or 'F'
        if regress_out.strip().upper() == 'T':
            regress_vars = ['total_counts']
            if 'pct_counts_mt' in self.adata.obs.columns:
                regress_vars.append('pct_counts_mt')
            sc.pp.regress_out(self.adata, regress_vars)
        sc.pp.scale(self.adata, max_value=10)
        self.adata.layers["scale.data"] = self.adata.X.copy()
        sc.tl.pca(self.adata, svd_solver='arpack', n_comps=int(cfg_dict['nPC']), use_highly_variable = True)
        self.PCA_plot()
        utils.print_with_time("Group: " +self.sample + " PCA finished")

    def run_harmony(self):
        """使用 Harmony 整合 batch"""
        if self.batch_key is None:
            utils.print_with_time("Group: " + self.sample + " No Harmony integration, only merge")
        else:
            cfg_dict = utils.ConfigParser(self.cfg).get_all()
            # 批次差异大时调大迭代次数/theta：harmony_max_iter(默认10)、harmony_theta(默认2)
            harmony_max_iter = int(cfg_dict.get('harmony_max_iter') or 10)
            harmony_theta = float(cfg_dict.get('harmony_theta') or 2)
            utils.print_with_time(f"Group: {self.sample} Harmony integration (max_iter_harmony={harmony_max_iter}, theta={harmony_theta})")
            sc.external.pp.harmony_integrate(
                self.adata,
                key = self.batch_key,
                max_iter_harmony = harmony_max_iter,
                theta = harmony_theta,
            )
            utils.print_with_time("Group: " + self.sample + " Harmony integration finished")

    @staticmethod
    def _knn_batch_mixing(adata, rep, k=30):
        """
        在低维表示 rep 上取每个细胞 k 个最近邻，返回邻域中“来自其他 batch 细胞”的
        平均占比（mixing，0~1，越大说明不同样本混得越均匀）。
        仅用于评估整合效果，不修改 adata。
        """
        from scipy.spatial import cKDTree
        coords = adata.obsm[rep]
        k = min(k, coords.shape[0] - 1)
        tree = cKDTree(coords)
        _, idx = tree.query(coords, k=k + 1)  # 第0列为自身
        idx = idx[:, 1:]
        batch = adata.obs['batch'].astype(str).values
        mixing = 1.0 - np.mean(batch[idx] == batch[:, None])
        return float(mixing)

    def batch_assessment(self, k=30, with_umap=None):
        """
        多样本整合效果评估（仅评估，不影响下游分析）：
        1) 分别绘制“未整合 X_pca”与“Harmony 后 X_pca_harmony”前两主成分按 batch 着色的对比图；
        2) 计算 kNN 邻居中异 batch 占比(mixing)：未整合低、Harmony 后升高说明有效校正；
           若升高过多且原本生物学差异也被抹平，则为过度校正（需结合 cluster/空间图判断）；
        3) 可选地分别对“仅合并 X_pca”与“Harmony 后 X_pca_harmony”构建邻居图并绘制 UMAP 对比
           （此处会临时覆盖邻居图，随后 neighborhood_and_clustering 会重建最终图）。

        参数：
            with_umap: None/True/False。None(默认)时读 config 的 integration_umap(T/F) 决定；
                       UMAP 对比较耗时，数据量大或赶时间可设 False（只出 PCA 对比+mixing 指标）。
        输出到 {self.od}/integration_evaluation/ 目录。
        """
        if 'batch' not in self.adata.obs.columns:
            utils.print_with_time("[WARNING] 无 batch 列，跳过整合效果评估")
            return
        if with_umap is None:
            with_umap = (utils.ConfigParser(self.cfg).get('integration_umap', None) or 'T').strip().upper() == 'T'
        eval_od = os.path.join(self.od, "integration_evaluation")
        utils.mkfolder(eval_od)
        old_od = self.od
        self.od = eval_od
        try:
            reps = ['X_pca']
            if 'X_pca_harmony' in self.adata.obsm.keys():
                reps.append('X_pca_harmony')
            batch_series = self.adata.obs['batch']
            batch = batch_series.astype(str)
            if isinstance(batch_series.dtype, pd.CategoricalDtype):
                categories = [str(c) for c in batch_series.cat.categories]
            else:
                categories = sorted(batch.unique())
            mixing = {}
            for rep in reps:
                mixing[rep] = self._knn_batch_mixing(self.adata, rep, k=k)
                utils.print_with_time(f"[integration] {rep}: kNN({k}) 异batch占比 = {mixing[rep]:.4f}")
            # 保存指标
            with open(os.path.join(eval_od, self.sample + "_integration_mixing.txt"), 'w') as fh:
                fh.write("rep\tkNN异batch占比(mixing)\n")
                for rep in reps:
                    fh.write(f"{rep}\t{mixing[rep]:.4f}\n")
            # 对比图（从 matplotlib.cm 取离散色板，避免新版 matplotlib colormap(int) 语义变化）
            from matplotlib import cm as _mcm
            cmap_colors = _mcm.tab20.colors
            fig, axes = plt.subplots(1, len(reps), figsize=(6 * len(reps), 5))
            if len(reps) == 1:
                axes = [axes]
            for ax, rep in zip(axes, reps):
                coords = self.adata.obsm[rep][:, :2]
                for i, cat in enumerate(categories):
                    mask = batch.values == cat
                    ax.scatter(coords[mask, 0], coords[mask, 1], s=1,
                               color=cmap_colors[i % len(cmap_colors)], label=str(cat), rasterized=True)
                ax.set_xlabel(f"{rep} PC1")
                ax.set_ylabel(f"{rep} PC2")
                ax.set_title(f"{rep}\nkNN mixing = {mixing[rep]:.3f}")
            fig.legend(loc='center left', bbox_to_anchor=(1.005, 0.5),
                       ncol=1, fontsize=8, title='batch', frameon=False)
            fig.tight_layout()
            self.savefig("integration_batch_PCA")
            plt.close(fig)
            # 可选的整合前后 UMAP 对比（较耗时；with_umap=False 或 config integration_umap=F 时跳过）
            if with_umap:
                self._umap_batch_comparison(categories, batch, cmap_colors, mixing)
            else:
                utils.print_with_time("[integration] 跳过整合前后 UMAP 对比（with_umap=False）")
        finally:
            self.od = old_od

    def _umap_batch_comparison(self, categories, batch, cmap_colors, mixing):
        """
        分别以“仅合并 X_pca”和“Harmony 后 X_pca_harmony”构建邻居图+UMAP 并按 batch 着色，
        输出“整合前后 UMAP 对比”图。注意会临时覆盖 X_neighbors/X_umap，
        随后 neighborhood_and_clustering() 会基于最终 use_rep 重建，不影响下游。
        """
        utils.print_with_time("[integration] 构建整合前后 UMAP 对比（较耗时）...")
        cfg_dict = utils.ConfigParser(self.cfg).get_all()
        nn = int(cfg_dict.get('n_neighbors') or 15)
        pcs = int(cfg_dict.get('nPC') or 30)
        mdist = float(cfg_dict.get('min_dist') or 0.5)
        reps = ['X_pca']
        if 'X_pca_harmony' in self.adata.obsm.keys():
            reps.append('X_pca_harmony')
        umap_coords = {}
        for rep in reps:
            sc.pp.neighbors(self.adata, n_neighbors=nn, n_pcs=pcs,
                            use_rep=rep, random_state=0)
            sc.tl.umap(self.adata, min_dist=mdist, random_state=0)
            umap_coords[rep] = self.adata.obsm['X_umap'].copy()
        fig, axes = plt.subplots(1, len(reps), figsize=(6 * len(reps), 5))
        if len(reps) == 1:
            axes = [axes]
        for ax, rep in zip(axes, reps):
            coords = umap_coords[rep]
            for i, cat in enumerate(categories):
                mask = batch.values == cat
                ax.scatter(coords[mask, 0], coords[mask, 1], s=1,
                           color=cmap_colors[i % len(cmap_colors)], label=str(cat), rasterized=True)
            ax.set_xlabel("UMAP1")
            ax.set_ylabel("UMAP2")
            disp_name = "Raw(仅合并)" if rep == 'X_pca' else "Harmony后"
            ax.set_title(f"{disp_name}\nkNN mixing = {mixing[rep]:.3f}")
        fig.legend(loc='center left', bbox_to_anchor=(1.005, 0.5),
                   ncol=1, fontsize=8, title='batch', frameon=False)
        fig.tight_layout()
        self.savefig("integration_batch_UMAP")
        plt.close(fig)

    def neighborhood_and_clustering(self, use_rep=None):
        """建邻居图并做 tSNE/UMAP/聚类。
        use_rep: 默认优先 Harmony 后的 X_pca_harmony；未整合(仅合并)时自动回退 X_pca。
        """
        if use_rep is None:
            use_rep = 'X_pca_harmony' if 'X_pca_harmony' in self.adata.obsm.keys() else 'X_pca'
        utils.print_with_time("Group: " + self.sample + " build graph on " + use_rep)
        cfg_dict = utils.ConfigParser(self.cfg).get_all()
        n_pcs = int(cfg_dict['nPC'])
        sc.pp.neighbors(self.adata, n_neighbors=int(cfg_dict['n_neighbors']), n_pcs = n_pcs, use_rep=use_rep)
        # 注意：tSNE 必须显式 use_rep=use_rep，否则默认用未整合的 X_pca，导致图上批次依然分开
        sc.tl.tsne(self.adata, use_rep=use_rep, n_pcs = n_pcs, n_jobs=30, perplexity = float(cfg_dict['perplexity']))
        sc.tl.umap(self.adata, min_dist = float(cfg_dict['min_dist']))
        leiden_key = 'leiden_' + cfg_dict['resolution']
        sc.tl.leiden(self.adata, resolution = float(cfg_dict['resolution']), key_added = leiden_key)
        self.Cluster_spatial_plot(column = leiden_key,reduction = "tsne")
        self.Cluster_spatial_plot(column = leiden_key,reduction = "umap")
        # 统计每个样本(orig.ident)的 cluster 数目并输出表格：
        # 便于检查是否有样本缺少某个 cluster、或存在样本专属 cluster
        self.cluster_count_by_sample(cluster_col = leiden_key, sample_col = "orig.ident")
        # 基因集得分（config: gene_score）可视化：按样本 / 按 cluster 的小提琴图 + 空间分布图
        # （未配置 gene_score 时这三个调用会各自跳过，不影响流程）
        self.gene_score_violin()
        self.gene_score_violin(groupby = leiden_key, suffix = "_by_cluster")
        self.spatial_gene_scores()
        utils.print_with_time("Group: " + self.sample + " Clustering and UMAP finished")

    def cluster_marker_visualization(self, marker_genes_dict, leiden_key, suffix = ""):
        """
        根据marker列表进行可视化
        
        参数：
            marker_genes_dict: marker字典,cluster为key，基因列表为value
            leiden_key: cluster列名
            suffix：命名图片后缀，差异分组的上下调marker结果区分
        """
        self.dotplot(marker_genes_dict = marker_genes_dict, leiden_key = leiden_key,order = list(marker_genes_dict.keys()), suffix = suffix)
        #marker heatmap
        self.heatmap(marker_genes_dict = marker_genes_dict,leiden_key = leiden_key, suffix = suffix)
        #marker violin
        self.violin(marker_genes_dict = marker_genes_dict,leiden_key = leiden_key, suffix = suffix)
        #marker spatial plot
        self.spatial_markers(marker_genes_dict = marker_genes_dict,leiden_key = leiden_key, suffix = suffix)
    
    def cluster_marker_visualization_group(self, marker_genes_dict, leiden_key, suffix = "", sample_column = "orig.ident", v_min =0, v_max = 2):
        """
        group差异分组根据marker列表进行可视化
        
        参数：
            marker_genes_dict: marker字典,cluster为key，基因列表为value
            leiden_key: cluster列名
            suffix：命名图片后缀，差异分组的上下调marker结果区分
        """
        #marker spatial plot
        self.spatial_markers(marker_genes_dict = marker_genes_dict,leiden_key = leiden_key, suffix = suffix)
        for key, genes in marker_genes_dict.items():
            marker_list = genes
            dp = DotPlot(self.adata, var_names=marker_list, groupby=sample_column, layer="data", use_raw=False)
            # 按各组平均表达的最大值定色标上限（原来取的是 min()，多数情况下得到 0，
            # 会让 vmin==vmax → 所有点/色块同色，气泡图、小提琴图与热图都失去区分度）
            mean_flat = dp.dot_color_df.values.flatten()
            mean_flat = mean_flat[np.isfinite(mean_flat)]
            v_max = int(math.ceil(mean_flat.max())) if mean_flat.size else int(math.ceil(v_min)) + 1
            if v_max <= v_min:          # 兜底：避免 vmin == vmax 导致配色退化
                v_max = int(math.ceil(v_min)) + 1
            utils.print_with_time("画图的v_max最大值:", v_max)
            '''
            X = self.adata[:, marker_list].layers.get("data", None)
            data = X.data  # 稀疏矩阵只存非零元素
            utils.print_with_time("最小非零值:", data.min() if data.size > 0 else 0)
            utils.print_with_time("最大值:", data.max() if data.size > 0 else 0)
            v_max = math.ceil(data.min())
            utils.print_with_time("画图的v_max最大值:",v_max)
            '''
            #dotplot
            plt.figure(figsize=(8, 4))
            dot = sc.pl.dotplot(
                self.adata,
                var_names=marker_list,
                groupby= sample_column,
                layer = "data",
                dendrogram=False,
                use_raw = False,
                show = False,
                vmax = v_max,
                vmin = v_min
            )
            #图例太大
            # 缩小 size legend
            ax_size = dot["size_legend_ax"]
            ax_size.tick_params(labelsize=2)  # 缩小坐标轴刻度字体
            ax_size.set_title(ax_size.get_title(), fontsize=4)  # 缩小标题
            box = ax_size.get_position()
            ax_size.set_position([box.x0, box.y0, box.width * 0.4, box.height * 0.4])  # 缩小图注区域
            # 等比缩小圆圈大小
            for coll in ax_size.collections:
                sizes = coll.get_sizes()# 获取原始大小数组
                coll.set_sizes(sizes * 0.1) # 按比例缩小
            # 缩小 color legend
            ax_color = dot["color_legend_ax"]
            ax_color.tick_params(labelsize=2)
            ax_color.set_title(ax_color.get_title(), fontsize=4)
            box = ax_color.get_position()
            ax_color.set_position([box.x0, box.y0, box.width * 0.4, box.height * 0.4])
            plt.tight_layout()
            self.savefig(f"cluster{key}marker_dotplot{suffix}")
            #marker violin
            plt.figure(figsize=(8, 4))
            vio = sc.pl.stacked_violin(
                self.adata,
                var_names = marker_list, 
                groupby = sample_column, 
                swap_axes=False, 
                dendrogram=False, 
                use_raw = False,
                layer = 'data',
                vmax = v_max,
                vmin = v_min,
                show = False
            )
            # 缩小 color legend
            ax_color = vio["color_legend_ax"]
            ax_color.tick_params(labelsize=2)
            ax_color.set_title(ax_color.get_title(), fontsize=4)
            box = ax_color.get_position()
            ax_color.set_position([box.x0, box.y0, box.width * 0.4, box.height * 0.4])
            plt.tight_layout()
            self.savefig(f"cluster{key}marker_violin{suffix}")
            #marker heatmap
            plt.figure(figsize=(6, 4))
            sc.pl.heatmap(
                self.adata,
                var_names = marker_list,
                groupby = sample_column,
                layer="scale.data",
                vmin= -v_max,
                vmax= v_max,
                cmap="RdBu_r",
                dendrogram=False,
                swap_axes=True,
                show = False
            )
            plt.tight_layout()
            self.savefig(f"cluster{key}marker_heatmap{suffix}")

    @staticmethod
    def top_genes_by_cluster(
        df,
        column = "cluster",
        topn=5,
        ascend = True,
        samples = None
    ):
        """
        根据 cluster 分组，选择 logfoldchanges 排序后的 topN 基因，返回字典
        key: cluster
        value: 基因列表
        
        参数：
            df: 差异分析结果 DataFrame，必须包含 'cluster' 列
            column: 分割的列名
            topn: top数目
            ascend: 是否升序
            samples: 样本名列表
        """
        cluster_dict = {}
        for cluster, subdf in df.groupby(column):
            top_genes = subdf.sort_values("logfoldchanges", ascending = ascend).head(topn)["gene"].tolist()
            if len(top_genes) > 0:
                cluster_dict[cluster] = top_genes
        if samples:
            expanded_marker_dict = {}
            for cluster, genes in cluster_dict.items():
                for s in samples:
                    key = f"{s}_{cluster}"
                    expanded_marker_dict[key] = genes
            return expanded_marker_dict
        else:
            return cluster_dict

    def save_markers_by_cluster(self,df,output_dir,key = ''):
        """
        按 cluster 分组保存差异分析结果
        
        参数：
            df: 差异分析结果 DataFrame，必须包含 'cluster' 列
            output_dir: 输出目录
        """
        utils.mkfolder(output_dir)
        clusters = df['cluster'].unique()
        for cl in clusters:
            cluster_df = df[df['cluster'] == cl].copy()
            out_file = os.path.join(output_dir, f"{self.sample}.cluster{cl}{key}.marker.xls")
            cluster_df.to_csv(out_file, sep='\t', index=False)

    def _layer_subset(self, mask, layer='data'):
        """
        按细胞掩码取“轻量”子集对象：X = 指定 layer 的子集，obs/var 带上全部注释。

        相对 self.adata[mask].copy()：不复制 counts / scale.data 层，也不复制 obsm / uns
        （多样本时 scale.data 是整份稠密矩阵、uns['spatial'] 还含空间图像），
        逐 cluster 做组间差异时能显著降低内存占用与耗时。
        调用方随后直接以 X 做差异分析（等价于原来传 layer='data'）。
        """
        mask = np.asarray(mask, dtype=bool)
        X = self.adata.layers[layer][mask]
        return anndata.AnnData(X=X.copy(),
                               obs=self.adata.obs[mask].copy(),
                               var=self.adata.var.copy())

    def differential_expression(self):
        """cluster差异"""
        cluster_od = os.path.join(self.od, "cluster_DE")
        utils.mkfolder(cluster_od)
        old_od = self.od  # 保存原来的输出路径
        cfg_dict = utils.ConfigParser(self.cfg).get_all()
        topn = int(cfg_dict['topn'])
        try:
            leiden_key = 'leiden_' + cfg_dict['resolution']
            sc.tl.rank_genes_groups(self.adata, groupby = leiden_key, method='wilcoxon', pts = True, key_added = leiden_key + "wilcoxon", layer = 'data', use_raw = False, reference = "rest")
            # 提取差异表达分析结果（统一由基类 rank_genes_df 生成表，与组间差异共用同一套逻辑）
            result = self.adata.uns[leiden_key + "wilcoxon"]
            diff_exp_df = self.rank_genes_df(result, reference="rest")
            # 差异分析表额外补一列基因标识（gene 列 = var_names 保持原样）
            diff_exp_df = self.add_gene_alias(diff_exp_df, adata=self.adata)
            diff_exp_df['pct_diff'] = diff_exp_df['pts.1'] - diff_exp_df['pts.2']
            # 保存差异表达结果到CSV文件
            diff_xls_out = os.path.join(cluster_od, 'difference_analysis')
            utils.mkfolder(diff_xls_out)
            diff_exp_df.to_csv(os.path.join(diff_xls_out, self.sample +'.all.difference_analysis.xls'),sep="\t",index=False)
            # 过滤结果，标准为FC >= 2, pvalue <= 0.05
            Pvalue_column = 'pvals_adj' if cfg_dict['Padjust'] == "T" else 'pvals'
            diff_exp_df2 = diff_exp_df[
                (diff_exp_df['logfoldchanges'] >= np.log2(float(cfg_dict['FC']))) & 
                (diff_exp_df[Pvalue_column] <= float(cfg_dict['pvalue'])) & 
                (diff_exp_df['pts.1'] >= float(cfg_dict['pts'])) &
                (diff_exp_df['pct_diff'] >= float(0.01))
                ]
            diff_exp_df2 = diff_exp_df2.sort_values(by=['cluster','logfoldchanges','pts.1','pct_diff'], ascending=[True,False,False,False])
            #
            marker_xls_out = os.path.join(cluster_od, 'marker_analysis')
            utils.mkfolder(marker_xls_out)
            diff_exp_df2.to_csv(os.path.join(marker_xls_out, self.sample +'.all.marker.xls'),sep="\t",index=False)
            marker_genes_dict = {}
            for i in self.adata.obs[leiden_key].cat.categories.to_list():
                #sub_df = diff_exp_df[diff_exp_df['cluster'] == i]
                #sub_df.to_csv(os.path.join(diff_xls_out, self.sample +'.cluster' + i +'.difference_analysis.xls'),sep="\t",index=False)
                sub_df2 = diff_exp_df2[diff_exp_df2['cluster'] == i]
                top_genes = sub_df2['gene'][:topn]
                marker_genes_dict[i] = top_genes.tolist()
                #sub_df2.to_csv(os.path.join(marker_xls_out, self.sample +'.cluster' + i +'.marker.xls'),sep="\t",index=False)
            self.save_markers_by_cluster(df = diff_exp_df2, output_dir = marker_xls_out)
            self.adata.uns['DE'] = diff_exp_df
            self.adata.uns['marker'] = diff_exp_df2
            self.adata.uns['TopMarker'] = marker_genes_dict
            self.cluster_marker_visualization(marker_genes_dict = marker_genes_dict, leiden_key = leiden_key)
        finally:
            self.od = old_od  # 恢复原来的输出路径

    def sample_differential(self):
        """
        对每个 cluster 做实验组 vs 对照组差异分析
        adata: 合并后的 AnnData
        leiden_key: cluster 列
        sample_col: 样本列
        case_samples: 实验组样本名列表
        control_samples: 对照组样本名列表
        od: 输出目录，保存每个 cluster 的DE结果
        """
        # 未同时提供实验组与对照组时，组间差异没有比较对象，直接跳过
        if not self.case_samples or not self.control_samples:
            utils.print_with_time("[WARNING] 缺少实验组(case)或对照组(control)样本，跳过样本间差异(实验 vs 对照)分析")
            return
        sample_col = "orig.ident"
        sample_od = os.path.join(self.od, "sample_DE")
        utils.mkfolder(sample_od)
        old_od = self.od  # 保存原来的输出路径
        cfg_dict = utils.ConfigParser(self.cfg).get_all()
        leiden_key = 'leiden_' + cfg_dict['resolution']
        clusters = self.adata.obs[leiden_key].unique()
        topn = int(cfg_dict['topn'])
        # 样本 → 组别 的掩码只算一次：原来在循环里对每个 cluster 做一次 Series.apply，
        # 细胞多时需要逐行调用 Python 函数，很慢；这里改成整列 np.isin + 布尔索引
        sample_values = self.adata.obs[sample_col].astype(str).to_numpy()
        is_case = np.isin(sample_values, [str(s) for s in self.case_samples])
        # 收集各 cluster 的差异分析结果，循环结束后一次性 concat（避免反复拼接 DataFrame）
        frames = []
        try:
            for c in clusters:
                # 当前 cluster 的细胞掩码（差异分析只用 data 层，子集时也只拷贝这一层）
                in_cluster = np.asarray(self.adata.obs[leiden_key] == c)
                # 检查实验组和对照组在当前 cluster 中是否都有细胞
                case_in_cluster = int(np.count_nonzero(in_cluster & is_case))
                control_in_cluster = int(np.count_nonzero(in_cluster & ~is_case))
                if case_in_cluster <= 2 or control_in_cluster <= 2:
                    utils.print_with_time(f"Cluster {c} 实验组或对照组细胞数目小于2，跳过")
                    continue
                cluster_cells = self._layer_subset(in_cluster, layer='data')
                # 创建临时 group 列：实验组 vs 对照组（组名带 cluster 后缀，参考组 = 'control<cluster>'）
                cluster_cells.obs['group'] = np.where(is_case[in_cluster],
                                                      'case' + str(c), 'control' + str(c))
                # 运行差异分析
                try:
                    sc.tl.rank_genes_groups(cluster_cells, groupby='group', method = 'wilcoxon', pts = True, key_added = leiden_key + '_c' + str(c) + "_wilcoxon", use_raw = False, reference = 'control' + str(c))
                    result = cluster_cells.uns[leiden_key + '_c' + str(c) + "_wilcoxon"]
                    # pts 是 DataFrame：index = 全部基因（原始顺序），columns = 所有组（含参考组，列序 = 分类顺序，
                    # 即字典序，'case…' 永远排在 'control…' 前面），所以必须按【列名】取参考组，不能用 .iloc[:,0]
                    frames.append(self.rank_genes_df(result, cluster=c, reference='control' + str(c)))
                    utils.print_with_time(f"Cluster {c} 实验组与对照组细胞差异分析完成")
                except Exception as e:
                    utils.print_with_time(f"Cluster {c} 样本间差异分析失败，跳过该 cluster：{e}")
                    continue
            # 若所有 cluster 均未产生差异分析结果（如实验组/对照组细胞不足被全部跳过），
            # 则跳过样本间差异基因下游分析，避免空 DataFrame 报 KeyError
            if not frames:
                utils.print_with_time("未获得任何样本间差异分析结果，跳过样本间差异基因下游分析")
                return
            all_de_results = pd.concat(frames, ignore_index=True)
            # 差异分析表额外补一列基因标识（gene 列 = var_names 保持原样）
            all_de_results = self.add_gene_alias(all_de_results, adata=self.adata)
            all_de_results['pct_diff'] = all_de_results['pts.1'] - all_de_results['pts.2']
            #添加新列存储sample + cluster
            self.adata.obs["cluster_group"] = self.adata.obs["orig.ident"].astype(str) + "_" + self.adata.obs[leiden_key].astype(str)
            orig_order = self.adata.obs['orig.ident'].cat.categories.to_list()
            leiden_order = self.adata.obs[leiden_key].cat.categories.to_list()
            cluster_order = [f"{orig}_{cl}" for cl in leiden_order for orig in orig_order]
            cat_type = pd.CategoricalDtype(categories=cluster_order, ordered=True)
            self.adata.obs['cluster_group'] = self.adata.obs['cluster_group'].astype(cat_type)
            #筛选上下调差异基因，过滤结果，标准为FC >= 2, pvalue <= 0.05
            Pvalue_column = 'pvals_adj' if cfg_dict['Padjust'] == "T" else 'pvals'
            #注意：组间差异时不对pts.1做筛选
            diff_exp_up = all_de_results[(all_de_results['logfoldchanges'] >= np.log2(float(cfg_dict['FC']))) & (all_de_results[Pvalue_column] <= float(cfg_dict['pvalue']))]# & (all_de_results['pts.1'] >= float(cfg_dict['pts']))]
            diff_exp_up = diff_exp_up.sort_values(by=['cluster','logfoldchanges','pts.1','pct_diff'], ascending=[True,False,False,False])
            diff_exp_down = all_de_results[(all_de_results['logfoldchanges'] <= -np.log2(float(cfg_dict['FC']))) & (all_de_results[Pvalue_column] <= float(cfg_dict['pvalue']))]# & (all_de_results['pts.1'] >= float(cfg_dict['pts']))]
            diff_exp_down = diff_exp_down.sort_values(by=['cluster','logfoldchanges','pts.1','pct_diff'], ascending=[True,True,False,False])
            #输出文档
            all_de_results.to_csv(os.path.join(sample_od, self.sample +'.all.difference_analysis.xls'),sep="\t",index=False)
            marker_xls_out = os.path.join(sample_od, 'marker_analysis')
            utils.mkfolder(marker_xls_out)
            diff_exp_up.to_csv(os.path.join(marker_xls_out, self.sample +'.all.marker_up.xls'),sep="\t",index=False)
            diff_exp_down.to_csv(os.path.join(marker_xls_out, self.sample +'.all.marker_down.xls'),sep="\t",index=False)
            self.save_markers_by_cluster(df = diff_exp_up, output_dir = marker_xls_out, key = '.up')
            self.save_markers_by_cluster(df = diff_exp_down, output_dir = marker_xls_out, key = '.down')
            #筛选marker
            marker_genes_dict_up = multi_h5ad_analysis.top_genes_by_cluster(df = diff_exp_up, column = "cluster", topn = int(cfg_dict['topn']), ascend = False)
            marker_genes_dict_down = multi_h5ad_analysis.top_genes_by_cluster(df = diff_exp_down, column = "cluster", topn = int(cfg_dict['topn']), ascend = True)
            #保存对象以及可视化
            self.adata.uns['group_DE'] = all_de_results
            self.adata.uns['group_up'] = diff_exp_up
            self.adata.uns['group_down'] = diff_exp_down
            self.adata.uns['group_marker_up'] =  marker_genes_dict_up
            self.adata.uns['group_marker_down'] =  marker_genes_dict_down
            self.od = sample_od
            #self.adata.write_h5ad(os.path.join(self.od, self.sample + "_debug.group.h5ad"))
            self.cluster_marker_visualization_group(marker_genes_dict = marker_genes_dict_up, leiden_key = leiden_key, suffix = "up")
            self.cluster_marker_visualization_group(marker_genes_dict = marker_genes_dict_down, leiden_key = leiden_key, suffix = "down")
        finally:
            self.od = old_od  # 恢复原来的输出路径
        

def parse_args():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(description="Multiple Anndata Analysis Pipeline")
    # 输入数据文件
    parser.add_argument('-i', '--input', type=str, required=True, help="多个输入的h5ad文件路径，逗号分隔")
    # 输出目录
    parser.add_argument('-o', '--output', type=str, required=True, help="输出目录")
    # 配置文件，txt路径
    parser.add_argument('-c', '--config', type=str, required=True, help="配置文件路径")
    # 分组字符串，格式：组名:case样本[__case样本2]_vs_control样本[__control样本2]/尾缀
    #   尾缀决定是否做批次校正：/1=不校正(仅合并)；/batch(或其他非1)=做Harmony批次校正
    #   示例：G1:S1__S2_vs_C1/batch = 用 S1、S2 做实验组、C1 做对照组，并做 Harmony 校正
    parser.add_argument('-g', '--groupStr', type=str, required=True,
                        help="分组字符串，格式: 组名:case_vs_control/(1|batch)，如 G1:S1_vs_C1/batch；尾缀/1=不校正仅合并，/batch=做Harmony")
    return parser.parse_args()

def main():
    args = parse_args()
    #
    item = args.groupStr
    case_samples = []
    control_samples = []
    group_name = re.sub(":.*","",item)
    utils.print_with_time("multi.sh: " + group_name)
    # 去掉“组名:”前缀与尾缀(/1、/batch 等)，得到 case_vs_control
    item2 = re.sub(r'^.*?:|/.*$', '', item)
    case_str, control_str = item2.split("_vs_")
    # 只保留非空样本名（原写法会把空字符串转成 None；
    # 一旦 -g 中 case/control 某侧为空或末尾多出 "__"，categories 里含 None，
    # 构造 CategoricalDtype 时会报 "Categorical categories cannot be null"）
    case_samples.extend([s for s in case_str.split("__") if s])
    utils.print_with_time(case_samples)
    control_samples.extend([s for s in control_str.split("__") if s])
    utils.print_with_time(control_samples)
    # 由 -g 尾缀决定是否批次校正：/1=不校正(仅合并)；/batch(或其他非1)=做Harmony
    batch_key = None if re.sub(r"^.*/", "", item) == "1" else "batch"
    #合并anndata对象
    adata =  multi_h5ad_analysis.merge_h5ad(h5ad_files = args.input.split(","))
    #指定样本顺序
    new_order = case_samples + control_samples
    # 防御：再剔除一次空值/None，确保 categories 无 null
    new_order = [s for s in new_order if s]
    # 实验组必须有；对照组可选（缺省时只做 cluster 差异，不做实验 vs 对照组间差异）
    if not case_samples:
        raise ValueError(f"未能从 -g 解析出实验组(case)样本，请检查分组字符串格式：{item}")
    if not control_samples:
        utils.print_with_time(f"[WARNING] -g 未提供对照组(control)样本，将跳过样本间差异(实验 vs 对照)分析：{item}")
    # ---- 样本名一致性校验（关键）--------------------------------------------
    # astype(CategoricalDtype(categories=new_order)) 对“不在 categories 里的取值”会直接写成
    # NaN：一旦 -g/config 的 group 里的样本名与 h5ad 里的 orig.ident 不一致（例如换了数据集、
    # 改了 config 却忘了改 group），对应细胞的 sample 信息就整列丢失 —— 表现为下游
    # marker 空间图 sc.pl.spatial 报 KeyError: nan，batch/差异分析里也会凭空少一个样本。
    # 这里提前比对并把多出来的样本补进 categories，保证不会产生 NaN。
    obs_col = adata.obs['orig.ident']
    n_nan_before = int(obs_col.isna().sum())
    if n_nan_before:
        utils.print_with_time(
            f"[WARNING] 合并后 obs['orig.ident'] 已有 {n_nan_before} 个 NaN，"
            "请检查输入的 h5ad 是否缺少/写坏了 orig.ident")
    obs_values = [s for s in obs_col.astype(str).unique().tolist()
                  if s.lower() not in ('nan', 'none', '')]
    missing_in_obs = [s for s in new_order if s not in obs_values]
    extra_in_obs = [s for s in obs_values if s not in new_order]
    if missing_in_obs:
        utils.print_with_time(
            f"[WARNING] -g/config 的 group 里写的样本 {missing_in_obs} 在 obs['orig.ident'] 中不存在；"
            f"obs 里实际的样本是 {obs_values}，请核对 group 与输入 h5ad 是否匹配")
    if extra_in_obs:
        utils.print_with_time(
            f"[WARNING] obs['orig.ident'] 中的样本 {extra_in_obs} 不在 -g/config 的 group 里，"
            "已追加到类别末尾（否则这些细胞的 orig.ident 会变成 NaN，下游空间图会报 KeyError: nan）")
        new_order = new_order + extra_in_obs
    # 去重：group 里重复写同一个样本名时，CategoricalDtype 会因 categories 重复而报错
    new_order = list(dict.fromkeys(new_order))
    cat_type = pd.CategoricalDtype(categories=new_order, ordered=True)
    adata.obs['orig.ident'] = adata.obs['orig.ident'].astype(cat_type)
    n_nan_after = int(adata.obs['orig.ident'].isna().sum())
    if n_nan_after:
        utils.print_with_time(
            f"[WARNING] astype 后 obs['orig.ident'] 仍有 {n_nan_after} 个 NaN（输入数据本身的问题）")
    #实例化
    analyzer = multi_h5ad_analysis(
        adata = adata,
        cfg = args.config,
        od = args.output,
        sample = group_name,
        case_samples = case_samples,
        control_samples = control_samples,
        batch_key = batch_key
    )
    #
    analyzer.preprocess()
    analyzer.run_harmony()
    analyzer.batch_assessment()
    analyzer.neighborhood_and_clustering()
    analyzer.differential_expression()
    # 无对照组(control)时不做实验 vs 对照的组间差异分析
    if control_samples:
        analyzer.sample_differential()
    else:
        utils.print_with_time(f"Group: {group_name} 未提供对照组，跳过样本间差异分析")
    analyzer.adata.write_h5ad(os.path.join(analyzer.od, analyzer.sample + ".group.h5ad"))

if __name__ == "__main__":
    main()

    

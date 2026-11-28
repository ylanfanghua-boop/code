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
import utils
import scanpy as sc
sc.settings.autoshow = False
import matplotlib.pyplot as plt
from matplotlib.colors import is_color_like
import pandas as pd
import numpy as np
import argparse
from scipy.stats import pearsonr
import math
from matplotlib.gridspec import GridSpec
import faulthandler
faulthandler.enable()

class Anndata_analysis:
    def __init__(self, adata, cfg, od, sample) -> None:
        self.adata = adata
        self.cfg = cfg
        self.od = od
        utils.mkfolder(self.od)
        self.sample = sample
    
    def update_adata(self, new_adata):
        if not isinstance(new_adata, type(self.adata)):
            raise ValueError("The new adata object must be the same type as the original.")
        self.adata = new_adata
        utils.print_with_time("adata has been updated.")

    # ---- 空间图 spot 大小（可在 config 里覆盖）--------------------------------
    # config 键：spot_size = 点直径（像素，透传 sc.pl.spatial 的 spot_size）
    #            size      = 点大小倍数（透传 sc.pl.spatial 的 size）
    DEFAULT_SPOT_SIZE = 20
    DEFAULT_SPOT_POINT_SIZE = 5

    def _spot_params(self):
        """从 config 读取空间图点大小，缺省 spot_size=20、size=5（实测该组合点大小合适）。
        返回值非法（非数值/<=0）时回退默认值。结果缓存，避免逐子图重复读配置文件。"""
        cached = getattr(self, '_spot_params_cache', None)
        if cached is not None:
            return cached
        try:
            cfg_dict = utils.ConfigParser(self.cfg).get_all()
        except Exception:
            cfg_dict = {}

        def _num(key, default):
            try:
                v = float(cfg_dict.get(key, default))
            except (TypeError, ValueError):
                return float(default)
            return v if (np.isfinite(v) and v > 0) else float(default)

        self._spot_params_cache = (_num('spot_size', self.DEFAULT_SPOT_SIZE),
                                   _num('size', self.DEFAULT_SPOT_POINT_SIZE))
        return self._spot_params_cache

    def _spatial_kwargs(self, sid, size=None, spot_size=None, img_key="hires", min_radius=5.0):
        """
        构造 sc.pl.spatial 的空间相关参数，确保各模式下 spot 均清晰可见。
        scanpy 点半径公式：circle_radius = size * scale_factor * spot_size * 0.5
          - 真实 H&E 图像模式（uns['spatial'][sid]['real_image']=True，10x Visium/HD）：
            spot 必须与组织图像对齐，因此半径仍按 scanpy 自动解析（等价 size=1）估算；
            自动解析出的半径过小（如 Visium HD 的 2µm bin 在 hires 图上不足 1px）时，
            显式放大 spot_size 使最终半径不小于 min_radius，避免点太小不可见。
            此模式下 config 的 size/spot_size 不生效（否则圈会放大到与 H&E 图像错位）；
            需要时可由调用方显式传入 size / spot_size 覆盖。
          - 坐标占位模式（华大 Stereo，real_image=False）：scale_factor=1，
            半径 = size * spot_size * 0.5，直接取 config 的 size / spot_size
            （默认 5 / 20 → 半径 50px），避免点太小看不清。
        size/spot_size 传 None 表示取 config 值（config 缺省 20 / 5）。
        """
        explicit = (size is not None) or (spot_size is not None)
        cfg_spot, cfg_size = self._spot_params()
        size = cfg_size if size is None else float(size)
        spot_size = cfg_spot if spot_size is None else float(spot_size)
        sp = self.adata.uns.get('spatial', {}).get(sid, {})
        sf = sp.get('scalefactors', {})
        if sp.get('real_image', False):
            # 兼容 images/scalefactors 中缺少 img_key 的情况
            avail = list(sp.get('images', {}).keys()) or [img_key]
            if img_key not in avail:
                img_key = 'hires' if 'hires' in avail else avail[0]
            if not explicit:
                size = 1.0          # 与 H&E 图像对齐：不放大倍数
            scale = float(sf.get('tissue_{}_scalef'.format(img_key),
                                 sf.get('tissue_hires_scalef', 1.0)))
            if not np.isfinite(scale) or scale <= 0:
                scale = 1.0
            spot_fullres = float(sf.get('spot_diameter_fullres', 1.0))
            auto_radius = size * scale * spot_fullres * 0.5
            if auto_radius >= min_radius:
                # 真实 spot 在图像中足够大，交给 scanpy 自动解析即可
                return {'size': size, 'img_key': img_key, 'library_id': sid}
            # HD 等超小 spot：显式放大 spot_size，使最终半径不小于 min_radius
            eff_spot = max(spot_fullres, 2 * min_radius / (size * scale)) if size > 0 else spot_fullres
            return {'size': size, 'spot_size': eff_spot, 'img_key': img_key, 'library_id': sid}
        # 坐标占位模式：spot_size 过小(<=1)时兜底放大，保证可见
        eff_spot = spot_size if spot_size > 1 else float(self.DEFAULT_SPOT_SIZE)
        return {'size': size, 'spot_size': eff_spot, 'img_key': img_key, 'library_id': sid}

    # ------------------------------------------------------------------
    # 空间图样本（library_id）解析
    # ------------------------------------------------------------------
    def _resolve_spatial_samples(self, library_key='orig.ident', context=""):
        """
        解析“可以用于 sc.pl.spatial 的样本”，返回 [(library_id, obs布尔掩码), ...]。

        为什么必须以 uns['spatial'] 的键为准：
            sc.pl.spatial 的 library_id 只能在 adata.uns['spatial'] 的键里取值，
            而 obs[library_key] 里的样本名不一定可靠 —— 例如多样本流程里
            `obs['orig.ident'].astype(CategoricalDtype(categories=new_order))`
            会把不在 -g/config group 中的样本名整列变成 NaN，此时若直接拿
            obs 的唯一值当 library_id，就会报 `KeyError: nan`（本次的报错）。

        同时把三类异常打印出来，避免“静默少画样本 / 空白子图”：
            1) obs[library_key] 出现 NaN（样本名与 group 不一致）；
            2) obs 里有、uns['spatial'] 里没有的样本（这些样本画不出空间图）；
            3) uns['spatial'] 里有、obs 里没有细胞的样本（跳过，避免空 adata 报错）。
        """
        ctx = ("({})".format(context)) if context else ""
        spatial_mapping = self.adata.uns.get('spatial') or {}
        if not spatial_mapping:
            utils.print_with_time(
                "[WARNING] adata.uns['spatial'] 为空，跳过空间图绘制{}".format(ctx))
            return []
        if library_key not in self.adata.obs.columns:
            utils.print_with_time(
                "[WARNING] obs 中不存在列 {}，无法按样本绘制空间图{}".format(library_key, ctx))
            return []
        spatial_keys = [str(k) for k in spatial_mapping.keys()]
        obs_col = self.adata.obs[library_key]
        obs_str = obs_col.astype(str)
        # NaN 检查：样本名被写坏时下游只会看到 KeyError: nan，这里提前说清楚原因
        n_nan = int(obs_col.isna().sum())
        if n_nan > 0:
            utils.print_with_time(
                "[WARNING] obs['{}'] 中有 {} 个细胞（{:.2f}%）的样本名为 NaN{}；"
                "常见原因是 -g/config 的 group 里的样本名与 h5ad 中的不一致"
                "（astype(CategoricalDtype(categories=...)) 会把匹配不上的样本名变成 NaN）。"
                "uns['spatial'] 中的样名为：{}".format(
                    library_key, n_nan, 100.0 * n_nan / max(1, self.adata.n_obs), ctx,
                    spatial_keys))
        # 逐样本求掩码；uns 里没有细胞的样本直接跳过（传空 adata 给 sc.pl.spatial 同样会报错）
        out = []
        n_empty = []
        for sid in spatial_keys:
            mask = (obs_str == sid).values
            if mask.sum() == 0:
                n_empty.append(sid)
                continue
            out.append((sid, mask))
        if n_empty:
            utils.print_with_time(
                "[WARNING] uns['spatial'] 的样本 {} 在 obs['{}'] 中没有细胞，已跳过{}".format(
                    n_empty, library_key, ctx))
        # obs 里有、uns 里没有的样本：空间图不会包含它们，提前提醒
        known = set(spatial_keys)
        seen = set(obs_str[~obs_col.isna()].unique().tolist()) - known
        if seen:
            utils.print_with_time(
                "[WARNING] obs['{}'] 中的样本 {} 在 uns['spatial'] 里没有空间信息，"
                "空间图不会包含这些样本{}".format(library_key, sorted(seen), ctx))
        return out

    def savefig(self, name, dpi=300, output=None):
        """
        保存当前 matplotlib 图像
        参数:
            name: 文件名（不带扩展名）
            dpi: 图像分辨率
            output: 可选，指定输出目录，默认使用 self.od
        """
        save_dir = output if output is not None else self.od
        for fmt in ["png", "pdf"]:
            plt.savefig(os.path.join(save_dir, f"{self.sample}_{name}.{fmt}"),
                        format=fmt, dpi=dpi, bbox_inches='tight')

    # ------------------------------------------------------------------
    # 归一化：可选的“核基因 size factor”归一化（config: SizeFactor_rm）
    # ------------------------------------------------------------------
    # config 键：
    #   SizeFactor_rm         : 计算 size factor 时要剔除的基因集文件（如叶绿体/线粒体/核糖体等高表达基因），
    #                           每行一个基因名；未配置 / 文件不存在 / 与数据无交集时，走原有归一化逻辑。
    #   SizeFactor_target_sum : 可选，归一化目标总和（默认 1e4；填 none/median 用每细胞 size 的中位数，
    #                           等价 scanpy 的 target_sum=None）。
    DEFAULT_SIZE_FACTOR_TARGET_SUM = 1e4
    SIZE_FACTOR_RM_KEY = 'SizeFactor_rm'
    SIZE_FACTOR_TARGET_SUM_KEY = 'SizeFactor_target_sum'

    # ---- 基因集得分（chloroplast_score / mt_score 等）-------------------------
    # config 键：
    #   gene_score        : <指标名>:<基因集文件>，多个用逗号分隔；
    #                       也可每个指标单列一行，键名即 obs 列名（需以 _score 结尾），值=基因集文件
    #   gene_score_filter : <指标名>:<阈值>，多个用逗号分隔；也可用 <指标名>_filter 单列一行
    # 可视化（均只在配置了 gene_score 时输出）：QC 面板自动带上得分列（QC_violin / QC_scatter）、
    #         得分专用小提琴图（gene_score_violin，可按样本或 cluster 分组并标注阈值）、
    #         得分空间分布图（spatial_gene_scores，子图 = 各样本）
    SCORE_KEY_ALIASES = ('gene_score', 'gene_scores', 'score_genes')
    SCORE_FILTER_KEY_ALIASES = ('gene_score_filter', 'gene_scores_filter', 'score_filter')
    SCORE_KEY_SUFFIX = '_score'

    @staticmethod
    def read_gene_set(path):
        """读取基因集文件：每行一个基因名（只取第一列，制表符/逗号分隔），跳过空行与 # 注释行。"""
        genes = set()
        with open(path, 'r', encoding='utf-8') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                genes.add(line.split('\t')[0].split(',')[0].strip())
        genes.discard('')
        return genes

    # ---- 分析用基因名（var_names）来源 ---------------------------------------
    # config 键：gene_name（别名 gene_name_column / gene_name_col / analysis_gene_name）
    #   值 = var 的列名（如 gene_name）→ 用该列作为下游分析的基因名（写入 adata.var_names）
    #   T / true / yes / auto          → 自动探测（仅 real_gene_name，兼容旧行为；找不到则保持 var_names）
    #   gene_id / 空 / F / 0 / none    → 不转换，直接用原 var_names（默认，等价 gene_id）
    # 说明：原始基因名始终保留在 var['gene_id']；基因集匹配同时参考 var_names 与 var 中的
    #       gene_id / gene_name / real_gene_name 等列，因此基因集文件用基因 ID 或基因名都能匹配。
    GENE_NAME_KEY = 'gene_name'
    GENE_NAME_KEY_ALIASES = ('gene_name_column', 'gene_name_col', 'analysis_gene_name')
    GENE_NAME_TRUE_VALUES = ('t', 'true', 'yes', 'y', '1', 'auto', 'auto_gene_name')
    GENE_NAME_FALSE_VALUES = ('', 'f', 'false', 'no', 'n', '0', 'none', 'null', 'nan',
                              'gene_id', 'id', 'var_names', 'orig')
    # 自动探测候选列（顺序 = 优先级）：仅 real_gene_name，即旧版行为（有则用、无则保持 var_names）。
    # 其他列名（gene_name / gene_symbol 等）需在 config 里显式指定，避免悄悄改变下游基因名。
    GENE_NAME_AUTO_CANDIDATES = ('real_gene_name',)
    # 基因集匹配时可参考的 var 列（除 var_names 外，按此顺序做并集匹配）
    GENE_MATCH_COLUMNS = ('real_gene_name', 'gene_name', 'gene_id',
                          'real_gene_name_original', 'gene_name_original')

    @classmethod
    def _gene_present_mask(cls, adata, genes):
        """
        基因是否存在于数据中的布尔掩码（长度 = adata.n_vars；与 adata[:, mask] 直接兼容）。
        匹配范围 = var_names ∪ var 中与基因名相关的列（gene_id / gene_name / real_gene_name 等），
        这样无论 var_names 最终取的是哪一列（gene_id 还是 gene_name），基因集文件里写 ID 还是
        基因名都能匹配上，避免“指定 gene_name 后基因集（线粒体/HVG 增删/SizeFactor_rm）匹配不上”。
        """
        genes = set(str(g) for g in (genes or []))
        present = np.zeros(int(adata.n_vars), dtype=bool)
        if not genes:
            return present
        try:
            present |= np.asarray(pd.Index(adata.var_names).astype(str).isin(genes))
        except Exception:
            pass
        for col in cls.GENE_MATCH_COLUMNS:
            if col in adata.var.columns:
                try:
                    present |= np.asarray(adata.var[col].astype(str).isin(genes))
                except Exception:
                    pass
        return present

    @classmethod
    def _matched_genes(cls, adata, genes):
        """返回基因集中真正匹配到数据的那些基因（保留基因集里的原始写法，便于日志/统计）。"""
        genes = set(str(g) for g in (genes or []))
        if not genes:
            return set()
        found = set()
        try:
            found |= genes & set(pd.Index(adata.var_names).astype(str))
        except Exception:
            pass
        for col in cls.GENE_MATCH_COLUMNS:
            if col in adata.var.columns:
                try:
                    found |= genes & set(adata.var[col].astype(str))
                except Exception:
                    pass
        return found

    # ---- 差异分析表里额外补一列基因标识（`gene` 列保持原样）-------------------
    # 需求：sc.tl.rank_genes_groups 输出的表格 'gene' 列 = var_names 保持不变，
    #       只额外新增一列，补充另一种基因标识：
    #         var_names 是基因 ID（默认）→ 新增 'gene_name'（基因名/符号）
    #         var_names 已是基因名（config gene_name=gene_name）→ 新增 'gene_id'
    #         var 里只有一种标识（没有基因名列）→ 不新增列，只告警
    # 列名可用 config 的 gene_alias_column 覆盖（如 gene2）；
    # 单样本（Anndata_analysis.pipe）与多样本（multi_sample_integrate 的 cluster 差异 /
    # 组间差异）都调用 add_gene_alias()，因此各类 DE 输出表行为一致。
    GENE_ID_COLUMN = 'gene_id'
    GENE_NAME_COLUMN = 'gene_name'
    GENE_ALIAS_KEY_ALIASES = ('gene_alias_column', 'gene_alias_col', 'alias_gene_column')
    GENE_SYMBOL_COLUMNS = ('gene_name', 'real_gene_name',
                           'gene_name_original', 'real_gene_name_original')

    def gene_id_name_frame(self, adata=None):
        """
        返回 index = var_names 的映射表，含 gene_id / gene_name 两列：
          gene_id   = var['gene_id']（原始基因 ID；该列缺失时用 var_names 自身）
          gene_name = var 中的基因名列（gene_name / real_gene_name / *_original，按顺序取第一个；
                      都没有时用 var_names 兜底）
        多 h5ad 合并（outer join）后缺失值会变成 'nan'/'None'/空串，此时用 gene_id 兜底。
        """
        adata = self.adata if adata is None else adata
        if adata is None:
            return pd.DataFrame(columns=[self.GENE_ID_COLUMN, 'gene_name'])
        idx = pd.Index([str(g) for g in adata.var_names])
        var = adata.var
        if self.GENE_ID_COLUMN in var.columns:
            gid = [str(v) for v in var[self.GENE_ID_COLUMN]]
        else:
            gid = list(idx)
        gname = None
        for col in self.GENE_SYMBOL_COLUMNS:
            if col in var.columns:
                gname = [str(v) for v in var[col]]
                break
        if gname is None:
            gname = list(idx)
        bad = ('', 'nan', 'none', 'nat', '<na>')
        gname = [n if n.strip().lower() not in bad else g for n, g in zip(gname, gid)]
        gid = [g.strip() for g in gid]
        return pd.DataFrame({self.GENE_ID_COLUMN: gid, 'gene_name': gname}, index=idx)

    def gene_alias_column(self, adata=None):
        """
        决定差异分析表要额外新增的那一列（`gene` 列之外的另一种基因标识）：
        返回 (列名, {gene: 值})；没有可补充的信息时返回 (None, None)。
          - var_names 就是基因 ID（默认）→ 补充 'gene_name'（基因名/符号）
          - var_names 已是基因名 → 补充 'gene_id'
          - var 里只有一种标识（无基因名列）→ (None, None)，调用方不新增列
        列名可被 config 的 gene_alias_column（别名 gene_alias_col）覆盖，如写成 `gene2`。
        """
        adata = self.adata if adata is None else adata
        if adata is None:
            return None, None
        frame = self.gene_id_name_frame(adata=adata)
        genes = [str(g) for g in adata.var_names]
        ids = list(frame[self.GENE_ID_COLUMN])
        syms = list(frame['gene_name'])
        is_id = (ids == genes)
        is_sym = (syms == genes)
        if is_id and not is_sym:
            name, values = self.GENE_NAME_COLUMN, syms     # gene 列是基因 ID → 补基因名
        elif not is_id:
            name, values = self.GENE_ID_COLUMN, ids        # gene 列是基因名（或第三种）→ 补基因 ID
        else:
            # gene 列既是 ID 又是基因名（var 里只有一种标识）：没有可补充的信息
            utils.print_with_time(
                "[INFO] 差异分析表：var 中只有一种基因标识，不新增额外基因名列（gene 列保持不变）")
            return None, None
        # 列名可用 config 覆盖（如 gene2）
        try:
            cfg_dict = utils.ConfigParser(self.cfg).get_all()
        except Exception:
            cfg_dict = {}
        for key in self.GENE_ALIAS_KEY_ALIASES:
            raw = cfg_dict.get(key)
            if raw is not None and str(raw).strip():
                name = str(raw).strip()
                break
        return name, dict(zip(genes, values))

    def add_gene_alias(self, df, adata=None, gene_col='gene'):
        """
        给差异分析结果表**只新增一列**补充的基因标识（`gene` 列名与内容完全不动）：
            gene 列 = var_names（原样保留）
            新增列 = 'gene_name'（gene 是基因 ID 时）或 'gene_id'（gene 是基因名时），
                     列名可由 config 的 gene_alias_column 覆盖
        新增列插在 gene 列之后；查不到映射的基因用 gene 列原值兜底；
        var 里只有一种标识 / df 为空 / 没有 gene 列时原样返回（不新增列）。
        """
        if df is None or len(df) == 0 or gene_col not in df.columns:
            return df
        name, mapping = self.gene_alias_column(adata=adata)
        if not name:
            return df
        genes = [str(g) for g in df[gene_col]]
        out = df.copy()
        if name in out.columns:      # 已有同名列时先丢掉，避免重复列
            out.drop(columns=[name], inplace=True)
        out[name] = [mapping.get(g, g) for g in genes]
        cols = [c for c in out.columns if c != name]
        pos = cols.index(gene_col) + 1
        return out[cols[:pos] + [name] + cols[pos:]]

    def rank_genes_df(self, result, cluster=None, reference='rest'):
        """
        把 sc.tl.rank_genes_groups 的结果（adata.uns[<key>]）转成统一的差异分析表：
            gene / pts.1 / pts.2 / pvals / pvals_adj / logfoldchanges / cluster
        单样本（pipe）与多样本（cluster 差异 / 组间差异）共用，保证各流程输出表结构一致。

        参数：
            result   : adata.uns[<key>]（rank_genes_groups 输出）
            cluster  : None = cluster 列用组名（cluster 差异）；否则统一填该 cluster（组间差异）
            reference: 'rest' = pts.2 取 pts_rest（该组 vs 其余）；
                       显式组名（组间差异的 'control0'）= pts.2 取该参考组的 pts，
                       参考组不在结果里时记 NA 并告警。

        pts.1 / pts.2 的定义（组间差异）：
            pts.1 = 比较组（实验组）中表达该基因的细胞比例，pts.2 = 参考组（对照组）中的比例。
            两者都**按组名**从结果里取列，绝不按列位置取 —— 结果里 pts 的列序是组名排序，
            取错位置就会出现“pts.1 与 pts.2 完全相同”的假象（历史上就是这么错的）。

        注意：names/scores/logfoldchanges 等是按 **score 排序**的结构化数组，而 pts/pts_rest 是
        DataFrame（index = 全部基因的原始顺序），直接塞进同一个 pd.DataFrame({...}) 会按 pts 的
        index 对齐、把 names 按位置贴上去，导致 gene 列与 pts 列错位 —— 因此统一按基因名 reindex。
        """
        groups = list(result['names'].dtype.names)
        pts_tab = result['pts']
        ref_missing = False
        ref_pts = None
        use_reference = reference not in (None, 'rest')
        if use_reference:
            if isinstance(reference, str) and reference in pts_tab.columns:
                ref_pts = pts_tab[reference]
            else:
                ref_missing = True
        # 参考组自身那一块（参考组 vs 参考组）没有比较意义：它的 pts.1 与 pts.2 必然取自同一列
        # （两列完全相同）、logfoldchanges≈0、pvals≈1。pts 一定包含参考组，而 names 是否包含它
        # 取决于 scanpy 实现/版本；这里统一跳过，避免全量差异表行数翻倍并出现“pts.1 == pts.2”的块。
        skip_group = str(reference) if use_reference else None
        frames = []
        skipped_reference = False
        for group in groups:
            if skip_group is not None and str(group) == skip_group:
                skipped_reference = True
                continue
            genes = result['names'][group]
            pts_1 = pts_tab[group].reindex(genes).to_numpy()
            if ref_missing:
                pts_2 = np.full(len(genes), np.nan)
            elif ref_pts is None:
                pts_2 = result['pts_rest'][group].reindex(genes).to_numpy()
            else:
                pts_2 = ref_pts.reindex(genes).to_numpy()
            if len(pts_1) and np.array_equal(pts_1, pts_2):
                utils.print_with_time(
                    f"[WARNING] 差异分析表：cluster {cluster if cluster is not None else group} 的 "
                    f"pts.1 与 pts.2 完全相同（比较组 {group} vs 参考组 {reference}）——"
                    "通常意味着两组的细胞检出比例一致（高表达/普遍表达的基因）或分组有误，请核对分组")
            frames.append(pd.DataFrame({
                'gene': genes,
                'pts.1': pts_1,
                'pts.2': pts_2,
                'pvals': result['pvals'][group],
                'pvals_adj': result['pvals_adj'][group],
                'logfoldchanges': result['logfoldchanges'][group],
                'cluster': group if cluster is None else cluster,
            }))
        if skipped_reference:
            utils.print_with_time(
                f"[INFO] 差异分析表：已跳过参考组 {reference} 自身那一块"
                "（那部分 pts.1 与 pts.2 必然相同、logfc≈0，无比较意义）")
        if ref_missing:
            utils.print_with_time(
                f"[WARNING] 参考组 {reference} 不在差异分析结果的 pts 列中，pts.2 记为 NA")
        if not frames:
            return pd.DataFrame(columns=['gene', 'pts.1', 'pts.2', 'pvals', 'pvals_adj',
                                         'logfoldchanges', 'cluster'])
        # 一次性 concat，避免按 cluster 反复拼 DataFrame
        return pd.concat(frames, ignore_index=True)

    def resolve_gene_name_column(self, adata=None, cfg_dict=None, verbose=True):
        """
        解析 config 的 gene_name，返回要作为分析基因名的 var 列名；None = 保持原 var_names。
        值语义见类常量 GENE_NAME_* 上方注释；指定的列不存在时告警并回退（保持 var_names）。
        结果按配置缓存，避免重复读配置文件。
        """
        adata = self.adata if adata is None else adata
        if adata is None:
            return None
        if cfg_dict is None:
            cached = getattr(self, '_gene_name_column_cache', None)
            if cached is not None:
                return cached
            try:
                cfg_dict = utils.ConfigParser(self.cfg).get_all()
            except Exception as e:
                utils.print_with_time(f"[WARNING] 读取 config 失败，gene_name 采用默认（保持 var_names）：{e}")
                cfg_dict = {}
        raw = None
        for key in (self.GENE_NAME_KEY,) + self.GENE_NAME_KEY_ALIASES:
            if cfg_dict.get(key) is not None:
                raw = cfg_dict.get(key)
                break
        text = '' if raw is None else str(raw).strip()
        low = text.lower()
        columns = [str(c) for c in adata.var.columns]
        col = None
        if low in self.GENE_NAME_FALSE_VALUES:
            # 默认：不转换，直接用原 var_names（即 gene_id 作为分析基因名）
            col = None
        elif low in self.GENE_NAME_TRUE_VALUES:
            for candidate in self.GENE_NAME_AUTO_CANDIDATES:
                if candidate in adata.var.columns:
                    col = candidate
                    break
            if col is None:
                utils.print_with_time(
                    "[WARNING] gene_name={}，但 var 中没有可用的基因名列（候选：{}），保持原 var_names".format(
                        raw, list(self.GENE_NAME_AUTO_CANDIDATES)))
        elif text in columns:
            col = text
        else:
            utils.print_with_time(
                "[WARNING] gene_name 指定的列 '{}' 不在 adata.var 中（可用列：{}），保持原 var_names".format(
                    text, columns))
        if verbose:
            utils.print_with_time(
                "[INFO] 分析基因名 gene_name={!r} → {}".format(
                    raw, ("使用 var 列 '{}'".format(col) if col else "保持原 var_names（默认 gene_id）")))
        if cfg_dict is not None and hasattr(self, 'cfg'):
            self._gene_name_column_cache = col
        return col

    def set_analysis_gene_names(self, adata=None, cfg_dict=None, verbose=True):
        """
        按 config 的 gene_name 决定 adata.var_names 取 var 的哪一列（默认 gene_id = 不转换）。
        返回实际使用的列名；None 表示保持原 var_names。
        副作用：原始基因名保留到 var['gene_id']（该列已存在则不覆盖）；被用作 var_names 的列改名为
        '<列名>_original'（避免与索引名冲突）；重命名后 var_names_make_unique()。
        """
        adata = self.adata if adata is None else adata
        if adata is None:
            return None
        col = self.resolve_gene_name_column(adata=adata, cfg_dict=cfg_dict, verbose=verbose)
        # 原始基因名（gene_id）始终保留一份，保证按 ID 的基因集仍能匹配
        if 'gene_id' not in adata.var.columns:
            adata.var['gene_id'] = np.asarray(adata.var_names).astype(str)
        if col is None:
            if verbose:
                utils.print_with_time("[INFO] 分析基因名：保持原 var_names（默认，等价 gene_id）")
            return None
        adata.var_names = adata.var[col].astype(str)
        # 避免 var 列名与索引名重名（写 h5ad 时容易出问题）
        new_col = col + '_original'
        if new_col not in adata.var.columns:
            adata.var.rename(columns={col: new_col}, inplace=True)
        adata.var.index.name = None
        adata.var_names_make_unique()
        if verbose:
            utils.print_with_time(
                "[INFO] 分析基因名已设置为 var 列 '{}'（原基因名保留在 var['gene_id']）".format(col))
        return col

    @staticmethod
    def sanitize_nonfinite(X, fill=0.0):
        """
        把表达矩阵中的 NaN/Inf 替换为 fill（稀疏 / 稠密矩阵都真正生效），返回 (矩阵, 被替换的元素个数)。

        为什么不用 np.nan_to_num：
            np.nan_to_num 对 scipy 稀疏矩阵是**空操作**——它先做 np.array(X, subok=True)，
            稀疏矩阵会变成 0 维 object 数组（dtype 非 inexact），函数直接原样返回；
            而归一化后的表达矩阵（log1p(稀疏 counts)）通常就是稀疏矩阵，
            因此旧写法等于没有替换任何 NaN/Inf，它们会一路带进 scale / PCA 与差异分析表
            （表现为 pvals 整列 NaN、图里出现空白点）。

        没有非有限值时返回原对象（不产生额外拷贝）。
        """
        if X is None:
            return X, 0
        try:
            import scipy.sparse as _sp
            is_sparse = _sp.issparse(X)
        except Exception:                       # 极端情况下 scipy 不可用，退回鸭子类型判断
            is_sparse = hasattr(X, 'tocsr')
        if is_sparse:
            mat = X if getattr(X, 'format', None) == 'csr' else X.tocsr()
            bad = ~np.isfinite(mat.data)
            n_bad = int(np.count_nonzero(bad))
            if n_bad:
                mat = mat.copy()
                mat.data[bad] = fill
            return mat, n_bad
        arr = np.asarray(X)
        if not np.issubdtype(arr.dtype, np.inexact):
            return arr, 0
        bad = ~np.isfinite(arr)
        n_bad = int(np.count_nonzero(bad))
        if n_bad:
            arr = np.where(bad, fill, arr).astype(arr.dtype, copy=False)
        return arr, n_bad

    def get_size_factor_rm_genes(self, key=None):
        """
        从 config 读取 size factor 排除基因集（SizeFactor_rm）文件路径并加载基因列表。
        返回 (path, genes)：未配置时 (None, None)；文件不存在/为空时 (path, None)（调用方回退默认归一化）。
        """
        key = key or self.SIZE_FACTOR_RM_KEY
        try:
            path = utils.ConfigParser(self.cfg).get(key, None)
        except Exception as e:
            utils.print_with_time(f"[WARNING] 读取 config 失败，无法获取 {key}: {e}")
            return None, None
        if path is None:
            return None, None
        path = str(path).strip()
        if not path:
            return None, None
        if not os.path.exists(path):
            utils.print_with_time(f"[WARNING] {key} 指定文件不存在：{path}，改用默认归一化")
            return path, None
        try:
            genes = self.read_gene_set(path)
        except Exception as e:
            utils.print_with_time(f"[WARNING] {key} 文件读取失败：{path} ({e})，改用默认归一化")
            return path, None
        if not genes:
            utils.print_with_time(f"[WARNING] {key} 文件为空：{path}，改用默认归一化")
            return path, None
        return path, genes

    def normalize_total_by_nuclear_genes(self, adata=None, target_sum=None, key=None,
                                         target_sum_key=None, verbose=True):
        """
        “核基因 size factor”归一化（单样本/多样本共用）：
          1) 读取 config 的 SizeFactor_rm 指定基因集（叶绿体/线粒体/核糖体等高表达基因）；
          2) size factor = 每个细胞在“核基因”（全部基因剔除上述基因集后剩余、且存在于数据中的基因）
             上的 count 总和；
          3) 用该 size factor 归一化**全部基因**（包含被排除的基因）：
                X = X / size_factor * target_sum
          4) log1p / scale 等“标准化”仍由调用方在归一化之后执行。

        参数：
            adata          : 待归一化对象，默认 self.adata（要求 adata.X 为原始 counts）
            target_sum     : 归一化目标总和；None 时读 config 的 SizeFactor_target_sum
                             （缺省 1e4；配成 none/median 则用每细胞 size 的中位数）
            verbose        : 是否打印日志
        返回：
            True  = 已按核基因 size factor 归一化
            False = 未配置 SizeFactor_rm（或无效），调用方应走原有归一化逻辑
        """
        adata = self.adata if adata is None else adata
        path, genes = self.get_size_factor_rm_genes(key=key)
        if not genes:
            return False
        # 基因集与数据的交集：var_names ∪ var 中的 gene_id/gene_name/real_gene_name 等列
        present = self._gene_present_mask(adata, genes)
        keep_idx = np.where(~present)[0]
        n_keep = int(len(keep_idx))
        if n_keep == 0 or n_keep == adata.n_vars:
            utils.print_with_time(
                f"[WARNING] SizeFactor_rm 基因与数据无有效交集（核基因数={n_keep}/{adata.n_vars}），改用默认归一化")
            return False
        # 目标总和
        use_median = False
        ts = target_sum
        if ts is None:
            configured = None
            try:
                configured = utils.ConfigParser(self.cfg).get(target_sum_key or self.SIZE_FACTOR_TARGET_SUM_KEY, None)
            except Exception:
                configured = None
            if configured is None:
                ts = float(self.DEFAULT_SIZE_FACTOR_TARGET_SUM)
            else:
                m = str(configured).strip().lower()
                if m in ('', 'none', 'null', 'median'):
                    use_median = True        # 等价 scanpy 的 target_sum=None（用 size 的中位数）
                    ts = 0.0                 # 占位，下面用 size 中位数覆盖
                else:
                    try:
                        ts = float(m)
                    except ValueError:
                        utils.print_with_time(
                            f"[WARNING] 无法识别 {self.SIZE_FACTOR_TARGET_SUM_KEY}='{configured}'，"
                            f"回退 {self.DEFAULT_SIZE_FACTOR_TARGET_SUM}")
                        ts = float(self.DEFAULT_SIZE_FACTOR_TARGET_SUM)
        # 核基因 count 总和 = size factor
        X = adata.X
        size = np.asarray(X[:, keep_idx].sum(axis=1)).ravel().astype(np.float64)
        zero_mask = size <= 0
        if zero_mask.any():
            utils.print_with_time(f"[WARNING] {int(zero_mask.sum())} 个细胞的核基因 count 为 0，其 size factor 置 1")
            size[zero_mask] = 1.0
        if use_median:
            ts = float(np.median(size))
        # 用核基因 size factor 归一化全部基因
        factor = (ts / size)[:, None]
        if hasattr(X, 'multiply'):          # 稀疏矩阵（scipy.sparse）
            Xn = X.multiply(factor)
            if hasattr(Xn, 'tocsr'):
                Xn = Xn.tocsr()
        else:
            Xn = X * factor
        adata.X = Xn
        adata.obs['size_factor'] = size
        try:
            adata.uns[self.SIZE_FACTOR_RM_KEY] = {
                'file': str(path),
                'n_excluded': int(adata.n_vars - n_keep),
                'n_nuclear': n_keep,
                'target_sum': float(ts),
            }
        except Exception:
            pass
        if verbose:
            utils.print_with_time(
                f"SizeFactor_rm 归一化：剔除 {adata.n_vars - n_keep} 个基因（保留核基因 {n_keep} 个）计算 size factor，"
                f"对全部基因归一化，target_sum={ts}，基因集={path}")
        return True

    # ------------------------------------------------------------------
    # 基因集得分（chloroplast_score / mt_score 等）：计算 + 按阈值过滤
    # ------------------------------------------------------------------
    # 得分 = 每个细胞在该基因集上的 count 之和 / 该细胞全部基因 count 之和（0~1）；
    # 未配置阈值时不过滤（默认）。配置写法见类常量 SCORE_KEY_ALIASES 上方注释与 config/config.txt。
    @staticmethod
    def split_score_items(value):
        """
        解析 '<指标名>:<值>[,<指标名>:<值>...]' 形式的配置值（逗号/分号/换行分隔）。
        返回 [(指标名, 值), ...]；无法解析的片段告警并跳过。
        """
        items = []
        text = str(value).replace(';', ',').replace('\n', ',')
        for chunk in text.split(','):
            chunk = chunk.strip()
            if not chunk:
                continue
            sep = ':' if ':' in chunk else ('=' if '=' in chunk else None)
            if sep is None:
                utils.print_with_time(
                    f"[WARNING] 无法解析基因集得分配置片段：{chunk}（应形如 指标名:文件路径）")
                continue
            name, val = chunk.split(sep, 1)
            name, val = name.strip(), val.strip()
            if name and val:
                items.append((name, val))
            else:
                utils.print_with_time(
                    f"[WARNING] 无法解析基因集得分配置片段：{chunk}（应形如 指标名:文件路径）")
        return items

    @staticmethod
    def _parse_score_threshold(value):
        """阈值字符串 -> (float|None, 非法原值|None)。空/none/null/na/nan/F=false 表示不过滤。"""
        if value is None:
            return None, None
        text = str(value).strip()
        if text == '' or text.lower() in ('none', 'null', 'na', 'nan', 'f', 'false'):
            return None, None
        try:
            return float(text), None
        except ValueError:
            return None, text

    def parse_gene_score_config(self, cfg_dict=None):
        """
        解析 config 里的基因集得分配置，返回有序列表：
            [{'name': 指标名, 'file': 基因集文件, 'threshold': float|None, 'genes': set}, ...]
        支持两种写法（可混用）：
          1) gene_score\t<指标名>:<文件>[,<指标名>:<文件>...]
          2) <指标名>_score\t<文件>        （键名即 obs 列名，须以 _score 结尾）
        阈值（默认不过滤，得分 > 阈值 的细胞会被剔除）优先级：
          <指标名>_filter / <指标名>_threshold / <指标名>_max  >  gene_score_filter 里的 <指标名>
        未配置时返回 []；文件不存在/为空时告警并跳过该指标。结果缓存，避免逐图重复读文件。
        """
        cfg_from_file = cfg_dict is None
        if cfg_from_file:
            cached = getattr(self, '_gene_score_specs_cache', None)
            if cached is not None:
                return [dict(s) for s in cached]
            try:
                cfg_dict = utils.ConfigParser(self.cfg).get_all()
            except Exception as e:
                utils.print_with_time(f"[WARNING] 读取 config 失败，无法解析 gene_score：{e}")
                cfg_dict = {}
        specs = []
        seen = set()

        def _add(name, path):
            if name in seen:
                utils.print_with_time(f"[WARNING] 基因集得分指标 {name} 重复配置，保留先出现的一份")
                return
            seen.add(name)
            specs.append({'name': name, 'file': str(path).strip(), 'threshold': None, 'genes': None})

        # 写法一：gene_score 一行写多个指标
        for key in self.SCORE_KEY_ALIASES:
            raw = cfg_dict.get(key)
            if raw:
                for name, path in self.split_score_items(raw):
                    _add(name, path)
        # 写法二：<指标名>_score 每个指标一行
        for key, val in cfg_dict.items():
            if key in self.SCORE_KEY_ALIASES or key in self.SCORE_FILTER_KEY_ALIASES:
                continue
            if key.endswith(self.SCORE_KEY_SUFFIX) and val is not None and str(val).strip():
                _add(key, val)
        if not specs:
            utils.print_with_time("[INFO] 未配置 gene_score（基因集得分），跳过相关计算")
            if cfg_from_file:
                self._gene_score_specs_cache = []
            return []
        # 聚合阈值：gene_score_filter = <指标名>:<阈值>[,...]
        agg_filters = {}
        for key in self.SCORE_FILTER_KEY_ALIASES:
            raw = cfg_dict.get(key)
            if raw:
                for name, val in self.split_score_items(raw):
                    agg_filters[name] = val
        # 逐指标：解析阈值 + 读取基因集
        valid = []
        for spec in specs:
            name, path = spec['name'], spec['file']
            raw = None
            for suffix in ('_filter', '_threshold', '_max'):
                if cfg_dict.get(name + suffix) is not None:
                    raw = cfg_dict.get(name + suffix)
                    break
            if raw is None:
                raw = agg_filters.get(name)
            threshold, bad = self._parse_score_threshold(raw)
            if bad is not None:
                utils.print_with_time(
                    f"[WARNING] 基因集得分 {name} 的阈值 '{bad}' 无法识别，该指标不做过滤")
            spec['threshold'] = threshold
            if not os.path.exists(path):
                utils.print_with_time(f"[WARNING] 基因集得分 {name} 的基因集文件不存在：{path}，跳过该指标")
                continue
            try:
                genes = self.read_gene_set(path)
            except Exception as e:
                utils.print_with_time(
                    f"[WARNING] 基因集得分 {name} 的基因集读取失败：{path}（{e}），跳过该指标")
                continue
            if not genes:
                utils.print_with_time(f"[WARNING] 基因集得分 {name} 的基因集为空：{path}，跳过该指标")
                continue
            spec['genes'] = genes
            valid.append(spec)
        if cfg_from_file:
            self._gene_score_specs_cache = [dict(s) for s in valid]
        return valid

    def _gene_score_columns(self, adata=None):
        """当前对象中由 gene_score 生成的 obs 列（按配置顺序；未配置/列不存在则忽略）。"""
        adata = self.adata if adata is None else adata
        if adata is None:
            return []
        try:
            return [s['name'] for s in self.parse_gene_score_config() if s['name'] in adata.obs.columns]
        except Exception:
            return []

    def ensure_gene_scores(self, adata=None, verbose=True):
        """
        确保 config 里配置的 gene_score 指标都已经算在 obs 里（缺哪个补算哪个；未配置则什么都不做）。
        返回配置中的指标名列表（配置顺序）。

        用途：多样本整合（multi）时得分通常已由单样本流程写入 obs 并随 h5ad 带过来，
        但若列缺失（合并丢列 / 直接跑 multi），需要在归一化之前用 counts 补算一次。
        """
        adata = self.adata if adata is None else adata
        specs = self.parse_gene_score_config()
        if not specs or adata is None:
            return []
        names = [s['name'] for s in specs]
        missing = [s for s in specs if s['name'] not in adata.obs.columns]
        if not missing:
            if verbose:
                utils.print_with_time("[INFO] 基因集得分已存在（obs）：" + ", ".join(names) + "，跳过重复计算")
            return names
        utils.print_with_time("[INFO] 基因集得分补充计算：" + ", ".join(s['name'] for s in missing))
        self.calculate_gene_scores(adata=adata, specs=missing, verbose=verbose)
        return names

    def calculate_gene_scores(self, adata=None, specs=None, layer=None, verbose=True):
        """
        按 config 的 gene_score 配置计算基因集得分并写入 obs（obs 列名 = 指标名）：
            得分 = 该细胞在基因集上的 count 之和 / 该细胞全部基因 count 之和（0~1）

        参数：
            adata : 目标对象，默认 self.adata
            specs : 指标配置（默认从 config 解析）；也可直接传 [{'name':..., 'file'/'genes':...}]
            layer : 计算得分的表达矩阵层，None = adata.X（默认；请在归一化之前调用；
                    若在归一化之后调用，应显式传 'counts' 才对应原始 counts）
        返回：summary DataFrame（指标/文件/阈值/匹配基因数/均值/中位数）；未配置时返回空 DataFrame
        """
        adata = self.adata if adata is None else adata
        if specs is None:
            specs = self.parse_gene_score_config()
        if not specs:
            if verbose:
                utils.print_with_time("[INFO] 未配置 gene_score，跳过基因集得分计算")
            return pd.DataFrame()
        if layer is not None and layer not in adata.layers:
            utils.print_with_time(f"[WARNING] 层 {layer} 不存在，基因集得分改用 adata.X 计算")
            layer = None
        X = adata.X if layer is None else adata.layers[layer]
        total = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)
        zero_mask = total <= 0
        if zero_mask.any():
            total = np.where(zero_mask, 1.0, total)
        rows = []
        for spec in specs:
            name = spec['name']
            genes = spec.get('genes')
            if genes is None:
                path = spec.get('file')
                genes = self.read_gene_set(path) if (path and os.path.exists(path)) else set()
            # 基因集与数据的交集：var_names ∪ var 中的 gene_id/gene_name/real_gene_name 等列
            present = self._gene_present_mask(adata, genes)
            n_gene = int(present.sum())
            if n_gene == 0:
                utils.print_with_time(
                    f"[WARNING] 基因集得分 {name} 的基因与数据无交集（基因集 {len(genes)} 个基因），跳过该指标")
                continue
            counts = np.asarray(X[:, np.where(present)[0]].sum(axis=1)).ravel().astype(np.float64)
            score = counts / total
            score[zero_mask] = 0.0
            adata.obs[name] = score
            spec['n_genes_matched'] = n_gene
            rows.append({
                'metric': name,
                'file': spec.get('file'),
                'threshold': spec.get('threshold'),
                'n_genes_in_set': int(len(genes)),
                'n_genes_matched': n_gene,
                'mean_score': float(np.mean(score)),
                'median_score': float(np.median(score)),
            })
            if verbose:
                thr_txt = "，阈值 {}（超过则过滤）".format(spec['threshold']) \
                    if spec.get('threshold') is not None else "，未设置过滤阈值"
                utils.print_with_time(
                    "[INFO] 基因集得分 {}：匹配基因 {}/{}，均值 {:.4f}，中位数 {:.4f}{}".format(
                        name, n_gene, len(genes), float(np.mean(score)), float(np.median(score)), thr_txt))
        return pd.DataFrame(rows)

    def filter_cells_by_gene_score(self, adata=None, specs=None, output=None,
                                   prefix=None, write=True, verbose=True):
        """
        按 config 配置的阈值过滤细胞：得分 > 阈值的细胞被剔除（未配置阈值 = 不过滤，默认）。
        返回过滤后的 adata（无阈值 / 无细胞被剔除时原样返回传入对象，不复制），并写出
        {prefix}_gene_score_summary.tsv（指标、基因集、阈值、得分统计、过滤前后细胞数）。
        """
        adata = self.adata if adata is None else adata
        if specs is None:
            specs = self.parse_gene_score_config()
        specs = [s for s in specs if s.get('threshold') is not None]
        if not specs:
            if verbose:
                utils.print_with_time("[INFO] 未配置基因集得分阈值（gene_score_filter），跳过按得分过滤")
            return adata
        n_before = int(adata.n_obs)
        keep = np.ones(n_before, dtype=bool)
        rows = []
        for spec in specs:
            name = spec['name']
            if name not in adata.obs.columns:
                utils.print_with_time(f"[WARNING] obs 中不存在得分列 {name}，跳过该指标的过滤")
                continue
            thr = float(spec['threshold'])
            score = np.asarray(adata.obs[name]).astype(np.float64)
            hit = score > thr          # True = 超过阈值，需剔除
            keep &= ~hit
            rows.append({
                'metric': name,
                'file': spec.get('file'),
                'n_genes_in_set': int(len(spec.get('genes') or [])),
                'threshold': thr,
                'mean_score': float(np.mean(score)),
                'median_score': float(np.median(score)),
                'n_cells_before': n_before,
                'n_cells_removed': int(hit.sum()),
                'n_cells_after': int((~hit).sum()),
            })
            utils.print_with_time(
                "[INFO] 基因集得分过滤 {}：{} > {} 的细胞 {} 个被剔除".format(name, name, thr, int(hit.sum())))
        n_removed = int((~keep).sum())
        if n_removed > 0:
            utils.print_with_time(
                "[INFO] 基因集得分过滤：共剔除 {}/{} 个细胞，剩余 {} 个".format(
                    n_removed, n_before, int(keep.sum())))
        elif verbose:
            utils.print_with_time("[INFO] 基因集得分过滤：没有细胞超过阈值，细胞数不变")
        summary = pd.DataFrame(rows)
        if write and not summary.empty:
            od = output if output is not None else self.od
            utils.mkfolder(od)
            pfx = prefix if prefix is not None else self.sample
            out_file = os.path.join(od, pfx + "_gene_score_summary.tsv")
            summary.to_csv(out_file, sep='\t', index=False, float_format='%.6g')
            utils.print_with_time("[INFO] 基因集得分统计表已输出：" + out_file)
        if n_removed == 0:
            return adata
        if int(keep.sum()) == 0:
            utils.print_with_time("[WARNING] 基因集得分过滤后无细胞保留，跳过过滤（保持原对象）")
            return adata
        return adata[keep, :].copy()

    def spatial_gene_scores(self, columns=None, output=None, library_key='orig.ident',
                            img_key="hires", vmin=None, vmax=None,
                            figsize=(6, 6), dpi=300):
        """
        把基因集得分按样本画空间图（每个指标一张图，子图 = 各样本），便于判断阈值是否合适。
        columns 缺省 = config gene_score 配置且已计算出的 obs 列；未配置时直接跳过。
        """
        columns = columns if columns is not None else self._gene_score_columns()
        columns = [c for c in columns if c in self.adata.obs.columns]
        if not columns:
            utils.print_with_time("[INFO] 未配置 gene_score（或得分列不存在），跳过基因集得分空间图")
            return
        if not self.adata.uns.get('spatial'):
            utils.print_with_time("[WARNING] adata.uns['spatial'] 为空，跳过基因集得分空间图")
            return
        if library_key not in self.adata.obs.columns:
            utils.print_with_time(
                "[WARNING] obs 中不存在列 {}，跳过基因集得分空间图".format(library_key))
            return
        sample_str = self.adata.obs[library_key].astype(str)
        # 沿用 uns['spatial'] 的样本顺序，且只保留 obs 中确有细胞的样本
        library_ids = [str(sid) for sid in self.adata.uns['spatial'].keys()
                       if (sample_str == str(sid)).any()]
        if not library_ids:
            utils.print_with_time(
                "[WARNING] uns['spatial'] 中的样本在 obs 中没有细胞，跳过基因集得分空间图")
            return
        od = output if output is not None else self.od
        n = len(library_ids)
        for col in columns:
            fig, axes = plt.subplots(1, n, figsize=(figsize[0] * n, figsize[1]),
                                     dpi=dpi, constrained_layout=True)
            axes = np.atleast_1d(axes).ravel()
            for i, sid in enumerate(library_ids):
                adata_sub = self.adata[sample_str == sid, :]
                kw = self._spatial_kwargs(sid, img_key=img_key)
                sc.pl.spatial(
                    adata_sub,
                    color=col,
                    vmin=vmin,
                    vmax=vmax,
                    ax=axes[i],
                    show=False,
                    title=str(sid),
                    **kw
                )
            self.savefig("gene_score_{}_spatial".format(col), dpi=dpi, output=od)
            plt.close(fig)

    def gene_score_violin(self, columns=None, groupby=None, output=None, suffix="",
                          figsize=(6, 5), dpi=300, rotation=45, show_threshold=True):
        """
        基因集得分小提琴图（每个指标一张图），与空间分布图（spatial_gene_scores）配合，
        用于判断得分分布是否合理、过滤阈值定在哪里合适。

        参数：
            columns        : 要画的得分列；缺省 = config gene_score 配置且已在 obs 中的列
            groupby        : 分组列；缺省优先用样本列 orig.ident（每个样本一个 violin），
                             也可传 cluster 列（如 leiden_0.2）看得分是否与 cluster 相关
            suffix         : 文件名后缀（如 "_by_cluster"），避免同名覆盖
            show_threshold : 配置了过滤阈值时在图上画一条红色虚线标注阈值
        未配置 gene_score（或得分列不存在）时直接跳过，不中断流程。
        输出：{sample}_gene_score_<指标>_violin<suffix>.png/pdf
        """
        columns = columns if columns is not None else self._gene_score_columns()
        columns = [c for c in columns if c in self.adata.obs.columns]
        if not columns:
            utils.print_with_time("[INFO] 未配置 gene_score（或得分列不存在），跳过基因集得分小提琴图")
            return
        if groupby is None or groupby not in self.adata.obs.columns:
            if groupby is not None:
                utils.print_with_time(
                    "[WARNING] obs 中不存在列 {}，基因集得分小提琴图改用样本列 orig.ident".format(groupby))
            # 默认按样本分组（orig.ident）；没有该列时退化为不分组
            groupby = 'orig.ident' if 'orig.ident' in self.adata.obs.columns else None
        # 各指标的过滤阈值（仅配置了阈值才画虚线）
        thresholds = {}
        try:
            for spec in self.parse_gene_score_config():
                if spec.get('threshold') is not None:
                    thresholds[spec['name']] = float(spec['threshold'])
        except Exception as e:
            utils.print_with_time("[WARNING] 读取基因集得分阈值失败：{}".format(e))
        od = output if output is not None else self.od
        utils.mkfolder(od)
        for col in columns:
            fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
            try:
                sc.pl.violin(self.adata, keys=col, groupby=groupby, stripplot=False,
                             rotation=rotation, ax=ax, show=False)
            except Exception as e:
                plt.close(fig)
                utils.print_with_time(
                    "[WARNING] 基因集得分 {} 小提琴图绘制失败：{}".format(col, e))
                continue
            if groupby is None:      # 不分组时 scanpy 不写 x 轴标签，用样本名兜底
                ax.set_xlabel(self.sample)
            thr = thresholds.get(col)
            if show_threshold and thr is not None:
                ax.axhline(thr, color='red', linestyle='--', linewidth=1,
                           label="过滤阈值 {}".format(thr))
                ax.legend(frameon=False, fontsize=8, loc='upper right')
            ax.set_title("{}（by {}）".format(col, groupby) if groupby else col, fontsize=10)
            fig.tight_layout()
            self.savefig("gene_score_{}_violin{}".format(col, suffix), dpi=dpi, output=od)
            plt.close(fig)
            # 分组统计（细胞数 / 均值 / 中位数）写日志，便于定量判断阈值
            if groupby:
                try:
                    stat = (self.adata.obs[[groupby, col]]
                            .groupby(groupby, observed=True)[col]
                            .agg(['count', 'mean', 'median']))
                    utils.print_with_time(
                        "[INFO] 基因集得分 {} 分组统计（by {}，阈值={}）：\n{}".format(
                            col, groupby, '无' if thr is None else thr, stat.to_string()))
                except Exception as e:
                    utils.print_with_time(
                        "[WARNING] 基因集得分 {} 分组统计失败：{}".format(col, e))

    #非模式物种分析全局高表达基因影响下游结果，改成只计算基因不删除（考虑高表达基因是细胞本身表达特征）
    def filter_global_high_expression_genes(
        self, 
        output, 
        top_percent=0.01, 
        filename="_rm_high_expression_genes.xlsx", 
        #layer='counts', 
        quantile=0.99
    ):
        """
        过滤全局高表达基因
        
        参数:
            adata: AnnData对象
            top_percent: 过滤 top 百分比的高表达基因 (暂时可用分位数替代)
            output: 输出目录
            filename: 输出被过滤基因的文件名
            layer: 使用的层，默认 'counts'
            quantile: 分位数阈值 (0~1)
        
        返回:
            adata_filtered: 过滤后的 AnnData
        """
        # 创建输出目录
        utils.mkfolder(output)
        # 取表达矩阵
        X = self.adata.X.toarray()# if not isinstance(self.adata.layers[layer], np.ndarray) else self.adata.layers[layer]
        # 计算每个基因的分位数
        gene_quantile = np.quantile(X, quantile, axis=0)  # axis=0 按基因计算
        # 选择分位数低于阈值的基因
        threshold = np.quantile(gene_quantile, 1 - top_percent)  # top_percent 高表达基因过滤
        keep_mask = gene_quantile <= threshold
        filtered_genes = self.adata.var_names[~keep_mask]  # 被过滤的基因
        # 保存被过滤基因
        df = pd.DataFrame({'Gene': filtered_genes})
        df.to_excel(os.path.join(output, self.sample + filename), index=False)
        # 返回过滤后的 AnnData
        #adata_filtered = self.adata[:, keep_mask].copy()
        adata_filtered = self.adata.copy()
        adata_filtered.uns['filter_global_high_expression_genes'] =  filtered_genes.to_list()
        adata_filtered.layers['rm_global_high_expression_counts'] = self.adata.X.copy()
        utils.print_with_time(f"过滤掉 {len(filtered_genes)} 个高表达基因，剩余 {adata_filtered.n_vars} 个基因")
        #
        self.adata.layers["counts"] = self.adata.X.copy()
        sc.pp.normalize_total(adata_filtered, target_sum=1e4, inplace = True)
        self.adata.layers["data"] = self.adata.X.copy()
        return adata_filtered,filtered_genes,self.adata#暂时输出3个对象吧，后面再缩减变量

    #模式物种分析全局高表达基因影可视化，用来排查是否基因全局高表达
    def spatial_global_high_expression_genes(
        self,
        output,
        high_expr_genes,
        group_size=10,
        leiden_key=None,
        library_key='orig.ident',
        size=None,
        spot_size=None,
        img_key="hires",
        use_raw=False,
        layer="data",
        v_min = 0,
        vmax=2,
        figsize=(6, 6),
        dpi=100
    ):
        """
        将高表达基因分组绘制空间表达图
        参数:
        high_expr_genes -- 高表达基因列表
        group_size -- 每组基因数量 (默认10)
        leiden_key -- 聚类列名 (可选)
        library_key -- 样本ID列名 (默认'orig.ident')
        """
        # 样本（library_id）以 uns['spatial'] 的键为准（obs 里的样本名可能是 NaN），
        # 详见 _resolve_spatial_samples
        samples = self._resolve_spatial_samples(library_key, context="global_HEG")
        if not samples:
            return
        library_ids = [sid for sid, _mask in samples]
        sample_masks = dict(samples)
        # 将基因列表分组
        gene_groups = [
            high_expr_genes[i:i + group_size] 
            for i in range(0, len(high_expr_genes), group_size)
        ]
        # 添加leiden聚类结果（如果提供）
        if leiden_key:
            for group in gene_groups:
                group.insert(0, leiden_key)
        # 遍历每个基因组
        for idx, gene_group in enumerate(gene_groups):
            # 计算该组的基因范围
            start_idx = idx * group_size + 1
            end_idx = min((idx + 1) * group_size, len(high_expr_genes))
            group_name = f"{start_idx}_{end_idx}"
            # 计算子图布局
            n_genes = len(gene_group)
            n_cols = min(5, n_genes)  # 每行最多5列
            n_rows = math.ceil(n_genes / n_cols)
            # 创建画布
            fig = plt.figure(
                figsize=(figsize[0] * n_cols, figsize[1] * n_rows),
                dpi=dpi
            )
            fig.suptitle(f"Genes {start_idx}-{end_idx}", fontsize=16)
            gs = GridSpec(n_rows, n_cols, figure=fig)
            # 遍历所有样本和当前组的基因
            plot_idx = 0
            for sid in library_ids:
                # 提取当前样本的数据
                adata_sub = self.adata[sample_masks[sid], :]
                for gene in gene_group:
                    # 计算当前子图的位置
                    row = plot_idx // n_cols
                    col = plot_idx % n_cols
                    # 创建子图
                    ax = fig.add_subplot(gs[row, col])
                    # 绘制空间表达图
                    kw = self._spatial_kwargs(sid, size=size, spot_size=spot_size, img_key=img_key)
                    sc.pl.spatial(
                        adata_sub,
                        color=gene,
                        use_raw=use_raw,
                        layer=layer,
                        vmax=vmax,
                        vmin = v_min,
                        ax=ax,
                        show=False,
                        title=f"{sid}: {gene}",
                        **kw
                    )
                    plot_idx += 1
            plt.tight_layout(rect=[0, 0, 1, 0.96])
            self.savefig(f"genes_{group_name}_spatial",output = output)
            plt.close(fig)  # 关闭图形释放内存
     
    def MT_calcu_bp(self):
        cfg_dict = utils.ConfigParser(self.cfg).get_all()
        if 'mito_gene' in cfg_dict:
            mito_gene = pd.read_csv(cfg_dict['mito_gene'],header=None)
            mito_counts = self.adata[:, mito_gene.iloc[:,0].to_list()].X
            mito_counts = mito_counts.toarray() if isinstance(mito_counts, np.ndarray) else mito_counts
            # 获取每个细胞的总表达量
            total_counts = self.adata.X.sum(axis=1)
            # 计算每个细胞的线粒体基因表达比例
            mito_ratio = mito_counts.sum(axis=1) / total_counts
            self.adata.obs['pct_counts_mt'] = mito_ratio
            return(self.adata)

    def MT_calcu(self):
        cfg_dict = utils.ConfigParser(self.cfg).get_all()
        if 'mito_gene' in cfg_dict:
            mito_gene = pd.read_csv(
                cfg_dict['mito_gene'],
                header=None
            )[0].astype(str).tolist()
            # 匹配 var_names ∪ var 中的 gene_id/gene_name/real_gene_name 等列：
            # 无论分析基因名取哪一列，按基因 ID 写的线粒体基因集都能匹配
            mito_mask = self._gene_present_mask(self.adata, mito_gene)
            if not bool(np.any(mito_mask)):
                raise ValueError(
                    "No mitochondrial genes found in adata (var_names / gene_id / gene_name)")
            mito_counts = self.adata[:, mito_mask].X
            if not isinstance(mito_counts, np.ndarray):
                mito_counts = mito_counts.toarray()
            total_counts = np.array(self.adata.X.sum(axis=1)).flatten()
            mito_ratio = mito_counts.sum(axis=1) / total_counts
            self.adata.obs['pct_counts_mt'] = mito_ratio
        return self.adata

    def QC_violin(self, filter = None):
        # 小提琴图展示的 QC 指标：total_counts / n_genes_by_counts（+ pct_counts_mt、+ 配置的基因集得分）
        feats = ["total_counts", "n_genes_by_counts"]
        if 'pct_counts_mt' in self.adata.obs:
            feats.append('pct_counts_mt')
        feats.extend(self._gene_score_columns())
        width = 6 * len(feats)     # 与原宽度一致（无 mt/得分时 12，含 mt 时 18）
        suffix = 'filtered' if filter else 'raw'
        plt.figure(figsize=(width, 6))
        sc.pl.violin(self.adata, feats, stripplot=False, multi_panel = True, show=False)
        # 获取当前绘制的图形
        fig = plt.gcf()
        for ax in fig.get_axes():
            ax.set_xlabel(self.sample)  # 设置 x 轴标签
        #plt.savefig(os.path.join(self.od,self.sample + "_" + suffix + "_violin_QC.png"),format = "png",dpi = 300, bbox_inches='tight')
        #plt.savefig(os.path.join(self.od,self.sample + "_" + suffix + "_violin_QC.pdf"),format = "pdf",dpi = 300, bbox_inches='tight')
        plt.tight_layout()
        self.savefig(suffix + "_violin_QC")
        #plt.show()
    
    def QC_scatter(self, filter = None):
        # 散点图：total_counts vs n_genes_by_counts，以及 vs pct_counts_mt / 各基因集得分
        y_cols = []
        if 'pct_counts_mt' in self.adata.obs:
            y_cols.append('pct_counts_mt')
        y_cols.extend(self._gene_score_columns())
        ncol = 1 + len(y_cols)
        suffix = 'filtered' if filter else 'raw'
        fig,ax = plt.subplots(1, ncol, figsize=(6 * ncol, 6))
        axes = np.atleast_1d(ax).ravel()   # ncol==1 时 plt.subplots 返回单个 Axes
        pearson_corr, p_value = pearsonr(self.adata.obs["total_counts"], self.adata.obs["n_genes_by_counts"])
        sc.pl.scatter(self.adata, "total_counts", "n_genes_by_counts", show = False, ax = axes[0])
        axes[0].text(0.1, 0.95, f"Pearson r: {pearson_corr:.2f}", transform=axes[0].transAxes, ha="left", va="top", fontsize=12, bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
        for i, y_col in enumerate(y_cols, start=1):
            # 相关系数按“图上实际绘制的两个变量”计算
            pearson_corr2, p_value = pearsonr(self.adata.obs["total_counts"], self.adata.obs[y_col])
            sc.pl.scatter(self.adata, "total_counts", y_col, show = False,  ax = axes[i])
            axes[i].text(0.1, 0.95, f"Pearson r: {pearson_corr2:.2f}", transform=axes[i].transAxes, ha="left", va="top", fontsize=12, bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
        fig = plt.gcf()
        for ax in fig.get_axes():
            ax.set_xlabel(self.sample)  # 设置 x 轴标签
        #plt.savefig(os.path.join(self.od,self.sample + "_" + suffix + "_scatter_QC.png"),format = "png",dpi = 300, bbox_inches='tight')
        #plt.savefig(os.path.join(self.od,self.sample + "_" + suffix + "_scatter_QC.pdf"),format = "pdf",dpi = 300, bbox_inches='tight')
        self.savefig(suffix + "_scatter_QC")
        plt.tight_layout()
        #plt.show()
        
    def HVG_plot_bp(self):
        highly_variable = self.adata.var[self.adata.var['highly_variable']].index.to_list()
        non_highly_variable = self.adata.var[~self.adata.var['highly_variable']].index.to_list()
        # 绘制散点图
        plt.figure(figsize=(8, 6))

        # 使用 scatter 绘制：横坐标是基因的均值，纵坐标是方差
        plt.scatter(self.adata.var['means'][highly_variable].values, self.adata.var['dispersions_norm'][highly_variable].values, color='red', label='Highly Variable Genes', alpha=0.7)
        plt.scatter(self.adata.var['means'][non_highly_variable].values, self.adata.var['dispersions_norm'][non_highly_variable].values, color='gray', label='Non Highly Variable Genes', alpha=0.7)
        # 添加阈值线（可选）
        #plt.axvline(x=adata.var['means'][highly_variable].median(), color='red', linestyle='--', label='Mean Threshold')
        #plt.axhline(y=adata.var['dispersions'][highly_variable].median(), color='red', linestyle='--', label='Dispersion Threshold')

        # 添加标题和标签
        plt.title('Highly Variable Genes', fontsize=14)
        plt.xlabel('Mean Expression (log scale)', fontsize=12)
        plt.ylabel('Dispersion (Normalized)', fontsize=12)
        plt.legend()
        #plt.savefig(os.path.join(self.od, self.sample + '_HVG_scatter.png'), format='png')
        #plt.savefig(os.path.join(self.od, self.sample + '_HVG_scatter.pdf'), format='pdf')
        self.savefig("HVG_scatter")
    
    def HVG_plot(self):
        '''
        seurat:
        means
        dispersions
        dispersions_norm
        
        seurat_v3:
        means
        variances
        variances_norm
        '''
        var = self.adata.var
        # 检查HVG是否存在
        if 'highly_variable' not in var.columns:
            raise ValueError("No highly_variable column found. Please run highly_variable_genes first.")
        hvgs = var['highly_variable']
        # 自动识别HVG方法
        if 'variances_norm' in var.columns:
            y_col = 'variances_norm'
            y_label = 'Normalized Variance'
            title = 'Highly Variable Genes (Seurat v3)'
        elif 'dispersions_norm' in var.columns:
            y_col = 'dispersions_norm'
            y_label = 'Normalized Dispersion'
            title = 'Highly Variable Genes'
        else:
            raise ValueError(
                "Neither variances_norm nor dispersions_norm found in adata.var"
            )
        # 检查means
        if 'means' not in var.columns:
            raise ValueError("means column not found in adata.var")
        plt.figure(figsize=(8, 6))
        # 非HVG
        plt.scatter(
            var.loc[~hvgs, 'means'],
            var.loc[~hvgs, y_col],
            color='lightgray',
            s=5,
            alpha=0.4,
            rasterized=True,
            label='Non-HVG'
        )
        # HVG
        plt.scatter(
            var.loc[hvgs, 'means'],
            var.loc[hvgs, y_col],
            color='red',
            s=5,
            alpha=0.7,
            rasterized=True,
            label='HVG'
        )
        # x轴log
        plt.xscale('log')
        plt.xlabel('Mean Expression', fontsize=12)
        plt.ylabel(y_label, fontsize=12)
        plt.title(title, fontsize=14)
        plt.legend(frameon=False)
        plt.tight_layout()
        self.savefig("HVG_scatter")
    
    def PCA_plot(self):
        plt.figure(figsize=(8, 6))
        sc.pl.pca_variance_ratio(self.adata, n_pcs = 50, log = True, show = False)
        plt.tight_layout()
        #plt.savefig(os.path.join(self.od,self.sample + "_pca_VR.png"),format = "png",dpi = 300, bbox_inches='tight')
        #plt.savefig(os.path.join(self.od,self.sample + "_pca_VR.pdf"),format = "pdf",dpi = 300, bbox_inches='tight')
        self.savefig("pca_VR")
        #plt.show()
    
    # ---- cluster 配色一致性 -------------------------------------------------
    # 多样本时每个子图只画一个样本的子集；若不指定 palette，scanpy 会按“各子图自身
    # 观测到的类别顺序”重新分配默认色板，一旦样本间类别集合/顺序不同，
    # 同一 cluster 在不同子图（甚至同在 UMAP 面板与空间面板之间）就会配色漂移
    # （表现为 cluster 0/1/2 颜色对不上）。解决：按全局类别顺序生成一份固定的
    # {cluster: color} 映射，显式传给每一次绘图调用。
    # config 键（可选）：cluster_colors —— 自定义 cluster 颜色，优先级高于 scanpy
    #   默认色板（<=20 类 default_20，否则 default_102）；逗号分隔，两种写法可混用：
    #     按顺序：cluster_colors	#E41A1C,#377EB8,#4DAF4A  （按类别顺序取用，不足时循环）
    #     按类别：cluster_colors	0:#E41A1C,1:#377EB8     （只覆盖写明的类别，其余用默认色板）
    CLUSTER_COLORS_KEY = 'cluster_colors'

    @staticmethod
    def _cluster_categories(adata, column):
        """返回 column 的全局类别列表（非 categorical 列按 scanpy 规则先转 category）。"""
        obs_col = adata.obs[column]
        if not isinstance(obs_col.dtype, pd.CategoricalDtype):
            obs_col = obs_col.astype('category')
        return list(obs_col.cat.categories)

    def _config_cluster_colors(self):
        """解析 config 的 cluster_colors，返回 ({类别: 颜色}, [按顺序的颜色])；结果缓存。
        只收集合法颜色，非法项告警后忽略（回退默认色板）。"""
        cached = getattr(self, '_cluster_colors_cache', None)
        if cached is not None:
            return cached
        colors_by_cat, colors_in_order = {}, []
        try:
            cfg_dict = utils.ConfigParser(self.cfg).get_all()
            raw = str(cfg_dict.get(self.CLUSTER_COLORS_KEY, '') or '')
        except Exception:
            raw = ''
        for item in raw.split(','):
            item = item.strip()
            if not item:
                continue
            # 整项本身就是合法颜色（如 tab:blue 这类带冒号的色名）→ 按顺序取用，
            # 否则再按“类别:颜色”解析，避免把颜色名里的冒号当成类别分隔符
            if is_color_like(item):
                colors_in_order.append(item)
                continue
            label, _, value = item.partition(':')
            label, value = label.strip(), value.strip()
            if label and is_color_like(value):
                colors_by_cat[label] = value
                continue
            utils.print_with_time(
                "[WARNING] config cluster_colors 中的 {} 不是合法颜色，已忽略".format(item))
        self._cluster_colors_cache = (colors_by_cat, colors_in_order)
        return self._cluster_colors_cache

    def _fixed_cluster_palette(self, categories):
        """按类别的全局顺序生成 {类别: 颜色} 固定映射；颜色优先取 config 的
        cluster_colors，未覆盖的类别沿用 scanpy 默认色板（<=20 类用 default_20，
        否则 default_102），保证同一 cluster 处处同色。"""
        try:
            from scanpy.plotting import palettes as _pal
            pal20 = list(_pal.default_20)
            pal102 = list(_pal.default_102)
        except Exception:  # 极端情况下取不到 scanpy 色板时兜底
            from matplotlib import cm as _cm
            pal20 = list(_cm.tab20.colors)
            pal102 = pal20
        base = pal20 if len(categories) <= len(pal20) else pal102
        colors_by_cat, colors_in_order = self._config_cluster_colors()
        palette, order_idx = {}, 0
        for i, cat in enumerate(categories):
            if str(cat) in colors_by_cat:
                palette[cat] = colors_by_cat[str(cat)]
            elif colors_in_order:
                palette[cat] = colors_in_order[order_idx % len(colors_in_order)]
                order_idx += 1
            else:
                palette[cat] = base[i % len(base)]
        return palette

    def Cluster_spatial_plot(self, column, reduction = "tsne", size = None, spot_size = None):
        # 没有空间信息（如未合并 uns['spatial'] 的对象）时直接跳过，避免 KeyError 中断整个流程
        if not self.adata.uns.get('spatial'):
            utils.print_with_time(
                "[WARNING] adata.uns['spatial'] 为空，跳过空间图绘制（column={}）".format(column))
            return
        if column not in self.adata.obs.columns:
            utils.print_with_time(
                "[WARNING] obs 中不存在列 {}，跳过空间图绘制".format(column))
            return
        spatial_samples = list(self.adata.uns['spatial'].keys())
        n_samples = len(spatial_samples)
        # 以全局类别顺序（而非各子图观测到的类别）固定 cluster→颜色，避免多样本配色漂移
        cluster_categories = self._cluster_categories(self.adata, column)
        fixed_palette = self._fixed_cluster_palette(cluster_categories)
        # 子图布局
        if n_samples == 1:
            ncols = 2
        elif n_samples == 2:
            ncols = 3
        else:
            ncols = 2
        nrows = math.ceil((n_samples + 1) / ncols)
        fig, axes = plt.subplots(
            nrows,
            ncols,
            figsize=(5*ncols, 5*nrows),
            constrained_layout=True  # 保证子图大小一致
        )
        if nrows == 1 and ncols == 1:
            axes = [[axes]]
        elif nrows == 1:
            axes = [axes]
        elif ncols == 1:
            axes = [[ax] for ax in axes]
        # 绘制 TSNE/UMAP
        ax_tsne_umap = axes[0][0]
        if reduction == "tsne":
            sc.pl.tsne(self.adata, color=column, ax=ax_tsne_umap, palette=fixed_palette, show=False)
            ax_tsne_umap.set_title("TSNE Cluster Distribution")
        elif reduction == "umap":
            sc.pl.umap(self.adata, color=column, ax=ax_tsne_umap, palette=fixed_palette, show=False)
            ax_tsne_umap.set_title("UMAP Cluster Distribution")
        else:
            utils.print_with_time("reduction only for tsne or umap, exclud: " + reduction)
        # 绘制空间图
        # obs 里有、但 uns['spatial'] 里没有空间信息的样本不会出现在图上，提前提醒，
        # 避免“少画了一个样本/子图空白”却不知原因
        obs_samples = set(self.adata.obs['orig.ident'].astype(str).unique())
        missing_spatial = sorted(s for s in obs_samples if s not in set(str(k) for k in spatial_samples))
        if missing_spatial:
            utils.print_with_time(
                "[WARNING] 样本 {} 在 obs['orig.ident'] 中存在，但 uns['spatial'] 缺少其空间信息，"
                "空间图中不会出现这些样本".format(missing_spatial))
        for idx, sid in enumerate(spatial_samples):
            row = (idx + 1) // ncols
            col = (idx + 1) % ncols
            ax_spatial = axes[row][col]
            # 固定比例，避免不同子图缩放不同
            ax_spatial.set_aspect('equal')
            # 选择样本：转成 str 比较，兼容 obs['orig.ident'] 与 uns['spatial'] 键类型不一致的情况
            adata_sub = self.adata[self.adata.obs['orig.ident'].astype(str) == str(sid), :]
            if adata_sub.n_obs == 0:
                # 例如 uns['spatial'] 里有该样本、但细胞已被过滤掉：直接画会是空白子图，给出提示
                utils.print_with_time(
                    "[WARNING] uns['spatial'] 的样本 {} 在 obs['orig.ident'] 中没有细胞，该空间子图置空".format(sid))
                ax_spatial.set_title(str(sid))
                ax_spatial.axis('off')
                continue
            kw = self._spatial_kwargs(sid, size=size, spot_size=spot_size, img_key='hires')
            sc.pl.spatial(
                adata_sub,
                color = column,
                ax = ax_spatial,
                palette = fixed_palette,  # 传入全局固定配色，保证各样本 cluster 颜色一致
                show = False,
                **kw
            )
            ax_spatial.set_title(f"{sid}")
        # 隐藏多余子图
        total_axes = nrows * ncols
        for extra_idx in range(len(spatial_samples) + 1, total_axes):
            row = extra_idx // ncols
            col = extra_idx % ncols
            axes[row][col].axis('off')
        #plt.savefig(f"{od}/{sample_prefix}_spatial_{reduction}.png", dpi=300)
        #plt.savefig(f"{od}/{sample_prefix}_spatial_{reduction}.pdf", dpi=300)
        self.savefig("spatial_" + reduction)
        plt.close(fig)  # 关闭图形；否则多组/多样本连续运行时未关闭的 figure 会不断累积（>20 个会告警）
        
    def cluster_count_by_sample(self, cluster_col, sample_col = "orig.ident",
                                output = None, prefix = None, write = True):
        """
        统计每个样本(sample_col，默认 orig.ident)包含的 cluster 数目与细胞数。
        多样本整合时用来快速检查“是否有样本缺少某个 cluster / 出现样本专属 cluster”。

        参数：
            cluster_col: cluster 列名（如 leiden_0.5）
            sample_col:  样本列名，默认 orig.ident
            output:      输出目录，缺省用 self.od
            prefix:      输出文件名前缀，缺省用 self.sample
            write:       是否写文件（False 时只返回结果并打印）

        返回 (counts, fraction, summary)：
            counts   样本 x cluster 细胞数交叉表（含 0；行列顺序沿用全局类别顺序）
            fraction 样本内各 cluster 占比（按行归一，行和 = 1）
            summary  每样本 cell 总数、出现的 cluster 数(n_clusters)及其列表
        写出文件：
            {prefix}_cluster_cell_count_by_sample.tsv
            {prefix}_cluster_fraction_by_sample.tsv
            {prefix}_cluster_summary_by_sample.tsv
        """
        for col in (cluster_col, sample_col):
            if col not in self.adata.obs.columns:
                utils.print_with_time(
                    "[WARNING] obs 中不存在列 {}，跳过每样本 cluster 数目统计".format(col))
                return None, None, None

        clusters = self._cluster_categories(self.adata, cluster_col)
        samples = self._cluster_categories(self.adata, sample_col)
        obs = self.adata.obs
        counts = pd.crosstab(obs[sample_col], obs[cluster_col])
        counts = counts.reindex(index=samples, columns=clusters, fill_value=0).astype(int)
        counts.index.name = sample_col
        counts.columns.name = cluster_col

        total = counts.sum(axis=1)
        fraction = counts.div(total.where(total > 0, 1), axis=0)

        # 每个样本实际出现的 cluster 列表（按全局类别顺序排列）
        cluster_lists = []
        n_clusters = []
        for s in counts.index:
            present = [str(c) for c in counts.columns if counts.at[s, c] > 0]
            cluster_lists.append(",".join(present))
            n_clusters.append(len(present))
        summary = pd.DataFrame(
            {
                'n_cells': total.astype(int),
                'n_clusters': n_clusters,
                'clusters': cluster_lists,
            },
            index=counts.index,
        )
        summary.index.name = sample_col

        utils.print_with_time("[INFO] 样本 x cluster 细胞数：\n" + counts.to_string())
        utils.print_with_time(
            "[INFO] 每个样本({})的 cluster 数目：\n".format(sample_col) + summary.to_string())

        if write:
            od = output if output is not None else self.od
            utils.mkfolder(od)
            pfx = prefix if prefix is not None else self.sample
            count_file = os.path.join(od, pfx + "_cluster_cell_count_by_sample.tsv")
            frac_file = os.path.join(od, pfx + "_cluster_fraction_by_sample.tsv")
            sum_file = os.path.join(od, pfx + "_cluster_summary_by_sample.tsv")
            counts.to_csv(count_file, sep='\t')
            fraction.to_csv(frac_file, sep='\t', float_format='%.4f')
            summary.to_csv(sum_file, sep='\t')
            utils.print_with_time(
                "[INFO] 样本 cluster 统计表已输出：\n  {}\n  {}\n  {}".format(count_file, frac_file, sum_file))
        return counts, fraction, summary

    def dotplot(
        self,
        marker_genes_dict,
        leiden_key,
        order,
        suffix = ""
    ):
        plt.figure(figsize=(8, 6))
        '''
        sc.pl.dotplot(
            self.adata,
            marker_genes_dict,
            groupby= leiden_key,
            layer = "data",
            dendrogram=False,
            categories_order = order,
            use_raw = False,
            show = False,
            vmax = 2
        )
        '''
        sc.pl.rank_genes_groups_dotplot(
            self.adata,
            var_names = marker_genes_dict,
            groupby = leiden_key,
            values_to_plot="logfoldchanges",
            key = leiden_key + "wilcoxon",
            cmap='bwr',
            vmin=-4,
            vmax=4,
            min_logfoldchange=3,
            colorbar_title='log fold change',
            show = False,
            layer = "data",
            dendrogram=False,
            categories_order = order
        )
        plt.tight_layout()
        self.savefig(f"marker_dotplot{suffix}")
        #plt.show()
    
    def heatmap(
        self,
        marker_genes_dict,
        leiden_key,
        suffix = ""
    ):
        plt.figure(figsize=(8, 6))
        sc.pl.heatmap(self.adata,marker_genes_dict,groupby=leiden_key,layer="scale.data",vmin=-2,vmax=2,cmap="RdBu_r",dendrogram=False,swap_axes=True,show = False)
        plt.tight_layout()
        self.savefig(f"marker_heatmap{suffix}")
        #plt.show()

    def violin(
        self,
        marker_genes_dict, #基因字典
        leiden_key,
        suffix = ""
    ):
        plt.figure(figsize=(8, 6))
        sc.pl.stacked_violin(
            self.adata, 
            marker_genes_dict, 
            groupby=leiden_key, 
            swap_axes=False, 
            dendrogram=False, 
            use_raw = False,
            layer = 'data',
            vmin = 0,
            vmax =2
        )
        plt.tight_layout()
        self.savefig(f"marker_violin{suffix}")
        #plt.show()

    def spatial_markers(
        self,
        marker_genes_dict,
        leiden_key=None,  # cluster列名
        library_key='orig.ident',
        size = None,
        spot_size = None,
        img_key="hires",
        use_raw=False,
        layer="data",
        v_min = 0,
        vmax=2,
        figsize=(6, 6),  # 单个子图的基础尺寸
        suffix = ""
    ):
        # 样本（library_id）以 uns['spatial'] 的键为准：obs['orig.ident'] 里的样本名可能
        # 因 group 配置不匹配而变成 NaN，直接拿来当 library_id 会报 KeyError: nan
        samples = self._resolve_spatial_samples(
            library_key, context="marker_spatial{}".format(suffix))
        if not samples:
            return
        library_ids = [sid for sid, _mask in samples]
        sample_masks = dict(samples)
        # 遍历每个类别
        for group, genes in marker_genes_dict.items():
            if not genes:  # 跳过空基因列表
                continue
            # 创建要绘制的基因列表（包括聚类结果）
            genes_with_leiden = genes if leiden_key is None else [leiden_key] + genes
            # 计算总子图数量
            total_plots = len(library_ids) * len(genes_with_leiden)
            # 动态计算网格布局
            if total_plots <= 4:
                n_cols = min(4, total_plots)
                n_rows = 1 if total_plots <= 4 else 2
            else:
                n_cols = 4
                n_rows = math.ceil(total_plots / n_cols)
            # 创建画布
            fig = plt.figure(figsize=(figsize[0] * n_cols, figsize[1] * n_rows))
            fig.suptitle(f"Cluster {group} Markers", fontsize=16)
            gs = GridSpec(n_rows, n_cols, figure=fig)
            # 使用单索引遍历所有子图
            plot_idx = 0
            for sid in library_ids:
                for gene in genes_with_leiden:
                    # 计算当前子图的位置
                    row = plot_idx // n_cols
                    col = plot_idx % n_cols
                    # 创建子图
                    ax = fig.add_subplot(gs[row, col])
                    # 提取当前样本的数据
                    adata_sub = self.adata[sample_masks[sid], :]
                    # 绘制空间表达图
                    kw = self._spatial_kwargs(sid, size=size, spot_size=spot_size, img_key=img_key)
                    sc.pl.spatial(
                        adata_sub,
                        color=gene,
                        use_raw=use_raw,
                        layer=layer,
                        vmin = v_min,
                        vmax=vmax,
                        ax=ax,
                        show=False,
                        title=f"{sid} : {gene}",  # 子图标题
                        **kw
                    )
                    plot_idx += 1
            plt.tight_layout(rect=[0, 0, 1, 0.96])  # 为总标题留空间
            self.savefig(f"cluster{group}_marker_spatial{suffix}")
            plt.close(fig)  # 关闭画布，避免按 cluster 循环时 figure 不断累积

    def marker_spatial_bp(self,marker_genes_dict,leiden_key, v_min =0):
        # 样本以 uns['spatial'] 的键为准，且只保留在 obs 中确有细胞的样本
        samples = self._resolve_spatial_samples(context="marker_spatial_bp")
        if not samples:
            return
        sample_masks = dict(samples)
        spatial_samples = [sid for sid, _mask in samples]
        for i in marker_genes_dict.keys():
            marker_num = len(marker_genes_dict[i])
            if  marker_num > 0:
                tmp_list = marker_genes_dict[i].copy()
                tmp_list.insert(0,leiden_key)
                if len(tmp_list) <= 3:
                    nrow =1
                    ncol =len(tmp_list)
                    size = (6* ncol,6)
                elif len(tmp_list) == 4:
                    nrow =2
                    ncol =2
                    size = (6* ncol,6 * nrow)
                elif len(tmp_list) >= 5:
                    nrow =2
                    ncol =3
                    size = (6* ncol,6 * nrow)
                fig, axes = plt.subplots(nrow, ncol, figsize=size)
                # 统一处理 axes 类型，保证后续可以 ravel
                if isinstance(axes, plt.Axes):
                    axes = np.array([axes])
                else:
                    axes = np.array(axes).ravel()
                # 遍历 marker 列表
                if len(tmp_list) > 0:
                    for j, marker in enumerate(tmp_list):
                        ax = axes[j]
                        # 遍历样本
                        for sid in spatial_samples:
                            adata_sub = self.adata[sample_masks[sid], :]
                            kw = self._spatial_kwargs(sid, img_key="hires")
                            sc.pl.spatial(
                                adata_sub,
                                color=marker,
                                use_raw=False,
                                layer="data",
                                vmin = v_min,
                                vmax=2,
                                ax=ax,
                                show=False,
                                **kw
                            )
                        ax.set_title(marker)
                    # 隐藏多余子图
                    for k in range(len(tmp_list), len(axes)):
                        axes[k].axis("off")
                self.savefig("cluster."+ i +'_marker_spatial')

    # ---- 已完成样本：跳过重算，直接用 {sample}.single.h5ad 重绘图形 --------------
    def _resolve_cluster_key(self, cfg_dict):
        """确定 cluster 列名：config 的 resolution 拼出 leiden_<resolution>；若 obs 里没有该列
        （如 config 已被改动），退回 obs 中第一个 leiden* 列；都没有则返回 None。"""
        candidate = 'leiden_' + str(cfg_dict.get('resolution', ''))
        if candidate in self.adata.obs.columns:
            return candidate
        for col in self.adata.obs.columns:
            if str(col).lower().startswith('leiden'):
                utils.print_with_time(
                    "[WARNING] obs 中不存在 {}，改用 obs 中已有列 {}".format(candidate, col))
                return str(col)
        return None

    def resume_plots_from_h5ad(self, h5ad_path, input_path=None):
        """输出目录下已有 {sample}.single.h5ad（该样本完整跑完的结果）时，跳过读取输入、
        过滤、标准化、降维与差异分析，直接用其中的结果重绘 cluster / marker 图
        （只调整了 cluster_colors / spot_size 等绘图参数时用，省去重算）。

        参数：
            h5ad_path  : 已完成结果路径
            input_path : 本次输入 h5ad 路径；若比已完成结果新（说明重新定量过）则不复用
        返回：True = 已按 resume 重绘；False = 需要走完整流程（文件不存在 / 结果过期 /
              config rerun_single=T）。允许实例由 adata=None 创建，本方法内部载入 h5ad。
        """
        if not os.path.exists(h5ad_path):
            return False
        try:
            cfg_dict = utils.ConfigParser(self.cfg).get_all()
        except Exception:
            cfg_dict = {}
        if (cfg_dict.get('rerun_single') or 'F').strip().upper() == 'T':
            utils.print_with_time(
                "[INFO] {}: config rerun_single=T，忽略已有 {}，完整重跑".format(self.sample, h5ad_path))
            return False
        if input_path and os.path.exists(input_path) and \
                os.path.getmtime(input_path) > os.path.getmtime(h5ad_path):
            utils.print_with_time(
                "[INFO] {}: 输入 {} 比已完成结果 {} 新，结果可能已过期，改为完整重跑".format(
                    self.sample, input_path, h5ad_path))
            return False
        utils.print_with_time(
            "[INFO] {}: 已存在 {}，跳过过滤/标准化/降维/差异分析，仅用其结果重绘图形"
            "（需完整重跑请删除该文件或设 config rerun_single=T）".format(self.sample, h5ad_path))
        # 直接载入磁盘结果（不经 update_adata 的类型校验：实例可能由 adata=None 创建）
        self.adata = sc.read_h5ad(h5ad_path)
        utils.print_with_time("[INFO] 已完成结果概览：\n" + str(self.adata))
        if 'orig.ident' not in self.adata.obs.columns:
            self.adata.obs['orig.ident'] = self.sample
        leiden_key = self._resolve_cluster_key(cfg_dict)
        if leiden_key is None:
            utils.print_with_time(
                "[WARNING] {}: 结果中没有 cluster 列（leiden*），跳过 cluster 相关绘图".format(self.sample))
            return True
        # 与完整流程一致：TSNE/UMAP 面板 + 各样本空间图（obsm 里缺哪个就跳过哪个）
        for reduction, obsm_key in (("tsne", "X_tsne"), ("umap", "X_umap")):
            if obsm_key in self.adata.obsm:
                self.Cluster_spatial_plot(column=leiden_key, reduction=reduction)
            else:
                utils.print_with_time(
                    "[WARNING] {}: 结果中缺少 obsm['{}']，跳过 {} 图".format(
                        self.sample, obsm_key, reduction.upper()))
        # 基因集得分小提琴图（按 cluster，与完整流程一致；未配置 gene_score 时自动跳过）
        self.gene_score_violin(groupby=leiden_key, suffix="_by_cluster")
        # marker 图复用结果里的差异分析（uns），不再重算差异分析
        marker_genes_dict = self.adata.uns.get('TopMarker')
        if not marker_genes_dict:
            utils.print_with_time(
                "[WARNING] {}: 结果中没有 marker（uns['TopMarker']），跳过 marker 绘图".format(self.sample))
            return True
        marker_genes_dict = {str(k): [str(g) for g in genes]
                             for k, genes in marker_genes_dict.items() if len(genes) > 0}
        if not marker_genes_dict:
            utils.print_with_time(
                "[WARNING] {}: marker 列表为空，跳过 marker 绘图".format(self.sample))
            return True
        de_key = leiden_key + "wilcoxon"
        if de_key in self.adata.uns:
            self.dotplot(marker_genes_dict=marker_genes_dict, leiden_key=leiden_key,
                         order=list(marker_genes_dict.keys()))
        else:
            utils.print_with_time(
                "[WARNING] {}: 结果中没有差异分析结果 uns['{}']，跳过 marker 气泡图".format(
                    self.sample, de_key))
        self.heatmap(marker_genes_dict=marker_genes_dict, leiden_key=leiden_key)
        self.violin(marker_genes_dict=marker_genes_dict, leiden_key=leiden_key)
        self.spatial_markers(marker_genes_dict=marker_genes_dict, leiden_key=leiden_key)
        return True

    def pipe(self):
        analysis = Anndata_analysis(adata = self.adata, cfg = self.cfg, od = self.od, sample = self.sample)
        cfg_dict = utils.ConfigParser(analysis.cfg).get_all()
        topn = int(cfg_dict['topn'])
        analysis.adata.obs['orig.ident'] = analysis.sample
        filter = None# if cfg_dict['filter'] == "F" else 1，先画原始的
        analysis.MT_calcu()
        # 基因集得分（chloroplast_score / mt_score 等；config: gene_score）：
        # 得分 = 细胞在基因集上的 count 之和 / 全部基因 count 之和（0~1），写入 obs，供 QC 图与过滤使用
        analysis.calculate_gene_scores()
        analysis.QC_violin(filter=filter)
        analysis.QC_scatter(filter=filter)
        filter = None if cfg_dict['filter'] == "F" else 1
        if cfg_dict['filter']=="T":
            #sc.pp.filter_cells(analysis.adata, min_counts=cfg_dict['minUMI'], max_counts = cfg_dict['maxUMI'], min_genes= cfg_dict['minGene'], max_genes= cfg_dict['maxGene'])
            sc.pp.filter_cells(analysis.adata, min_counts=int(cfg_dict['minUMI']))
            sc.pp.filter_cells(analysis.adata, max_counts=int(cfg_dict['maxUMI']))
            sc.pp.filter_cells(analysis.adata, min_genes=int(cfg_dict['minGene']))
            sc.pp.filter_cells(analysis.adata, max_genes=int(cfg_dict['maxGene']))
            analysis.QC_violin(filter= filter)
            if 'pct_counts_mt' in analysis.adata.obs and 'mt_percent' in  cfg_dict.keys():
                adata_filtered = analysis.adata[analysis.adata.obs['pct_counts_mt'] <= float(cfg_dict['mt_percent']), :].copy()
                analysis.QC_scatter(filter= "T")
            else:
                adata_filtered = analysis.adata.copy()
                analysis.QC_scatter(filter= "T")
            # 基因集得分过滤（config: gene_score_filter / <指标名>_filter；未配置阈值 = 不过滤）
            adata_filtered = analysis.filter_cells_by_gene_score(adata_filtered)
            sc.pp.filter_genes(adata_filtered, min_cells=int(cfg_dict['mincell']))
        else:
            adata_filtered = analysis.adata.copy()
            # filter=F 时不做常规细胞过滤；但若显式配置了基因集得分阈值，仍然按阈值过滤
            adata_filtered = analysis.filter_cells_by_gene_score(adata_filtered)
        #
        '''不删除基因
        if 'rm_hvg_geneset' in cfg_dict.keys():
            rm_gene = pd.read_csv(cfg_dict['rm_hvg_geneset'],header= None)
            overlap_gene = list(set(set(rm_gene.iloc[:,0]) & set(adata_filtered.var_names.to_list())))
            adata_filtered = adata_filtered[:, ~adata_filtered.var_names.isin(overlap_gene)]
            adata_filtered = adata_filtered.copy()
        '''
        analysis.update_adata(adata_filtered)
        # 基因集得分可视化（配置了 gene_score 才输出）：小提琴图（按样本）+ 空间分布图，
        # 便于判断得分分布是否合理、gene_score_filter 阈值定在哪里合适
        analysis.gene_score_violin()
        analysis.spatial_gene_scores()
        if cfg_dict['global_HEG'] == "T":
            #过滤全局表达基因
            global_high_od = os.path.join(self.od,"global_high_expression_genes")
            utils.mkfolder(global_high_od)
            adata_filtered, filtered_genes, adata_raw = analysis.filter_global_high_expression_genes(output = global_high_od,
                top_percent = 0.01,   # 保留99%，过滤掉 top 1% 高表达基因
                filename = "_rm_high_expression_genes.xlsx",
                #layer = 'counts',
                quantile = 0.99
            )
            analysis.update_adata(adata_raw)
            analysis.spatial_global_high_expression_genes(
                high_expr_genes=filtered_genes,
                output= global_high_od,
                group_size=10,        # 每组10个基因
                v_min = 0,
                vmax=2,
                figsize=(6, 6),
                dpi=300
            )
            analysis.update_adata(adata_filtered)
            adata_filtered.layers["counts"] = adata_filtered.X.copy()
            # 计算全局高表达基因总和，作为回归变量
            global_genes = [g for g in adata_filtered.uns['filter_global_high_expression_genes'] if g in adata_filtered.var_names]
            if len(global_genes) > 0:
                if not isinstance(adata_filtered.X, np.ndarray):
                    X_dense = adata_filtered.X.toarray()
                else:
                    X_dense = adata_filtered.X
                adata_filtered.obs['global_gene_sum'] = X_dense[:, adata_filtered.var_names.get_indexer(global_genes)].sum(axis=1)
            else:
                adata_filtered.obs['global_gene_sum'] = 0.0
            # 若 config 配置了 SizeFactor_rm：以“核基因”（剔除该基因集）计算 size factor，归一化全部基因；
            # 否则沿用原逻辑（target_sum=None + exclude_highly_expressed=True）
            if not analysis.normalize_total_by_nuclear_genes(adata = adata_filtered):
                sc.pp.normalize_total(adata_filtered, target_sum= None, exclude_highly_expressed=True, inplace = True)
            sc.pp.log1p(adata_filtered)
            # 归一化后统一处理 NaN/Inf，并让 X 与 data 层一致（差异分析/气泡图/小提琴图/空间图都读
            # data 层；np.nan_to_num 对稀疏矩阵不生效，旧写法等于没做 → 见 sanitize_nonfinite）
            adata_filtered.X, n_nonfinite = analysis.sanitize_nonfinite(adata_filtered.X, fill=0.0)
            if n_nonfinite:
                utils.print_with_time(
                    f"[WARNING] {analysis.sample}: 归一化后检测到 {n_nonfinite} 个非有限值(NaN/Inf)，"
                    "已替换为 0；通常是细胞总 count 为 0（或输入矩阵本身含 NaN）导致")
            adata_filtered.layers["data"] = adata_filtered.X.copy()
            
        else:
            adata_filtered.layers["counts"] = adata_filtered.X.copy()
            # 若 config 配置了 SizeFactor_rm：以“核基因”（剔除该基因集）计算 size factor，归一化全部基因；
            # 否则沿用原逻辑（target_sum=None + exclude_highly_expressed=False）
            if not analysis.normalize_total_by_nuclear_genes(adata = adata_filtered):
                sc.pp.normalize_total(adata_filtered, target_sum= None, exclude_highly_expressed=False, inplace = True)
            sc.pp.log1p(adata_filtered)
            # 同上：X 与 data 层做同一套非有限值处理（原来只处理 X，data 层会留下 NaN）
            adata_filtered.X, n_nonfinite = analysis.sanitize_nonfinite(adata_filtered.X, fill=0.0)
            if n_nonfinite:
                utils.print_with_time(
                    f"[WARNING] {analysis.sample}: 归一化后检测到 {n_nonfinite} 个非有限值(NaN/Inf)，"
                    "已替换为 0；通常是细胞总 count 为 0（或输入矩阵本身含 NaN）导致")
            adata_filtered.layers["data"] = adata_filtered.X.copy()
        # 识别高度变异基因
        sc.pp.highly_variable_genes(adata_filtered, n_top_genes = int(cfg_dict['variable_Gene']), flavor = "seurat_v3", layer = "counts")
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
            hvg_mask = np.asarray(adata_filtered.var['highly_variable']).astype(bool)
            rm_mask = np.asarray(self._gene_present_mask(adata_filtered, rm_genes)) & hvg_mask
            # 当前被移除的 HVG
            overlap_genes = [str(g) for g in adata_filtered.var_names[np.where(rm_mask)[0]]]
            # 从HVG中移除
            adata_filtered.var.loc[rm_mask, 'highly_variable'] = False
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
            add_mask = np.asarray(self._gene_present_mask(adata_filtered, add_genes))
            # 只保留存在于数据中的基因；未命中的记为 missing（与基因集写法无关）
            existing_add_genes = sorted(self._matched_genes(adata_filtered, add_genes))
            missing_add_genes = add_genes - set(existing_add_genes)
            # 强制标记为 HVG
            if len(existing_add_genes) > 0:
                adata_filtered.var.loc[add_mask, 'highly_variable'] = True
                print(f"[INFO] Add {len(existing_add_genes)} genes to HVG")
                print(f"[INFO] Added genes example: {existing_add_genes[:10]}")
            if len(missing_add_genes) > 0:
                print(f"[WARNING] {len(missing_add_genes)} genes not found in data and skipped: {list(missing_add_genes)[:10]}")
        else:
            print("[INFO] No add_hvg_geneset provided")
        '''
        # 回归掉全局高表达基因贡献 + total_counts（可选 mt_percent）,空转不回归
        regress_vars = ['total_counts']
        if 'pct_counts_mt' in adata_filtered.obs.columns:
            regress_vars.append('pct_counts_mt')
        sc.pp.regress_out(adata_filtered, regress_vars)
        '''
        sc.pp.scale(adata_filtered, max_value=10)  # Z-score, 剪裁极端值
        adata_filtered.layers["scale.data"] = adata_filtered.X.copy()  
        highly_variable_genes = adata_filtered.var[adata_filtered.var['highly_variable']]
        highly_variable_genes.to_csv(os.path.join(analysis.od, analysis.sample +'_highly_variable_genes.csv'))
        analysis.update_adata(adata_filtered)
        analysis.HVG_plot()    
        #PCA
        sc.tl.pca(adata_filtered, svd_solver = 'arpack', n_comps = int(cfg_dict['nPC']), use_highly_variable = True)
        analysis.update_adata(adata_filtered)
        analysis.PCA_plot()
        utils.print_with_time(adata_filtered)
        # 计算近邻
        sc.pp.neighbors(adata_filtered, n_neighbors = int(cfg_dict['n_neighbors']), n_pcs = int(cfg_dict['nPC']))
        # 进行 t-SNE 降维
        sc.tl.tsne(adata_filtered, n_pcs = int(cfg_dict['nPC']),n_jobs = 30, perplexity = float(cfg_dict['perplexity']))
        # UMAP降维
        sc.tl.umap(adata_filtered, min_dist = float(cfg_dict['min_dist']))
        # Louvain聚类,res 0.8
        leiden_key = 'leiden_' + cfg_dict['resolution']
        sc.tl.leiden(adata_filtered,resolution = float(cfg_dict['resolution']), key_added = leiden_key)
        #sc.tl.louvain(adata_filtered,resolution = float(cfg_dict['resolution']), key_added = louvain_key)
        analysis.update_adata(adata_filtered)
        analysis.Cluster_spatial_plot(column = leiden_key,reduction = "tsne")
        analysis.Cluster_spatial_plot(column = leiden_key,reduction = "umap")
        # 基因集得分小提琴图（按 cluster）：看得分是技术性因素（如叶绿体/线粒体/核糖体）
        # 还是真的与某个 cluster 相关，避免把技术性高分当成生物学差异
        analysis.gene_score_violin(groupby = leiden_key, suffix = "_by_cluster")
        #analysis.adata.write_h5ad(os.path.join(analysis.od, analysis.sample + ".single_tmp.h5ad")) 
        # 进行差异表达分析，选择Wilcoxon检验；若无法获得差异分析结果（如仅有一个 cluster 无法比较等），
        # 则跳过差异基因下游分析，不中断报错
        diff_exp_df = pd.DataFrame()
        try:
            sc.tl.rank_genes_groups(adata_filtered, groupby = leiden_key, method='wilcoxon', pts = True, key_added = leiden_key + "wilcoxon", layer = 'data', use_raw = False, reference = "rest")
            # 提取差异表达分析结果（与多样本流程共用同一套表结构：rank_genes_df，见 Anndata_analysis）
            result = adata_filtered.uns[leiden_key + "wilcoxon"]
            diff_exp_df = analysis.rank_genes_df(result, reference="rest")
        except Exception as e:
            utils.print_with_time(f"{analysis.sample}: 差异分析失败或无可用结果，跳过差异基因下游分析：{e}")
            diff_exp_df = pd.DataFrame()
        # 若没有获得任何差异分析结果，只保存 h5ad 后返回，跳过差异基因下游分析，避免空 DataFrame 报 KeyError
        if diff_exp_df.empty:
            utils.print_with_time(f"{analysis.sample}: 未获得任何差异分析结果，跳过差异基因下游分析")
            analysis.adata.write_h5ad(os.path.join(analysis.od, analysis.sample + ".single.h5ad"))
            return
        diff_exp_df['pct_diff'] = diff_exp_df['pts.1'] - diff_exp_df['pts.2']
        # 差异分析表额外补一列基因标识（gene 列保持原样：var_names 是 gene_id 时补 gene_name；
        # 反之补 gene_id）；后续 marker 过滤表 / 分 cluster 表都随之带上该列
        diff_exp_df = analysis.add_gene_alias(diff_exp_df, adata=adata_filtered)
        # 保存差异表达结果到CSV文件
        #diff_xls_out = os.path.join(analysis.od, 'difference_analysis')
        #utils.mkfolder(diff_xls_out)
        diff_exp_df.to_csv(os.path.join(analysis.od, analysis.sample +'.all.difference_analysis.xls'),sep="\t",index=False)
        # 过滤结果，标准为FC >= 2, pvalue <= 0.05
        Pvalue_column = 'pvals_adj' if cfg_dict['Padjust'] == "T" else 'pvals'
        diff_exp_df2 = diff_exp_df[
            (diff_exp_df['logfoldchanges'] >= np.log2(float(cfg_dict['FC']))) & 
            (diff_exp_df[Pvalue_column] <= float(cfg_dict['pvalue'])) & 
            (diff_exp_df['pts.1'] >= float(cfg_dict['pts'])) &
            (diff_exp_df['pct_diff'] >= float(0.01))
        ]
        diff_exp_df2 = diff_exp_df2.sort_values(by=['cluster','logfoldchanges','pts.1','pct_diff'], ascending=[True,False,False,False])
        #没有marker
        if diff_exp_df2.shape[0] > 0:
            marker_xls_out = os.path.join(analysis.od, 'marker_analysis')
            utils.mkfolder(marker_xls_out)
            diff_exp_df2.to_csv(os.path.join(marker_xls_out, analysis.sample +'.all.marker.xls'),sep="\t",index=False)
            marker_genes_dict = {}
            for i in adata_filtered.obs[leiden_key].cat.categories.to_list():
                #sub_df = diff_exp_df[diff_exp_df['cluster'] == i]
                #sub_df.to_csv(os.path.join(diff_xls_out, analysis.sample +'.cluster' + i +'.difference_analysis.xls'),sep="\t",index=False)
                sub_df2 = diff_exp_df2[diff_exp_df2['cluster'] == i]
                top_genes = sub_df2['gene'][:topn]
                marker_genes_dict[i] = top_genes.tolist()
                sub_df2.to_csv(os.path.join(marker_xls_out, analysis.sample +'.cluster' + i +'.marker.xls'),sep="\t",index=False)
            adata_filtered.uns['DE'] = diff_exp_df
            adata_filtered.uns['marker'] = diff_exp_df2
            adata_filtered.uns['TopMarker'] = marker_genes_dict
            #marker dotplot
            analysis.update_adata(adata_filtered)
            #adata_filtered.write_h5ad(os.path.join(analysis.od, analysis.sample + ".single1.h5ad"))
            analysis.dotplot(marker_genes_dict = marker_genes_dict, leiden_key = leiden_key,order = list(marker_genes_dict.keys()))
            #marker heatmap
            analysis.heatmap(marker_genes_dict = marker_genes_dict,leiden_key = leiden_key)
            #marker violin
            analysis.violin(marker_genes_dict = marker_genes_dict,leiden_key = leiden_key)
            #marker spatial plot
            analysis.spatial_markers(marker_genes_dict = marker_genes_dict,leiden_key = leiden_key)
        else:
            utils.print_with_time(f"{analysis.sample}: 未筛选到任何 marker 基因，跳过 marker 下游分析")
        analysis.adata.write_h5ad(os.path.join(analysis.od, analysis.sample + ".single.h5ad"))    
        
        
def parse_args():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(description="Anndata Analysis Pipeline")
    # 输入数据文件
    parser.add_argument('-i', '--input', type=str, required=True, help="输入的AnnData文件路径")
    # 输出目录
    parser.add_argument('-o', '--output', type=str, required=True, help="输出目录")
    # 配置文件，可以是json等格式，也可以传字典直接使用
    parser.add_argument('-c', '--config', type=str, required=True, help="配置文件路径")
    # 样本名称
    parser.add_argument('-s', '--sample', type=str, required=True, help="样本名称")
    return parser.parse_args()

def main():
    # 解析命令行参数
    args = parse_args()
    sample = args.sample
    # 该样本已完整跑过（输出目录下有 {sample}.single.h5ad）时，跳过读取输入、过滤、标准化、
    # 降维与差异分析，直接用其结果重绘 cluster / marker 图；结果过期或 config rerun_single=T
    # 时返回 False，继续走下面的完整流程
    analysis = Anndata_analysis(adata=None, cfg=args.config, od=args.output, sample=sample)
    if analysis.resume_plots_from_h5ad(os.path.join(args.output, sample + ".single.h5ad"),
                                       input_path=args.input):
        return
    # 读取AnnData文件
    adata = sc.read(args.input)
    '''
    AnnData object with n_obs × n_vars = 13003 × 26231
    obs: 'total_counts', 'n_genes_by_counts', 'pct_counts_mt', 'orig.ident', 'x', 'y'
    var: 'real_gene_name', 'n_cells', 'n_counts', 'mean_umi'
    uns: 'bin_size', 'bin_type', 'key_record', 'merged', 'resolution', 'sn'
    obsm: 'spatial'
    '''
    # 若 h5ad 已含空间图像信息（如 10x Visium 的真实 H&E 图像），保留原样；
    # 否则用坐标占位构建 uns['spatial']（华大 Stereo 场景）
    if not adata.uns.get('spatial'):
        spatial_ndarray = adata.obsm['spatial']
        adata.uns['spatial'] = {
            sample: {
                "images": {"hires": spatial_ndarray},  # 坐标占位
                "scalefactors": {
                    "tissue_hires_scalef": 1.0,
                    "spot_diameter_fullres": 20
                },
                "real_image": False,
            }
        }
    # 创建Anndata_analysis对象
    analysis = Anndata_analysis(adata=adata, cfg=args.config, od=args.output, sample=sample)
    # 分析用基因名：由 config 的 gene_name 指定 var 的哪一列作为下游分析的基因名
    #   默认（gene_id / 空 / F）= 保持原 var_names 不变（即用 gene_id 做分析）
    #   写成 var 的列名（如 gene_name）= 用该列作为分析基因名
    #   T / true / auto = 自动探测（优先 real_gene_name，兼容旧行为；找不到则保持 var_names）
    # 原始基因名始终保留在 var['gene_id']；基因集（线粒体/HVG 增删/SizeFactor_rm/得分）按 ID 或基因名均可匹配
    analysis.set_analysis_gene_names()
    # 进行数据处理
    analysis.pipe()

if __name__ == "__main__":
    main()




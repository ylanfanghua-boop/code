# -*- coding: utf-8 -*-
'''
新版 pipeline 各模块的公共基类与共享工具函数。

说明：
  - 模块物理位置为 <项目根>/modules/，R 脚本位于 <项目根>/src/R_script/。
  - 运行入口 main.py 位于项目根，因此运行时可保证项目根在 sys.path 中；
    这里再显式把项目根加入 sys.path，保证以子进程方式运行本目录脚本时也能 import utils。
'''
import sys
import os
import glob
import traceback
from collections import defaultdict

import pandas as pd

current_dir = os.path.dirname(os.path.abspath(__file__))   # <项目根>/modules
PROJECT_ROOT = os.path.dirname(current_dir)                # <项目根>
R_SCRIPT_DIR = os.path.join(PROJECT_ROOT, "src", "R_script")

sys.path.append(current_dir)            # modules 目录（扁平导入 base 等）
sys.path.append(PROJECT_ROOT)          # 项目根（import utils）

import utils  # noqa: E402


def paths_from_args(args):
    """由命令行 args 推导新版 pipeline 的公共路径/参数。"""
    od = os.path.abspath(args.od)
    return {
        'od': od,
        'tmp': os.path.join(od, 'tmp'),
        'Result': os.path.join(od, 'Result'),
        'script': os.path.join(od, 'script'),
        'thread': args.thread,
        'memory': args.memory,
        'paralle': args.paralle,
        'downstream': 'True',
        'config': args.config,
        'sample': args.sample,   # sample.txt 路径
    }


def count_cluster_genes(file_pattern):
    """统计每个 cluster 的 marker 基因数目（跨样本），返回 sample x cluster 表。"""
    file_list = glob.glob(file_pattern)
    all_data = {}
    for file_path in file_list:
        sample_name = os.path.basename(file_path).split('.')[0]
        cluster_counts = defaultdict(int)
        try:
            df = pd.read_csv(file_path, sep='\t', header=0)
        except Exception as e:
            print(f"Error reading {file_path}: {e}")
            continue
        if 'cluster' not in df.columns:
            print(f"'cluster' column not found in {file_path}")
            continue
        for cluster in df['cluster']:
            cluster_counts[cluster] += 1
        all_data[sample_name] = cluster_counts
    all_clusters = set()
    for counts in all_data.values():
        all_clusters.update(counts.keys())
    all_clusters = sorted(all_clusters)
    result_df = pd.DataFrame(index=all_clusters, columns=list(all_data.keys()))
    for sample, counts in all_data.items():
        for cluster, count in counts.items():
            result_df.at[cluster, sample] = count
    result_df.fillna(0, inplace=True)
    return result_df.transpose()


def safe_save_df(df, filename, sep="\t"):
    """第一次写入带表头，之后追加不重复表头；出错写 .error.log。"""
    try:
        file_exists = os.path.exists(filename)
        df.to_csv(filename, sep=sep, index=False, mode='a', header=not file_exists)
        print(f"[OK] DataFrame 已保存到 {filename} (header={not file_exists})")
    except Exception:
        errfile = filename + ".error.log"
        with open(errfile, 'a') as f:
            f.write(traceback.format_exc())
        print(f"[ERROR] 保存失败，错误已写入 {errfile}")


class Base:
    """新版 pipeline 公共基类：持有 od/tmp/Result/script 等路径并创建目录。"""

    def __init__(self, od=None, config=None, sample=None, thread=None, memory=None,
                 paralle=None, downstream=None, tmp=None, script=None, Result=None,
                 args=None):
        if args is not None:
            fields = paths_from_args(args)
            od = fields['od']
            tmp = fields['tmp']
            Result = fields['Result']
            script = fields['script']
            thread = fields['thread']
            memory = fields['memory']
            paralle = fields['paralle']
            downstream = fields['downstream']
            config = fields['config']
            sample = fields['sample']
        self.od = od
        self.config = config
        self.sample = sample
        self.thread = thread
        self.memory = memory
        self.paralle = paralle
        self.downstream = downstream
        self.tmp = tmp
        self.script = script
        self.Result = Result
        utils.mkfolder(self.od)
        utils.mkfolder(self.tmp)
        utils.mkfolder(self.Result)
        utils.mkfolder(self.script)

# -*- coding: utf-8 -*-
'''
新版 pipeline 第4步：多样本分析。

根据 config 中的 group 分组（如 G1:case__case2_vs_ctrl__ctrl2/1），对每个分组运行
multi_sample_integrate.py（整合、去批次、聚类、marker），并统计 marker 基因数目。
'''
import sys
import os
import re

current_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(current_dir)
sys.path.append(os.path.dirname(current_dir))

import utils  # noqa: E402
from base import Base, count_cluster_genes  # noqa: E402


class MultiAnalysis(Base):
    def __init__(self, cfg, args):
        super().__init__(args=args)
        self.cfg = cfg

    def run(self, h5_dict):
        if 'group' not in self.cfg:
            utils.print_with_time("config 中未配置 group，跳过多样本分析")
            return
        od_multiple = os.path.join(self.Result, "4.multiple")
        utils.mkfolder(od_multiple)
        group_list = self.cfg['group'].split(";")
        cmd_multi = ""
        for item in group_list:
            case_samples = []
            control_samples = []
            group_name = re.sub(":.*", "", item)
            utils.print_with_time(group_name)
            item2 = re.sub(r'^.*?:|/\d+$', '', item)
            case_str, control_str = item2.split("_vs_")
            case_samples.extend([s if s != "" else None for s in case_str.split("__")])
            utils.print_with_time(case_samples)
            control_samples.extend([s if s != "" else None for s in control_str.split("__")])
            utils.print_with_time(control_samples)
            if None in case_samples:
                utils.print_with_time(group_name + " No case sample")
                sys.exit(group_name + " No case sample")
            if None in control_samples:
                utils.print_with_time(group_name + " No control sample")
                control_samples = []
            # 是否批次校正由 -g 尾缀决定（/1 不校正；/batch 或其他做Harmony），无需单独传参
            h5ad_files = ",".join([h5_dict[i] for i in case_samples + control_samples])
            cmd = '''{python} {path}/multi_sample_integrate.py -i {h5ad} -o {od} -c {config} -g {sample}
                '''.format(python=self.cfg['python'], path=current_dir, h5ad=h5ad_files, od=od_multiple, config=self.config, sample=item)
            cmd_multi += "\n" + cmd
        utils.print_with_time("6.multi.sh: " + cmd_multi)
        consume_time = utils.RInterface.runcmd(cmd=cmd_multi, shellfile=os.path.join(self.script, "6.multi.sh"), threads=len(group_list))
        utils.print_with_time("Step 6.multi.sh consume: " + consume_time + "秒")
        # 统计 marker 基因数目
        cluster_marker_stat = count_cluster_genes(file_pattern=os.path.join(od_multiple, "cluster_DE/marker_analysis/*.all.marker.xls"))
        cluster_marker_stat.to_csv(os.path.join(od_multiple, "cluster.marker.txt"), sep="\t", index=True, index_label='group')
        up_sample_marker_stat = count_cluster_genes(file_pattern=os.path.join(od_multiple, "sample_DE/marker_analysis/*all.marker_up*"))
        up_sample_marker_stat.to_csv(os.path.join(od_multiple, "sample.up.marker.txt"), sep="\t", index=True, index_label='group')
        down_sample_marker_stat = count_cluster_genes(file_pattern=os.path.join(od_multiple, "sample_DE/marker_analysis/*all.marker_down*"))
        down_sample_marker_stat.to_csv(os.path.join(od_multiple, "sample.down.marker.txt"), sep="\t", index=True, index_label='group')

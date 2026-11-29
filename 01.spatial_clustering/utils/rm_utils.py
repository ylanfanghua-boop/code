# -*- coding: utf-8 -*-
from datetime import datetime
'''
脚本说明：此部分脚本存储基本操作函数,
'''
import os
import sys
import subprocess
import time
from multiprocessing import Pool

#
color_36 = ["#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF","#66C2A5","#E5C494",
            "#8DA0CB","#A6D854","#FFD92F", "#B3B3B3", "#8DD3C7", "#FFFFB3", "#BEBADA","#FB8072","#80B1D3", "#FDB462", 
            "#B3DE69", "#FCCDE5", "#D9D9D9", "#BC80BD", "#CCEBC5","#FFED6F", "#A6CEE3","#1F78B4", "#B2DF8A", "#33A02C", 
            "#FB9A99","#FDBF6F", "#CAB2D6", "#6A3D9A", "#DB70DB","#B15928"
]

color_101 = ["#FFDBEF","#1CE6FF","#FF34FF","#FF4A46","#008941","#006FA6","#A30059","#7A4900","#0000A6","#63FFAC",
           "#B79762","#004D43","#8FB0FF","#997D87","#5A0007","#809693","#6A3A4C","#1B4400","#4FC601","#3B5DFF",
           "#4A3B53","#FF2F80","#61615A","#BA0900","#6B7900","#00C2A0","#FFAA92","#FF90C9","#B903AA","#D16100",
           "#DDEFFF","#000035","#7B4F4B","#A1C299","#300018","#0AA6D8","#013349","#00846F","#372101","#FFB500",
           "#C2FFED","#A079BF","#CC0744","#C0B9B2","#C2FF99","#001E09","#00489C","#6F0062","#0CBD66","#EEC3FF",
           "#456D75","#B77B68","#7A87A1","#788D66","#885578","#FAD09F","#FF8A9A","#D157A0","#BEC459","#456648",
           "#0086ED","#886F4C","#34362D","#B4A8BD","#00A6AA","#452C2C","#636375","#A3C8C9","#FF913F","#938A81",
           "#575329","#00FECF","#B05B6F","#8CD0FF","#3B9700","#04F757","#C8A1A1","#1E6E00","#7900D7","#A77500",
           "#6367A9","#A05837","#6B002C","#772600","#D790FF","#9B9700","#549E79","#FFF69F","#201625","#72418F",
           "#BC23FF","#99ADC0","#3A2465","#922329","#5B4534","#FDE8DC","#404E55","#0089A3","#CB7E98","#A4E804",
           "#324E72"
]
#创建文件夹
def mkfolder(dir):
    if not os.path.exists(dir):
        os.mkdir(dir)
    else:
        print('folder '+dir+' exist!')

def print_with_time(*args, **kwargs):
    # 获取当前时间并格式化
    current_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    
    # 将时间戳添加到打印内容前
    print(f"[{current_time}]", *args, **kwargs)

def check_library_value(library_value, valid_values):
    """
    检查给定的库名称是否在有效值列表中。
    
    :param library_value: 要检查的库名称
    :param valid_values: 有效值列表
    """
    if library_value not in valid_values:
        lib_str = ', '.join(valid_values)
        print_with_time("Error: Invalid value '{library}'. Must be one of {lib_str}.".format(
            library=library_value, lib_str=lib_str
        ))
        sys.exit(1)

def create_symlink_if_not_exists(source, link_name):
    """
    如果源文件存在且目标符号链接不存在，则创建符号链接。
    
    :param source: 源文件路径
    :param link_name: 符号链接的名称
    """
    if os.path.exists(source) and not os.path.exists(link_name):
        subprocess.run(['ln', '-s', source, link_name], check=True)
        print_with_time(f"Created symlink: {link_name} -> {source}")
    else:
        if not os.path.exists(source):
            print_with_time(f"Source file does not exist: {source}")
        if os.path.exists(link_name):
            print_with_time(f"Symlink already exists: {link_name}")

#解析配置文件
class ConfigParser:
    def __init__(self, file_path):
        self.config = {}
        self.load_config(file_path)
    
    def load_config(self, file_path):
        """读取并解析配置文件"""
        try:
            with open(file_path, 'r',encoding='utf-8') as file:
                for line in file:
                    line = line.strip()
                    
                    # 跳过空行和以 # 开头的注释行
                    if not line or line.startswith('#'):
                        continue
                    
                    # 分割行并解析属性和值
                    parts = line.split('\t')
                    if len(parts) == 2:
                        key, value = parts
                        self.config[key] = value
                    else:
                        print(f"Warning: Skipping malformed line: {line}")
        except FileNotFoundError:
            print(f"Error: The file {file_path} does not exist.")
        except Exception as e:
            print(f"An error occurred: {e}")

    def get(self, key, default=None):
        """获取指定属性的值"""
        return self.config.get(key, default)

    def set(self, key, value):
        """设置指定属性的值"""
        self.config[key] = value

    def get_all(self):
        """返回整个配置的哈希表（字典）"""
        return self.config

    def __str__(self):
        """返回配置文件的字符串表示"""
        return '\n'.join(f"{key}\t{value}" for key, value in self.config.items())

#解析data文件
class DataParser:
    def __init__(self, file_path):
        self.data_dict = {}
        self.parse_file(file_path)

    def parse_file(self, file_path):
        """解析文件并将结果存储在字典中"""
        try:
            with open(file_path, 'r',encoding='utf-8') as file:
                for line in file:
                    line = line.strip()

                    # 跳过以 # 开头的注释行和空行
                    if not line or line.startswith('#'):
                        continue
                    
                    # 将每行按照制表符（tab）分割成三部分
                    parts = line.split('\t')
                    
                    if len(parts) != 8:
                        print(f"Warning: Skipping malformed line: {line}")
                        continue
                    sample, str1, str2, str3, str4, str5, str6, str7 = parts
                    self.data_dict[sample] = (str1, str2,str3, str4, str5, str6, str7)
        
        except FileNotFoundError:
            print(f"Error: The file {file_path} does not exist.")
        except Exception as e:
            print(f"An error occurred: {e}")

    def get_data(self):
        """返回解析后的数据字典"""
        return self.data_dict

#执行shell和R命令
class RInterface:
    @staticmethod
    def run_r_script(script_path, args=None):#调用部分R脚本直接分析
        command = ['Rscript', script_path]
        if args:
            command.extend(args)
        subprocess.run(command, check=True)
    
    def writefile(strings,outfile):
        f=open(outfile,"w")
        f.write(strings+'\n')
        f.close()

    def runcmd_bp(cmd, shellfile, threads = 4, wait = True): # local # sge  // threads
        shelldonefile = shellfile+'.done'
        RInterface.writefile(cmd,shellfile)
        if os.path.exists(shelldonefile):
            return '0'
        command_line = "/usr/local/bin/paralleltask {} -t local -m {} --disable_convert_path".format(shellfile,threads)
        start_time = time.time()
        if not os.path.exists(shelldonefile):
            os.system(command_line)
        end_time = time.time()
        runtime = end_time - start_time
        return str(runtime)

    def runcmd(cmd, shellfile, threads = 4):
        shelldonefile = shellfile + '.done'
        RInterface.writefile(cmd, shellfile)
        # 已完成，直接返回
        if os.path.exists(shelldonefile):
            print(f"[INFO] Skip finished job: {shellfile}")
            return "0.00"
        cmd_run = [
            "/usr/local/bin/paralleltask",
            shellfile,
            "-t", "local",
            "-m", str(threads),
            "--disable_convert_path"
        ]
        #'''
        start_time = time.time()
        ret = subprocess.run(cmd_run)
        end_time = time.time()
        runtime = end_time - start_time
        # 1️⃣ paralleltask 本身失败
        if ret.returncode != 0:
            print(f"[ERROR] paralleltask failed: {shellfile}", file=sys.stderr)
            sys.exit(1)
        # 2️⃣ shell 没正常结束（.done 没生成）
        if not os.path.exists(shelldonefile):
            print(f"[ERROR] Shell finished but .done missing: {shellfile}", file=sys.stderr)
            sys.exit(1)
        print(f"[INFO] Job finished: {shellfile}")
        runtime_str = f"{runtime:.2f}"
        #'''
        runtime_str ="000"
        return runtime_str
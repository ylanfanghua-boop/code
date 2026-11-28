'''
文件以及文件夹操作
'''
import os
import subprocess
from .logger import print_with_time

def mkfolder(path):
    os.makedirs(
        path,
        exist_ok=True
    )

def create_symlink_if_not_exists(source, link_name):
    """
    如果源文件存在且目标符号链接不存在，则创建符号链接。
    :param source: 源文件路径
    :param link_name: 符号链接的名称
    """
    if os.path.exists(source) and not os.path.exists(link_name):
        subprocess.run(['ln', '-s', source, link_name], check = True)
        print_with_time(
            f"Created symlink: {link_name} -> {source}"
        )
    else:
        if not os.path.exists(source):
            print_with_time(
                f"Source file does not exist: {source}"
            )
        if os.path.exists(link_name):
            print_with_time(
                f"Symlink already exists: {link_name}"
            )

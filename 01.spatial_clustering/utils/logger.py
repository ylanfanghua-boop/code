'''
输出字符串信息增加日期
'''
from datetime import datetime

def print_with_time(*args, **kwargs):
    """带时间戳打印，等价于 rm_utils.print_with_time。"""
    t = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{t}]", *args, **kwargs)

class Logger:
    @staticmethod
    def info(msg):
        t = datetime.now().strftime(
            "%Y-%m-%d %H:%M:%S"
        )
        print(f"[{t}] {msg}")
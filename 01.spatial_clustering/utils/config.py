'''
解析配置文件:
1. # 开头的注释行
2.要求tab分隔
'''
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

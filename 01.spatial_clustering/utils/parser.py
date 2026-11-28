'''
解析data文件:
1. # 开头的注释行
2.要求tab分隔
'''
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

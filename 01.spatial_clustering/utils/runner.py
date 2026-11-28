'''
执行shell和R命令
'''
import subprocess
import time
import os
import sys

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
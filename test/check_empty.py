import os
import numpy as np


def compare_binary_files(file1, file2, dtype=np.float32, atol=1e-8):
    """对比两个二进制文件内容是否一致"""
    if not os.path.exists(file1) or not os.path.exists(file2):
        return False, "文件不存在"

    # 获取文件大小检查
    size1 = os.path.getsize(file1)
    size2 = os.path.getsize(file2)
    if size1 != size2:
        return False, f"文件大小不一: {size1} vs {size2} bytes"

    # 读取数据
    data1 = np.fromfile(file1, dtype=dtype)
    data2 = np.fromfile(file2, dtype=dtype)

    # 计算差异
    diff = np.abs(data1 - data2)
    max_diff = np.max(diff)

    is_close = np.allclose(data1, data2, atol=atol)
    return is_close, f"最大绝对误差: {max_diff:.2e}"


def run_verification(dir_a, dir_b):
    print(f"{'文件名':<40} | {'状态':<10} | {'详细信息'}")
    print("-" * 80)

    # 1. 对比两个文件夹下名字相同的文件 (例如 letkf_cycle_*)
    files_a = [f for f in os.listdir(dir_a) if f.startswith("letkf_")]
    for f in sorted(files_a):
        path_a = os.path.join(dir_a, f)
        path_b = os.path.join(dir_b, f)

        status, msg = compare_binary_files(path_a, path_b, dtype=np.float32)
        result = "✅ 一致" if status else "❌ 差异"
        print(f"{f:<40} | {result:<10} | {msg}")

    print("\n" + "=" * 80 + "\n")

    # 2. 对比带有 python_ 前缀的文件 (例如 nn_cycle_ vs python_nn_cycle_)
    # 假设都在 dir_a 目录下
    nn_files = [f for f in os.listdir(dir_a) if f.startswith("nn_cycle_")]
    for f in sorted(nn_files):
        nn_path = os.path.join(dir_a, f)
        py_path = os.path.join(dir_b, "python_" + f)

        # 注意：这里可能需要根据你之前的 Kind 结果调整 dtype
        # 如果 Fortran 存的是 real*8，用 np.float32；如果是 real*4，用 np.float32
        status, msg = compare_binary_files(nn_path, py_path, dtype=np.float32)
        result = "✅ 一致" if status else "❌ 差异"
        print(f"{('vs python_'+f):<40} | {result:<10} | {msg}")


if __name__ == "__main__":
    # 修改为你的实际路径
    path_to_fortran_outputs = "./empty-no-python"
    path_to_other_outputs = "./empty-python"

    run_verification(path_to_fortran_outputs, path_to_other_outputs)

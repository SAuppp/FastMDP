import os
import random

input_path = "/home/Jinping/workspace/MDP/dataset/GKD-b"
output_path = "/home/Jinping/workspace/MDP/dataset/GKD-b_noise"

# 确保输出目录存在
os.makedirs(output_path, exist_ok=True)

# 遍历 input_path 下所有 txt 文件
for filename in os.listdir(input_path):
    if filename.endswith(".txt"):
        input_file = os.path.join(input_path, filename)
        output_file = os.path.join(output_path, filename)

        with open(input_file, "r") as fin:
            lines = fin.readlines()

        # 第一行保持不变
        new_lines = [lines[0]]

        # 从第二行开始处理
        for line in lines[1:]:
            parts = line.strip().split()
            if len(parts) == 3:  # 两个整数 + 一个浮点数
                a, b, val = parts
                val = float(val)

                # 随机选择 0.99 或 1.01 进行缩放
                val *= random.choice([0.99, 1.01])

                new_line = f"{a} {b} {val:.5f}\n"
                new_lines.append(new_line)
            else:
                # 防止意外情况
                new_lines.append(line)

        # 写入 output_path 下的文件
        with open(output_file, "w") as fout:
            fout.writelines(new_lines)

print("处理完成！")

#!/usr/bin/env python3
import sys
import numpy as np

def read_instance(path):
    with open(path, "r") as f:
        # 第一行：n 和 k
        header = f.readline().strip().split()
        if len(header) < 2:
            raise ValueError("First line must contain n and k.")
        n, k = map(int, header[:2])

        # 初始化距离矩阵
        D = np.zeros((n, n), dtype=float)

        # 读取 n*(n-1)/2 行
        for line in f:
            if not line.strip():
                continue
            i, j, w = line.strip().split()
            i, j, w = int(i), int(j), float(w)
            D[i, j] = w
            D[j, i] = w

        # 对称化，防止数值偏差
        D = 0.5 * (D + D.T)
        return n, k, D

def is_euclidean(D, tol=1e-6, debug=True):
    n = D.shape[0]
    D2 = D ** 2
    H = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * H @ D2 @ H
    eigvals = np.linalg.eigvalsh(B)

    if debug:
        print("=== Debug Info ===")
        print(f"Tolerance (tol): {tol}")
        print(f"Smallest eigenvalue: {eigvals.min():.6e}")
        print(f"Largest eigenvalue: {eigvals.max():.6e}")
        print("==================")

    return np.all(eigvals >= -tol)

def main():
    if len(sys.argv) != 2:
        print("Usage: python check_Euclidean.py <input_path>")
        sys.exit(1)

    path = sys.argv[1]
    try:
        n, k, D = read_instance(path)
    except Exception as e:
        print(f"Error reading file: {e}")
        sys.exit(1)

    if is_euclidean(D, tol=5e-2, debug=0):
        print("Input instance is Euclidean")
    else:
        print("Input instance is NOT Euclidean")

if __name__ == "__main__":
    main()

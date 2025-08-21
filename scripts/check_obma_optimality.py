def load_exact_lines(sdp1_path, solver_path):
    lines = []

    with open(sdp1_path, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith('*') and len(line) > 11 and line[2] == 'i' and line[11] == 'G' and line[15] == 'b':
                lines.append(line.strip())

    with open(solver_path, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith('*') and len(line) > 11 and line[2] == 'i' and line[11] == 'S':
                lines.append(line.strip())

    return lines

def check_file(lines, heuristic_file, i, suffix=""):
    with open(heuristic_file, 'r', encoding='utf-8') as f:
        for line in f:
            if i+1 >= len(lines):
                break
            i += 1
            if not lines[i] or lines[i][-1] != '1':
                continue
            parts_exact = lines[i].split()
            parts_heu = line.strip().split()
            try:
                opt = float(parts_exact[4])
                heu = float(parts_heu[6])
            except (IndexError, ValueError):
                continue
            # print(opt, heu)
            if abs(opt - heu) > 1e-3:
                out_str = parts_exact[2]
                if suffix:
                    out_str += suffix
                print(out_str)
            # else:
                # print("%s %s\n" % (parts_exact[2],parts_exact[2]))
    return i

def main():
    sdp1_path = "/home/Jinping/workspace/MDP/result/sdp1_log.txt"
    solver_path = "/home/Jinping/workspace/MDP/result/solver_log.txt"
    gkd_b_path = "/home/Jinping/workspace/MDP/result/GKD-b-obma.txt"
    gkd_b_noise_path = "/home/Jinping/workspace/MDP/result/GKD-b_noise-obma.txt"
    som_a_path = "/home/Jinping/workspace/MDP/result/SOM-a-obma.txt"
    print("Suboptimal cases (if any):")

    lines = load_exact_lines(sdp1_path, solver_path)

    i = -1
    i = check_file(lines, gkd_b_path, i)
    i = check_file(lines, gkd_b_noise_path, i, suffix="_noise")
    i = check_file(lines, som_a_path, i)

if __name__ == "__main__":
    main()

# 读取 bbmax sdp 和 solver 的实验结果，生成表格

lines_FastMDP = []
with open("result/solver_log.txt") as f:
    lines_FastMDP = [line.rstrip() for line in f if line[0] == '*']

lines_BBmax = []
with open("result/bbmax_log.txt") as f:
    lines_BBmax = [line.rstrip() for line in f if line[0] == '*']

lines_RMR = []
with open("result/sdp_log.txt") as f:
    lines_RMR = [line.rstrip() for line in f if line[0] == '*']

lines_tlinear = []
with open("result/tlinear_log_raw.txt") as f:
    lines_tlinear = [line.rstrip() for line in f if line[0] == '*' and line[2] == 'i']

lines_FastSDR = []
with open("result/sdp1_log.txt") as f:
    lines_FastSDR = [line.rstrip() for line in f if line[0] == '*']

for i in range(0, 35):
    split = lines_FastMDP[5 * i].split(" ")
    name = split[2]
    pos1 = name.find("_n")
    pos2 = name.find("_m")
    n = name[pos1 + 2:pos2]
    m = name[pos2 + 2:]

    num_opt = 0
    total_opt = 0.0

    total_time_RMR = 0
    num_solved_RMR = 0

    total_time_BBmax = 0
    num_solved_BBmax = 0

    total_time_tlinear = 0
    num_solved_tlinear = 0

    total_time_FastSDR = 0
    num_solved_FastSDR = 0

    total_time_FastMDP = 0
    num_solved_FastMDP = 0

    print("\\hline")

    for j in range(5 * i, 5 * i + 5):
        opt = -1.0

        time_RMR = '-'
        if lines_RMR[j][-1] == '1':
            split = lines_RMR[j].split(" ")
            opt = float(split[4])
            time_RMR = "{:.3f}".format(float(split[10]))
            total_time_RMR += float(split[10])
            num_solved_RMR += 1
        
        time_BBmax = '-'
        if lines_BBmax[j][-1] == '1':
            split = lines_BBmax[j].split(" ")
            opt = float(split[4])
            time_BBmax = "{:.3f}".format(float(split[6]))
            total_time_BBmax += float(split[6])
            num_solved_BBmax += 1

        time_tlinear = '-'
        split = lines_tlinear[j].split(" ")
        gap = float(split[13][0:-1])
        if gap == 0.0:
            opt = float(split[8][0:-1])
            time_tlinear = "{:.3f}".format(float(split[-1]))
            total_time_tlinear += float(split[-1])
            num_solved_tlinear += 1

        time_FastSDR = '-'
        if lines_FastSDR[j][-1] == '1':
            split = lines_FastSDR[j].split(" ")
            opt = float(split[4])
            time_FastSDR = "{:.3f}".format(float(split[10]))
            total_time_FastSDR += float(split[10])
            num_solved_FastSDR += 1

        time_FastMDP = '-'
        if lines_FastMDP[j][-1] == '1':
            split = lines_FastMDP[j].split(" ")
            opt = float(split[4])
            time_FastMDP = "{:.3f}".format(float(split[6]))
            total_time_FastMDP += float(split[6])
            num_solved_FastMDP += 1
        
        if opt >= 0:
            num_opt += 1
            total_opt += opt

        name = ""
        if j % 5 == 0:
            name = "\\multirow{{5}}{{*}}{{$({}, {})$}}".format(n, m)
        opt_str = "-" if opt < 0 else "{:.3f}".format(opt)
        print("%-30s & %-10s & %-10s & %-10s & %-10s & %-10s & %-10s\\\\" % (name, opt_str, time_RMR, time_BBmax, time_tlinear, time_FastSDR, time_FastMDP))
        
    print("\\hline")
    average_opt = "-" if num_opt < 5 else "{:.3f}".format(total_opt / num_opt)
    average_time_RMR = "-" if num_solved_RMR < 5 else "{:.3f}".format(total_time_RMR / num_solved_RMR)
    average_time_BBmax = "-" if num_solved_BBmax < 5 else "{:.3f}".format(total_time_BBmax / num_solved_BBmax)
    average_time_tlinear = "-" if num_solved_tlinear < 5 else "{:.3f}".format(total_time_tlinear / num_solved_tlinear)
    average_time_FastSDR = "-" if num_solved_FastSDR < 5 else "{:.3f}".format(total_time_FastSDR / num_solved_FastSDR)
    average_time_FastMDP = "-" if num_solved_FastMDP < 5 else "{:.3f}".format(total_time_FastMDP / num_solved_FastMDP)
    print("%-30s & %-10s & %-10s & %-10s & %-10s & %-10s & %-10s\\\\" % ("average", average_opt, average_time_RMR, average_time_BBmax, average_time_tlinear, average_time_FastSDR, average_time_FastMDP))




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

for i in range(0, 175):
    split = lines_FastMDP[i].split(" ")
    name = split[2]
    pos1 = name.find("_n")
    pos2 = name.find("_m")
    n = name[pos1 + 2:pos2]
    m = name[pos2 + 2:]

    opt = '-'

    time_RMR = '-'
    if lines_RMR[i][-1] == '1':
        split = lines_RMR[i].split(" ")
        opt = "{:.3f}".format(float(split[4]))
        time_RMR = "{:.3f}".format(float(split[10]))
    
    time_BBmax = '-'
    if lines_BBmax[i][-1] == '1':
        split = lines_BBmax[i].split(" ")
        opt = "{:.3f}".format(float(split[4]))
        time_BBmax = "{:.3f}".format(float(split[6]))

    time_tlinear = '-'
    split = lines_tlinear[i].split(" ")
    gap = float(split[13][0:-1])
    if gap == 0.0:
        opt = "{:.3f}".format(float(split[8][0:-1]))
        time_tlinear = "{:.3f}".format(float(split[-1]))

    time_FastSDR = '-'
    if lines_FastSDR[i][-1] == '1':
        split = lines_FastSDR[i].split(" ")
        time_FastSDR = "{:.3f}".format(float(split[10]))

    time_FastMDP = '-'
    if lines_FastMDP[i][-1] == '1':
        split = lines_FastMDP[i].split(" ")
        opt = "{:.3f}".format(float(split[4]))
        time_FastMDP = "{:.3f}".format(float(split[6]))

    name = ""
    if i % 5 == 0:
        print("\\hline")
        name = "\\multirow{{5}}{{*}}{{$({}, {})$}}".format(n, m)
    print("%-30s & %-10s & %-10s & %-10s & %-10s & %-10s & %-10s\\\\" % (name, opt, time_RMR, time_BBmax, time_tlinear, time_FastSDR, time_FastMDP))


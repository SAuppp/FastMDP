# 读取 bbmax sdp 和 solver 的实验结果，生成表格

lines = []
with open("result/solver_log.txt") as f:
    lines = [line.rstrip() for line in f if line[0] == '*']

lines1 = []
with open("result/bbmax_log.txt") as f:
    lines1 = [line.rstrip() for line in f if line[0] == '*']

lines2 = []
with open("result/sdp_log.txt") as f:
    lines2 = [line.rstrip() for line in f if line[0] == '*']

lines3 = []
with open("result/tlinear_log.txt") as f:
    lines3 = [line.rstrip() for line in f]

num_instance = (int)(len(lines) / 5)
assert(len(lines) == len(lines1))
assert(len(lines) == len(lines2))
assert(num_instance == len(lines3))

print("%-10s %-10s %-10s %-10s %-10s %-10s %-10s %-10s %-10s" % ("instance", "time", "#opt", "time", "#opt", "time", "#opt", "time", "#opt"))

for i in range(0, num_instance):
    split = lines[5 * i].split(" ")
    name = split[2]
    pos1 = name.find("_n")
    pos2 = name.find("_m")
    n = name[pos1 + 2:pos2]
    m = name[pos2 + 2:]

    num_solved = 0
    total_time = 0.0
    for j in range(5 * i, 5 * i + 5):
        if lines[j][-1] == '1':
            num_solved += 1
            split = lines[j].split(" ")
            time = float(split[6])
            total_time += time
    average_time = "-"
    if num_solved == 5:
        average_time = "{:.3f}".format(total_time / num_solved)

    num_solved1 = 0
    total_time1 = 0.0
    for j in range(5 * i, 5 * i + 5):
        if lines1[j][-1] == '1':
            num_solved1 += 1
            split = lines1[j].split(" ")
            time = float(split[6])
            total_time1 += time
    average_time1 = "-"
    if num_solved1 == 5:
        average_time1 = "{:.3f}".format(total_time1 / num_solved1)

    num_solved2 = 0
    total_time2 = 0.0
    for j in range(5 * i, 5 * i + 5):
        if lines2[j][-1] == '1':
            num_solved2 += 1
            split = lines2[j].split(" ")
            time = float(split[10])
            total_time2 += time
    average_time2 = "-"
    if num_solved2 == 5:
        average_time2 = "{:.3f}".format(total_time2 / num_solved2)

    num_solved3 = lines3[i].split(" ")[3]
    average_time3 = lines3[i].split(" ")[2]

    name = "({}, {})".format(n, m)
    print("%-10s %-10s %-10d %-10s %-10d %-10s %-10s %-10s %-10d" % (name, average_time2, num_solved2, average_time1, num_solved1, average_time3, num_solved3, average_time, num_solved))

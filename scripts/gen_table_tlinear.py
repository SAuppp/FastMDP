lines = []
with open("result/tlinear_log_raw.txt") as f:
    lines = [line.rstrip() for line in f if line[0] == '*' and line[2] == 'i']

print(len(lines))

num_instance = int(len(lines) / 5)

for i in range(0, num_instance):
    split = lines[5 * i].split(" ")
    name = split[2]
    pos1 = name.find("_n")
    pos2 = name.find("_m")
    n = name[pos1 + 2:pos2]
    pos3 = n.find("_n")
    if pos3 != -1:
        n = n[pos3 + 2:pos2]
    m = name[pos2 + 2:name.find(".")]
    num_solved = 0
    total_time = 0.0
    for j in range(5 * i, 5 * i + 5):
        split = lines[j].split(" ")
        gap = float(split[13][0:-1])
        if gap != 0.0:
            continue
        num_solved += 1
        time = float(split[-1])
        total_time += time

    average_time = "-"
    if num_solved == 5:
        average_time = "{:.3f}".format(total_time / num_solved)

    print("(%s, %s) %s %d" % (n, m, average_time, num_solved))


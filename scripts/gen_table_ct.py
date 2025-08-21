lines = []
with open("result/GKD-b-ct.txt") as f:
    lines = [line.rstrip() for line in f if line[0] == 'G']

for i in range(0, 10):
    split = lines[5 * i].split(" ")
    name = split[1]
    pos1 = name.find("_n")
    pos2 = name.find("_m")
    pos3 = name.find(".txt")
    n = name[pos1 + 2:pos2]
    m = name[pos2 + 2:pos3]

    num_solved = 0
    total_time = 0.0
    for j in range(5 * i, 5 * i + 5):
        split = lines[j].split(" ")
        if split[-3] == '0':
            num_solved += 1
            time = float(split[-2])
            total_time += time
    average_time = "-"
    if num_solved == 5:
        average_time = "{:.3f}".format(total_time / num_solved)

    name = "({}, {})".format(n, m)
    print("%-10s && %-10s & %-10d\\\\" % (name, average_time, num_solved))

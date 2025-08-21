log_file=result/tlinear_log_raw.txt
if [ -f $log_file ]
then
    echo >> $log_file
fi
date +"%Y-%m-%d %H:%M:%S" >> $log_file
for instance in `(ls -1v dataset/GKD-a)`
do
    ./bin/tlinear dataset/GKD-a/$instance >> $log_file 2>&1
done

for instance in `(ls -1v dataset/GKD-b)`
do
    ./bin/tlinear dataset/GKD-b/$instance >> $log_file 2>&1
done

for instance in `(ls -1v dataset/SOM-a)`
do
    ./bin/tlinear dataset/SOM-a/$instance >> $log_file 2>&1
done

for instance in `(ls -1v dataset/GKD-b_noise)`
do
    ./bin/tlinear dataset/GKD-b_noise/$instance >> $log_file 2>&1
done
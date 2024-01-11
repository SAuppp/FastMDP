log_file=result/tlinear_log.txt
if [ -f $log_file ]
then
    echo >> $log_file
fi
date +"%Y-%m-%d %H:%M:%S" >> $log_file
for instance in `(ls -1v dataset/GKD-a)`
do
    ./tlinear dataset/GKD-a/$instance >> $log_file 2>&1
done

for instance in `(ls -1v dataset/GKD-b)`
do
    ./tlinear dataset/GKD-b/$instance >> $log_file 2>&1
done

for instance in `(ls -1v dataset/SOM-a)`
do
    ./tlinear dataset/SOM-a/$instance >> $log_file 2>&1
done

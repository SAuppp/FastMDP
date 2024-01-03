log_file=result/FastMDP_upper_log.txt
if [ -f $log_file ]
then
    echo >> $log_file
fi
date +"%Y-%m-%d %H:%M:%S" >> $log_file
# for instance in `(ls -1v dataset/GKD-a)`
# do
#     ./FastMDP_upper dataset/GKD-a/$instance >> $log_file 2>&1
# done

for instance in `(ls -1v dataset/GKD-b)`
do
    ./FastMDP_upper dataset/GKD-b/$instance >> $log_file 2>&1
done

# for instance in `(ls -1v dataset/SOM-a)`
# do
#     ./FastMDP_upper dataset/SOM-a/$instance >> $log_file 2>&1
# done

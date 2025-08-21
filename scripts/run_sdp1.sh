# log_file=result/sdp1_log.txt
# if [ -f $log_file ]
# then
#     echo >> $log_file
# fi
# date +"%Y-%m-%d %H:%M:%S" >> $log_file
# for instance in `(ls -1v dataset/GKD-c)`
# do
#     ./bin/sdp1 dataset/GKD-c/$instance 2>> $log_file
# done

log_file=result/sdp1_log.txt
if [ -f $log_file ]
then
    echo >> $log_file
fi
date +"%Y-%m-%d %H:%M:%S" >> $log_file
for instance in `(ls -1v dataset/GKD-a)`
do
    ./bin/sdp1 dataset/GKD-a/$instance 2>> $log_file
done

for instance in `(ls -1v dataset/GKD-b)`
do
    ./bin/sdp1 dataset/GKD-b/$instance 2>> $log_file
done

for instance in `(ls -1v dataset/SOM-a)`
do
    ./bin/sdp1 dataset/SOM-a/$instance 2>> $log_file
done

for instance in `(ls -1v dataset/GKD-b_noise)`
do
    ./bin/sdp1 dataset/GKD-b_noise/$instance 2>> $log_file
done
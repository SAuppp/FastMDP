log_file=result/sdp_log.txt
if [ -f $log_file ]
then
    echo >> $log_file
fi
date +"%Y-%m-%d %H:%M:%S" >> $log_file
for instance in `(ls -1v dataset/GKD-a)`
do
    ./bin/sdp dataset/GKD-a/$instance 2>> $log_file
done

for instance in `(ls -1v dataset/GKD-b)`
do
    ./bin/sdp dataset/GKD-b/$instance 2>> $log_file
done

for instance in `(ls -1v dataset/SOM-a)`
do
    ./bin/sdp dataset/SOM-a/$instance 2>> $log_file
done

for instance in `(ls -1v dataset/GKD-b_noise)`
do
    ./bin/sdp dataset/GKD-b_noise/$instance 2>> $log_file
done
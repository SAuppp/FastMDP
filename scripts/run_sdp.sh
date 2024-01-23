log_file=result/sdp_log.txt
if [ -f $log_file ]
then
    echo >> $log_file
fi
date +"%Y-%m-%d %H:%M:%S" >> $log_file
for instance in `(ls -1v dataset/GKD-a)`
do
    ./sdp dataset/GKD-a/$instance 2>> $log_file
done

for instance in `(ls -1v dataset/GKD-b)`
do
    ./sdp dataset/GKD-b/$instance 2>> $log_file
done

for instance in `(ls -1v dataset/SOM-a)`
do
    ./sdp dataset/SOM-a/$instance 2>> $log_file
done

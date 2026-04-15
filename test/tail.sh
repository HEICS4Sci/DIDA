export QUEUE_NAME="$1"
export LINE="$2"

watch -n 1 "
echo \"===== \$QUEUE_NAME FREE NODES =====\";
dinfo -q | awk -v q=\"\$QUEUE_NAME\" '\$1==q && \$2==\"OK\" {print \"Free Nodes:\", \$3}';

echo \"===== \$QUEUE_NAME   JOBS     =====\";
djob -q \$QUEUE_NAME -u zhouyongxiao -w;

echo \"===== \$QUEUE_NAME  JOB TAIL  =====\";
djob -q \$QUEUE_NAME -o name | tail -n +2 | xargs -I{} sh -c 'echo; echo ===== {} =====; tail -n $LINE {}/log.out';
"
export QUEUE_NAME="$1"
export LINE="$2"
watch -n 1 'djob -q "$QUEUE_NAME" -u zhouyongxiao ; djob -o name | tail -n +2 | xargs -I{} sh -c "echo ==== {} ====; tail -n "$LINE" {}/log.out"'
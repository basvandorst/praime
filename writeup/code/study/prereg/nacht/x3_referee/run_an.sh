ulimit -v 700000
while kill -0 202296 2>/dev/null; do sleep 5; done
nice -n 10 python3 tb_analyze.py 12,13

ulimit -v 700000
while kill -0 202082 2>/dev/null; do sleep 5; done
nice -n 10 python3 oddq.py 3141

ulimit -v 700000
/usr/bin/time -v ./twins short 10000 out/s 1e7 1e8 1e9 1e10 2> out/s.log

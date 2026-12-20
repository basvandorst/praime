ulimit -v 700000
for x in 1e5 1e6 1e7; do /usr/bin/time -v ./twins full $x out/f 2> out/f_$x.log; done

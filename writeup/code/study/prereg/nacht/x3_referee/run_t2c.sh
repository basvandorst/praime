ulimit -v 700000
nice -n 10 python3 test_t2.py 1 70001 1500 2 15 rep,rep,rand,d4a2
nice -n 10 python3 test_t2.py 2 70002 600 2 11 rep,rep,rand,d4a2
nice -n 10 python3 test_t2.py 3 70003 300 2 9 rep,rep,rand,d4a2

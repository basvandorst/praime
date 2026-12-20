ulimit -v 700000
nice -n 10 python3 test_t2.py 1 31337 400 2 14 rand,rep,d4a2
nice -n 10 python3 test_t2.py 2 4242 200 2 11 rand,rep,d4a2
nice -n 10 python3 test_t2.py 3 2718 120 2 9 rand,rep,d4a2

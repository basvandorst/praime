ulimit -v 700000
nice -n 10 python3 test_t2.py 1 55501 2000 2 16 rand,rep,d4a2
nice -n 10 python3 test_t2.py 2 55502 800 2 12 rand,rep,d4a2
nice -n 10 python3 test_t2.py 3 55503 400 2 10 rand,rep,d4a2
nice -n 10 python3 test_t2.py 4 55504 120 2 7 rand,rep,d4a2
nice -n 10 python3 test_cor.py 8128

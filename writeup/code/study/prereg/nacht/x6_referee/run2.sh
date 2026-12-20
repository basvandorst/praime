ulimit -v 700000
for args in "2 2 4 12 0 1" "3 2 3 10 0 1" "2 3 3 12 0 1" "2 2 5 14 40 3" "2 3 4 14 12 5" "3 2 4 10 12 5" "2 4 3 14 15 9" "3 3 2 10 0 2" "2 3 4 14 10 11" "3 2 4 10 10 13"; do
  nice -n 10 python3 lfun2.py $args
done
echo DONE

set -e
cd /home/bas/praime/writeup/code/study/gap/h264
PY=/home/bas/praime/.venv/bin/python3
echo "=== (a) top zero block on the 1e12 cell"
(ulimit -v 1500000; timeout 600 nice $PY -u zsum.py c12 40000 100000)
(ulimit -v 1500000; timeout 900 nice $PY -u mi.py c12 mi_c12_top.json 50000 74921)
echo "=== corrected window metric (post-hoc), all heights"
(ulimit -v 1500000; timeout 300 nice $PY -u wcheck.py c12 20 50 100 300 1000 3000 10000 33190 50000 74921)
echo "=== (b) second cell at 1e13"
(ulimit -v 1500000; timeout 900 nice $PY -u prep.py 1e13 2.4e9 2675 c13)
(ulimit -v 1500000; timeout 900 nice $PY -u zsum.py c13 1 100000)
(ulimit -v 1500000; timeout 900 nice $PY -u mi.py c13 mi_c13.json 1000 10000 33190 74921)
echo "=== clause 3 repair: the feature section 2's 0.323 row actually used"
(ulimit -v 1500000; timeout 600 nice $PY -u gprev.py)
echo ALLDONE

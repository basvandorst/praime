# STATUS (auto, 2026-10-28 07:15:52)

## queue
2026-10-28 05:51:46 perdeg restarted with --mindeg and honest distinct scoring
2026-10-28 05:51:46 START rec_d3_N47_s1e5 :: --N 47 --d 3 --Bsup 1e5 --rms 1e5 --limit 28 --mindeg --report 46
2026-10-28 05:57:00 END rec_d3_N47_s1e5 hits=0 best=0
2026-10-28 05:57:00 START rec_d3_N47_s3e5 :: --N 47 --d 3 --Bsup 3e5 --rms 3e5 --limit 28 --mindeg --report 46
2026-10-28 06:35:22 STOPPED perdeg queue by user request (no brute force); resumable: ./perdeg.sh

## runs (best score so far; params; progress)
### c_d3_n30
N=30 d=3 mode=run Bsup=80000 rms=10000 w=uniform P1=61 limit=2^28 report=28 target=30 ncrt_max=9
[9s] nodes1=4411707 raw=5.196e+10 crt=1.550e+08 masked=9.394e+03 full=9.394e+03 best=30 raw/s=5.562e+09
best lines:  hits:  tasks done: 9265

### c_d4_n30
N=30 d=4 mode=run Bsup=80000 rms=10000 w=uniform P1=61 limit=2^28 report=28 target=30 ncrt_max=9
[135s] nodes1=63973855 raw=6.818e+11 crt=1.980e+09 masked=1.213e+05 full=1.213e+05 best=30 raw/s=5.049e+09
best lines:  hits:  tasks done: 655

### c_d5_n30
N=30 d=5 mode=run Bsup=80000 rms=10000 w=uniform P1=61 limit=2^28 report=28 target=30 ncrt_max=9
[198s] nodes1=96180303 raw=9.253e+11 crt=2.566e+09 masked=1.443e+05 full=1.443e+05 best=30 raw/s=4.662e+09
best lines:  hits:  tasks done: 49

### c_d6_n30
N=30 d=6 mode=run Bsup=80000 rms=10000 w=uniform P1=61 limit=2^28 report=28 target=30 ncrt_max=9
[1480s] nodes1=601462837 raw=5.378e+12 crt=1.212e+10 masked=5.619e+05 full=5.619e+05 best=30 raw/s=3.634e+09
best lines:  hits:  tasks done: 23

### k1000_d2s
N=1000 d=2 mode=count Bsup=2e+06 rms=2e+06 w=uniform P1=251 limit=2^28 report=685 target=700 ncrt_max=9
[53s] nodes1=50600 raw=7.093e+10 crt=7.480e+07 masked=1.547e+05 full=1.547e+05 best=698 raw/s=1.347e+09
best lines: 1944 hits: 0 tasks done: 165529

### k1000_d5
N=1000 d=5 mode=count Bsup=5e+12 rms=5e+11 w=uniform P1=251 strictP=97 budget=200 mindeg=1 limit=2^33 report=415 target=430 ncrt_max=9
[125s] nodes1=12416 raw=1.236e+12 crt=3.892e+08 masked=4.900e+01 full=4.900e+01 best=0 raw/s=9.872e+09
best lines: 0 hits: 0 tasks done: 841

### k100_d5
N=100 d=5 mode=count Bsup=2.4e+08 rms=3e+07 w=uniform P1=97 limit=2^31 report=81 target=85 ncrt_max=9
[260s] nodes1=2160960 raw=6.236e+12 crt=2.134e+09 masked=6.240e+07 full=6.240e+07 best=0 raw/s=2.397e+10
best lines:  hits: 0 tasks done: 0

### k100_d5m
N=100 d=5 mode=count Bsup=3e+07 rms=1e+07 w=uniform P1=97 limit=2^30 report=79 target=85 ncrt_max=9
[1941s] nodes1=20479666 raw=3.746e+13 crt=1.301e+10 masked=2.822e+08 full=2.822e+08 best=0 raw/s=1.930e+10
best lines:  hits: 0 tasks done: 169

### k100_d5s
N=100 d=5 mode=count Bsup=2e+06 rms=2e+06 w=uniform P1=97 limit=2^28 report=79 target=85 ncrt_max=9
[840s] nodes1=13372608 raw=8.660e+12 crt=5.603e+09 masked=5.710e+07 full=5.710e+07 best=83 raw/s=1.031e+10
best lines:  hits: 0 tasks done: 33

### k100_d6s
N=100 d=6 mode=count Bsup=2e+06 rms=2e+06 w=uniform P1=97 limit=2^28 report=78 target=84 ncrt_max=9
[0s] nodes1=0 raw=0.000e+00 crt=0.000e+00 masked=0.000e+00 full=0.000e+00 best=0 raw/s=0.000e+00
best lines: 0 hits: 0 tasks done: 1

### k200_d5s
N=200 d=5 mode=count Bsup=1e+08 rms=3e+07 w=uniform P1=199 limit=2^31 report=126 target=135 ncrt_max=9
[0s] nodes1=0 raw=0.000e+00 crt=0.000e+00 masked=0.000e+00 full=0.000e+00 best=0 raw/s=0.000e+00
best lines: 0 hits: 0 tasks done: 31

### lottery_d5_sup3e5
N=59 d=5 mode=run Bsup=300000 rms=300000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 limit=2^28 report=45 target=59 ncrt_max=9
[660s] nodes1=44407744 raw=6.592e+12 crt=8.020e+09 masked=1.233e+06 full=1.233e+06 best=58 raw/s=9.988e+09
best lines: 52 hits: 0 tasks done: 0

### p1230_N30_c11_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=11 limit=2^27 report=30 target=30 ncrt_max=9
[842s] nodes1=25384581 raw=1.692e+12 crt=1.223e+10 masked=1.796e+07 full=1.796e+07 best=30 raw/s=2.009e+09
best lines: 4 hits: 4 tasks done: 5979

### p1230_N30_c11_d3
N=30 d=3 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=11 limit=2^27 report=30 target=30 ncrt_max=9
[100s] nodes1=8501503 raw=2.665e+11 crt=1.328e+09 masked=2.129e+05 full=2.129e+05 best=0 raw/s=2.665e+09
best lines: 0 hits: 0 tasks done: 3

### p1230_N30_c7_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=7 limit=2^27 report=30 target=30 ncrt_max=9
[839s] nodes1=25384581 raw=1.692e+12 crt=1.223e+10 masked=1.792e+07 full=1.792e+07 best=0 raw/s=2.016e+09
best lines: 0 hits: 0 tasks done: 5979

### p1230_N30_c7_d3
N=30 d=3 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=7 limit=2^27 report=30 target=30 ncrt_max=9
[880s] nodes1=49558225 raw=2.417e+12 crt=1.211e+10 masked=7.169e+06 full=7.169e+06 best=0 raw/s=2.747e+09
best lines: 0 hits: 0 tasks done: 5

### p1230_N30_c7_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=7 limit=2^27 report=30 target=30 ncrt_max=9
[880s] nodes1=124694999 raw=1.830e+12 crt=9.115e+09 masked=1.771e+06 full=1.771e+06 best=0 raw/s=2.079e+09
best lines: 0 hits: 0 tasks done: 143

### p1230pos_N30_c11_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=11 limit=2^27 report=30 target=30 ncrt_max=9
[580s] nodes1=17410661 raw=1.161e+12 crt=8.403e+09 masked=1.236e+07 full=1.236e+07 best=0 raw/s=2.001e+09
best lines: 0 hits: 0 tasks done: 4153

### p1230pos_N30_c11_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=11 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=54765274 raw=9.322e+11 crt=5.077e+09 masked=1.125e+06 full=1.125e+06 best=0 raw/s=2.027e+09
best lines: 0 hits: 0 tasks done: 60

### p1230pos_N30_c11_d5
N=30 d=5 mode=run Bsup=20000 rms=20000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=11 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=78104512 raw=6.791e+11 crt=3.572e+09 masked=8.372e+05 full=8.372e+05 best=0 raw/s=1.476e+09
best lines: 0 hits: 0 tasks done: 0

### p1230pos_N30_c17_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=17 limit=2^27 report=30 target=30 ncrt_max=9
[580s] nodes1=17396072 raw=1.160e+12 crt=8.385e+09 masked=1.226e+07 full=1.226e+07 best=0 raw/s=1.999e+09
best lines: 0 hits: 0 tasks done: 4232

### p1230pos_N30_c17_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=17 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=58757729 raw=9.852e+11 crt=5.314e+09 masked=1.149e+06 full=1.149e+06 best=0 raw/s=2.142e+09
best lines: 0 hits: 0 tasks done: 66

### p1230pos_N30_c17_d5
N=30 d=5 mode=run Bsup=20000 rms=20000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=17 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=98106112 raw=9.047e+11 crt=4.670e+09 masked=1.052e+06 full=1.052e+06 best=0 raw/s=1.967e+09
best lines: 1 hits: 1 tasks done: 0

### p1230pos_N30_c19_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=19 limit=2^27 report=30 target=30 ncrt_max=9
[580s] nodes1=14020668 raw=9.337e+11 crt=6.732e+09 masked=9.935e+06 full=9.935e+06 best=0 raw/s=1.610e+09
best lines: 0 hits: 0 tasks done: 3422

### p1230pos_N30_c19_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=19 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=65835682 raw=1.087e+12 crt=5.852e+09 masked=1.219e+06 full=1.219e+06 best=0 raw/s=2.364e+09
best lines: 0 hits: 0 tasks done: 74

### p1230pos_N30_c19_d5
N=30 d=5 mode=run Bsup=20000 rms=20000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=19 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=98215616 raw=9.061e+11 crt=4.677e+09 masked=1.074e+06 full=1.074e+06 best=0 raw/s=1.970e+09
best lines: 0 hits: 0 tasks done: 0

### p1230pos_N30_c21_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=21 limit=2^27 report=30 target=30 ncrt_max=9
[580s] nodes1=17418356 raw=1.161e+12 crt=8.409e+09 masked=1.237e+07 full=1.237e+07 best=0 raw/s=2.001e+09
best lines: 0 hits: 0 tasks done: 4235

### p1230pos_N30_c21_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=21 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=66062562 raw=1.091e+12 crt=5.874e+09 masked=1.222e+06 full=1.222e+06 best=0 raw/s=2.372e+09
best lines: 0 hits: 0 tasks done: 74

### p1230pos_N30_c21_d5
N=30 d=5 mode=run Bsup=20000 rms=20000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=21 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=96292864 raw=8.818e+11 crt=4.550e+09 masked=1.045e+06 full=1.045e+06 best=0 raw/s=1.917e+09
best lines: 0 hits: 0 tasks done: 0

### p1230pos_N30_c23_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=23 limit=2^27 report=30 target=30 ncrt_max=9
[580s] nodes1=17430959 raw=1.161e+12 crt=8.413e+09 masked=1.233e+07 full=1.233e+07 best=0 raw/s=2.002e+09
best lines: 0 hits: 0 tasks done: 4235

### p1230pos_N30_c23_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=23 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=66029218 raw=1.091e+12 crt=5.871e+09 masked=1.230e+06 full=1.230e+06 best=0 raw/s=2.371e+09
best lines: 0 hits: 0 tasks done: 74

### p1230pos_N30_c23_d5
N=30 d=5 mode=run Bsup=20000 rms=20000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=23 limit=2^27 report=30 target=30 ncrt_max=9
best lines: 0 hits: 0 tasks done: 0

### p1230pos_N30_c29_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=29 limit=2^27 report=30 target=30 ncrt_max=9
[580s] nodes1=17533973 raw=1.169e+12 crt=8.453e+09 masked=1.241e+07 full=1.241e+07 best=0 raw/s=2.016e+09
best lines: 0 hits: 0 tasks done: 4261

### p1230pos_N30_c29_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=29 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=66158050 raw=1.093e+12 crt=5.884e+09 masked=1.248e+06 full=1.248e+06 best=0 raw/s=2.375e+09
best lines: 0 hits: 0 tasks done: 74

### p1230pos_N30_c33_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=33 limit=2^27 report=30 target=30 ncrt_max=9
[580s] nodes1=17308672 raw=1.155e+12 crt=8.338e+09 masked=1.223e+07 full=1.223e+07 best=0 raw/s=1.990e+09
best lines: 0 hits: 0 tasks done: 4129

### p1230pos_N30_c33_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=33 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=63607522 raw=1.051e+12 crt=5.632e+09 masked=1.193e+06 full=1.193e+06 best=0 raw/s=2.284e+09
best lines: 0 hits: 0 tasks done: 67

### p1230pos_N30_c7_d2
N=30 d=2 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=7 limit=2^27 report=30 target=30 ncrt_max=9
[580s] nodes1=17480593 raw=1.164e+12 crt=8.441e+09 masked=1.238e+07 full=1.238e+07 best=0 raw/s=2.007e+09
best lines: 0 hits: 0 tasks done: 4256

### p1230pos_N30_c7_d4
N=30 d=4 mode=run Bsup=30000 rms=30000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=7 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=65110434 raw=1.076e+12 crt=5.782e+09 masked=1.213e+06 full=1.213e+06 best=0 raw/s=2.338e+09
best lines: 0 hits: 0 tasks done: 74

### p1230pos_N30_c7_d5
N=30 d=5 mode=run Bsup=20000 rms=20000 w=uniform P1=61 strictP=61 budget=0 mindeg=0 scale=40 shift=7 limit=2^27 report=30 target=30 ncrt_max=9
[460s] nodes1=96838720 raw=8.887e+11 crt=4.592e+09 masked=1.076e+06 full=1.076e+06 best=0 raw/s=1.932e+09
best lines: 0 hits: 0 tasks done: 0

### rec_d3_N47_s1e5
N=47 d=3 mode=run Bsup=100000 rms=100000 w=uniform P1=61 strictP=61 budget=0 mindeg=1 scale=1 shift=0 limit=2^28 report=46 target=47 ncrt_max=9
[313s] nodes1=48818148 raw=2.419e+12 crt=2.980e+09 masked=2.844e+04 full=2.844e+04 best=0 raw/s=7.718e+09
best lines: 0 hits: 0 tasks done: 97695

### rec_d3_N47_s3e5
N=47 d=3 mode=run Bsup=300000 rms=300000 w=uniform P1=61 strictP=61 budget=0 mindeg=1 scale=1 shift=0 limit=2^28 report=46 target=47 ncrt_max=9
[2300s] nodes1=212255223 raw=3.138e+13 crt=2.907e+10 masked=4.381e+05 full=4.381e+05 best=0 raw/s=1.364e+10
best lines: 0 hits: 0 tasks done: 49


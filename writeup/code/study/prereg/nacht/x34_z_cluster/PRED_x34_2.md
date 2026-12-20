# PRED_x34_2 (registered before the data below exist or are opened), agent X34, 2026-12-18

Object: r(x) = (true - HL)[sum_h Q_W(h)^2]/W1 = c_raw - K_first(W) - (true cross term)/W1, the part of c that is
left after the linear part has been taken out exactly (definitions in PRED_x34_1.md; W = 210 for x < 1e6,
W = 2310 above; on development data r(210) = r(2310) within 0.01).

Development data (seen): the nine x29 calibration x (2^20..2^24) and the seven x29 large x (1.3e8..4.6e8), totals
and four bands; r_tot = -0.53 .. -0.74 at 2^20..2^24 and -0.81 .. -0.95 at 1.3e8..4.6e8; shape r(theta) close to
-a(x)(1 - theta) with a = 0.90 and 1.37. Three two-parameter fits to these 16 points are equally good (rms 0.061,
0.064, 0.067) and differ below 2^20:
  M_lin : r = 0.409 - 0.068 ln x            (log drift without end)
  M_inv : r = -1.867 + 18.844 / ln x        (a 1/ln x correction to a finite limit; c_inf = K_first + A = 1.7)
  M_inv2: r = -1.302 + 154.512 / ln^2 x     (c_inf = 2.3)
Also seen: the coarse c_eff quotes in THEORY_x32.md (4.1 at 2^10, 3.5 at 2^16, 3.1 at 2^22, 2.6 at 3e8), which made
me expect r near -0.1 .. -0.2 at 2^16, i.e. not M_lin. I have no derivation of any of the three forms.

Fresh data: (a) x = 32768, 46340, 65536, 92682, 185364, 370728 through energy5, lin29, tr and hl29 in exact mode
(samples = 0), and x = 131072, 262144 from the unopened x29 files cal/e*, cal/l*, cal/hlex* plus own tr;
(b) x = 24000000, 34000000, 48000000 through energy5, lin29 and hl29 with 2048 samples. Script q2.sh, verdict2.py.

P2a (primary). Over the eight small x: |mean (r_obs - M_inv)| <= 0.07 and M_inv has the smallest sum of squared
  residuals of the three models. PASS only if both hold.
P2b. Mean r_obs over the three intermediate x in [-0.90, -0.66] (all three models give -0.77 .. -0.79 there).
P2c (shape). Small x pooled: a_b = -(mean r_b)/w_b with w = 0.9389, 0.7995, 0.6159, 0.3333 (the W1-weighted band
  means of 1 - theta) lies within 0.25 of a_tot = -(mean r_tot)/(2/3) in each of the four bands.
Overall PASS only if all three pass. No reruns; a run that fails technically is reported as missing.
Known weak points, stated in advance: below about 1e5 the closed form for HL[sum L_W^2] has finite-size errors
(0.5 percent at x = 4096 for W = 30), and W = 210 is no longer far below the window lengths at x = 32768.

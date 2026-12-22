# Locked pilot after successful qualification | D0_v0.1

The crossings from the exact expressions and spectral solver are 1 in
uniform stocks and about 0.713662 and 0.865968 in unequal stocks.
Use only the seven common densities, two fixed profiles, two descendant
rules, three equal regional volumes and 500 starts per cell in pilot.json.
The interval between the two unequal crossings includes a=0.80, the
prespecified example for interpretation. The common grid brackets all
crossings and includes the uniform critical point. No interpolation, extra
replications or new endpoints. All initial stocks are exact integers.

1. Independent pseudorandom streams per history, including across arms.
   Start job numbering at 1, rep at 0. mt19937_64 seed = 730000000 +
   10000*job + rep. The six external originals have the same law, count
   and region in every history. These pilot intervals use independent arms.
2. Analytic takeoff is survival in the frozen initial environment. Measure
   early growth in the closed process by stopping observation at the first
   time live count is at least B=ceil(6*N^(1/4)) or extinction, whichever
   comes first. The barrier diverges but remains sublinear. Record its
   indicator and hits at passage. Continue the SAME history to extinction.
   No conditioning or filtering for the main outcomes. Compare the
   early rate with analytic takeoff descriptively. Finite barriers may
   be reached by doomed paths, and stock loss may prevent passage.
3. Report H/N over all starts, its mean, sample SD, MCSE and pointwise
   t interval (approximate), plus empirical median and 90th percentile.
   For H/N >= {0.02,0.05,0.10} and early growth, report counts, frequencies
   and pointwise Wilson 95% intervals. Use integer tests 100H >= pN.
   Give independent Newcombe score intervals for MD minus MM. These are
   Monte Carlo summaries, with no simultaneous or threshold inference.
4. No caps. Engine or accounting errors stop the study and invalidate
   the partial run. Verify detailed ledger before publishing. Save parent
   events for all strikes. No ancestry analysis or time-window scoring.
5. Scaling uses N=4aV and T_j=a w_j V. The threshold compares fixed a
   as V grows. The pilot does not vary physical, orbital or fitted inputs.

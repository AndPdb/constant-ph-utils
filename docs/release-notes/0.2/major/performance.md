<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Performance improvements

## λ histograms are drawn about seven times faster

Each panel of the λ-histogram figures (λ is the coordinate of λ-dynamics,
which moves between 0, the protonated state, and 1, the deprotonated state)
was drawn as 500 separate bars; it is now one filled outline, which looks the
same. On the bundled reference system (85 coordinates), a λ-histogram figure
takes about 2.6 s (seconds) instead of 18 s, and a complete run over its three
replicas about 28 s instead of 76 s, with the peak memory down from 1.4 to
0.6 GB (gigabytes).

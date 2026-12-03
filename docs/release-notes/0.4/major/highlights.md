<!-- Note to developers: one bullet per major change, details on the other pages.
     See ../../README.md#writing-release-notes. -->

# Highlights

constant-ph-utils 0.4.0 has not been released yet. Here are its highlights,
with more detail on the pages linked from the
[release notes](../../README.md):

- **Discard the start of each replica.** `--begin T` drops the first T ns of
  every replica, where running fractions may still drift from the starting
  state; every figure, table and statistic uses the rest.
- **95 % intervals stay within [0, 1].** The intervals are clipped to the
  range of a fraction, with a column that says where clipping changed them.

# Barrier estimation: the reference histidine, line by line

[Barrier estimation](barrier-estimation.md#histidines) explains what the
reference site is and why a histidine needs one. This page follows one real
case from start to finish: **His559 in replica MD1** of the bundled run
(`tests/reference_data/GTR1I_IF_cph6`, pH 6, 300 K, barrier 7.5 kJ/mol, the
first 5 nanoseconds dropped). It covers:

- what the tool measures for His559;
- what the reference histidine is;
- how the code computes it, line by line, with the actual numbers at every
  step;
- where the time goes, and how the code computes the same sum quickly.

All code is from `src/constant_ph_utils/barrier.py`. All numbers were printed
by running that code on His559. The figures and the numbers are made by
[barrier_histidine_figures.py](figures/barrier_histidine_figures.py). The
sources are in the [references](README.md#references).

## Symbols and abbreviations

| Symbol or abbreviation | Meaning |
|---|---|
| His559, MD1 | Histidine 559 of the bundled protein, and the first of its three replicas |
| λ<sub>1</sub>, λ<sub>2</sub>, λ<sub>3</sub> (λ₁, λ₂, λ₃) | The three λ coordinates of a histidine, one per state; GROMACS keeps their sum at 1 |
| state *k*, λ_k | State 1 is doubly protonated, states 2 and 3 are the two neutral tautomers; λ_k is the coordinate of state *k* |
| pKa | The pH at which a site is half protonated; the reference pKa of a state is that of the residue alone in water |
| population | The share of one state among the frames that are in a state |
| unassigned | A frame in no state: no λ above 0.8 |
| V_dw, V_pH,k | The double-well potential and the pH term of coordinate *k* (reference 25) |
| t_k | The tilt of coordinate *k*: an energy t_k · λ that rises in a straight line with λ |
| E_k | The energy of coordinate *k*: V_dw + V_pH,k + t_k · λ |
| R, T, kT | The molar gas constant, the temperature (300 K, kelvin) and their product, 2.494 kJ/mol |
| position, i, j, l | The number of a grid point, 0 to 3200; i, j and l are the positions of λ₁, λ₂ and λ₃ |
| a, b, c | The weight curves of λ₁, λ₂ and λ₃ on the grid |
| P, P[m] | The list returned by the first convolution; P[m] is the weight of λ₁ and λ₂ having positions that add up to m |
| x[n] | Entry number n of the list x |
| K, floor, allowance | A replica may show an unassigned share of max(floor, K × its reference share), its allowance; the floor is 0.05 ([Barrier estimation](barrier-estimation.md)) |

---

## 1. What the tool measures for His559 in MD1

His559 is a histidine. GROMACS describes it with three λ coordinates, one per
state:

| coordinate | state it stands for | its reference pKa |
|---|---|---|
| λ₁ | state 1: doubly protonated (charged) | 6.00 |
| λ₂ | state 2: first neutral tautomer | 6.53 |
| λ₃ | state 3: second neutral tautomer | 6.92 |

GROMACS keeps λ₁ + λ₂ + λ₃ = 1 at every step. In the files of His559, the sum
lies between 0.9999 and 1.0001 in every frame of all three replicas. That spread
is only the rounding of the λ files GROMACS writes, which have four decimals.

Here are the first three frames of MD1 after the first 5 nanoseconds are dropped:

| frame | λ₁ | λ₂ | λ₃ | state |
|---|---|---|---|---|
| 1 | −0.0239 | 0.0223 | 1.0016 | 3 |
| 2 | 0.0048 | 0.0179 | 0.9774 | 3 |
| 3 | −0.0463 | −0.0062 | 1.0525 | 3 |

A frame is in **state k** when λ_k > 0.8. Since the three add up to 1, at most
one of them can be above 0.8. A frame where none is above 0.8 is
**unassigned**: the histidine is between states. Counting the 5594 frames of
MD1:

| | frames |
|---|---|
| state 1 | 970 |
| state 2 | 1982 |
| state 3 | 2185 |
| unassigned | 457, that is 457 / 5594 = **8.17 %** |

The **populations** are the shares of the three states among the 5137 assigned
frames: 970/5137 = **0.1888**, 1982/5137 = **0.3858** and
2185/5137 = **0.4253**.

So His559 spends 8.17 % of its time between states. Is that too much? To answer,
the tool needs a yardstick: how much time between states a histidine with
exactly these populations would spend if nothing but water were around it. That
yardstick is the **reference histidine**, and computing it is the subject of
this page.

---

## 2. What the reference histidine is

The reference histidine is a histidine alone in water, at the reference barrier
of 7.5 kJ/mol. Nobody simulates it. Its behaviour is calculated exactly from its
energy.

Each coordinate λ_k has its own energy, the sum of three terms:

  E_k(λ) = V_dw(λ) + V_pH,k(λ) + t_k · λ

1. **V_dw, the double well.** This is the GROMACS potential (reference 25) that keeps λ near 0
   or near 1. It is the same for all three coordinates. At a barrier of 7.5 it
   is −3.74 kJ/mol at λ = 0 and at λ = 1, and +3.75 kJ/mol at λ = 0.5.
2. **V_pH,k, the pH term.** This is the GROMACS term (reference 25) that makes state k more or
   less favourable depending on how its reference pKa compares with the pH. It
   is about 0 near λ = 0 and rises to R·T·ln(10)·(pKa_k − pH) near λ = 1. At
   pH 6 and 300 K that is:
   - λ₁: 0 kJ/mol (pKa 6.00 equals the pH);
   - λ₂: 3.04 kJ/mol (pKa 6.53);
   - λ₃: 5.28 kJ/mol (pKa 6.92).
3. **t_k · λ, the tilt.** This is a straight line added by the tool, not by
   GROMACS. It stands in for everything the protein does to the site's
   preferences. The tilts are chosen so that the reference histidine has
   exactly His559's populations (0.1888, 0.3858, 0.4253). Section 4.5 shows how
   they are found. For His559 in MD1 they come out as t₁ = 0, t₂ = −4.79 and
   t₃ = −7.25 kJ/mol. A negative tilt lowers the energy at λ_k = 1, so it makes
   state k more likely.

Only differences between the tilts matter. Adding the same amount c to all
three tilts adds c·(λ₁ + λ₂ + λ₃) = c to every combination, and a constant
added everywhere changes no probability. So t₁ is fixed at 0, and only t₂ and t₃
are fitted.

![The three energies](figures/barrier-histidine-energies.png)

*Figure 1. The three energies E₁, E₂ and E₃ of the reference histidine matched
to His559 in MD1. E₁ is the double well alone, because state 1 has no pH term
(pKa = pH) and no tilt. In E₂ and E₃ the pH term raises the middle and the right
well, and the negative tilt lowers the right well again, below the left one.*

The probability of a value of λ comes from its energy through the Boltzmann
factor:

  weight = exp(−E / kT),  with kT = R·T = 0.0083145 × 300 = 2.494 kJ/mol.

A point of the histidine is a combination (λ₁, λ₂, λ₃) with λ₁ + λ₂ + λ₃ = 1.
Its energy is E₁(λ₁) + E₂(λ₂) + E₃(λ₃), so its weight is a **product of three
separate weights**:

  weight(λ₁, λ₂, λ₃) = exp(−E₁(λ₁)/kT) · exp(−E₂(λ₂)/kT) · exp(−E₃(λ₃)/kT).

![The three weights](figures/barrier-histidine-weights.png)

*Figure 2. The three separate weights, exp(−E_k/kT), each scaled so that its
largest value is 1. They are high in the two wells and low in between.*

The allowed combinations form a triangle: λ₁ and λ₂ can be anything, and
λ₃ = 1 − λ₁ − λ₂ is then fixed.

![The triangle](figures/barrier-histidine-triangle.png)

*Figure 3. The triangle of allowed combinations, with λ₁ across and λ₂ up (λ₃
is 1 − λ₁ − λ₂). The shading is the weight of the reference histidine: dark in
the three corners, which are the three states, and pale along the edges, which
are the paths between them. The orange dots are 600 real frames of His559 in
MD1. They sit on the same triangle, mostly in the corners.*

What the tool needs from the reference histidine:

- the probability of each state: the weight in its corner (λ_k > 0.8), divided
  by the weight of the whole triangle;
- the share between states: 1 minus the sum of the three probabilities.

The rest of this page is about how the code adds up weight over the triangle.

---

## 3. The overall flow

For His559 in MD1, the tool calls

```python
ref = ReferenceSite((6.0, 6.53, 6.92), 6.0, 300.0)   # the reference histidine at pH 6, 300 K
ref.unassigned_share([0.1888, 0.3858, 0.4253])         # → 0.0199
```

and gets **0.0199**: the reference histidine spends 1.99 % of its time between
states. Inside, this happens:

1. `__init__` prepares everything that does not depend on the tilts (section
   4.1).
2. `unassigned_share` asks `fit_tilts` for the tilts that give these
   populations (sections 4.5 and 4.6).
3. `fit_tilts` tries tilts, computes the probabilities with `probabilities`,
   compares them with the targets, adjusts, and repeats (4.5).
4. `probabilities` turns tilts into weights with `_factors` (4.2) and adds them
   up over the triangle with `_at_sum_one` (4.3 and 4.4).
5. With the final tilts, `unassigned_share` returns 1 minus the sum of the
   probabilities (4.6).

---

## 4. The code, line by line

### 4.1 Setting up: `__init__`

```python
self.n_coordinates = len(self.reference_pka)                 # 3
self.n_states = 2 if self.n_coordinates == 1 else self.n_coordinates   # 3
self.kT = MOLAR_GAS_CONSTANT * self.temperature              # 0.0083145 × 300 = 2.494 kJ/mol
```

- `n_coordinates` is 3, one per λ.
- `n_states` is 3, one clean state per λ. An Asp or Glu would have 1 coordinate
  and 2 states (protonated, deprotonated).
- `kT` is 2.494 kJ/mol, the energy scale that turns energies into
  probabilities.

```python
last = _grid_index(_GRID_STOP, grid_spacing, "1.3")          # 3200
self.lambdas = _GRID_START + grid_spacing * np.arange(last + 1)
```

The grid of λ values: from −0.3 to 1.3 in steps of 0.0005, which gives 3201
points. Point number i is at λ = −0.3 + 0.0005·i. A few positions to keep in
mind:

| λ | −0.3 | 0 | 0.5 | 0.8 | 1 | 1.3 |
|---|---|---|---|---|---|---|
| position i | 0 | 600 | 1600 | 2200 | 2600 | 3200 |

The grid goes below 0 and above 1 because real λ values do too: the first
frames above show λ from −0.05 to 1.05. Beyond about −0.1 and 1.1 the walls of
the double well make the weight negligible, so −0.3 and 1.3 are safe edges.

```python
self.energies = np.array([double_well(self.lambdas, barrier)
                          + ph_term(self.lambdas, barrier, pka, ph, temperature)
                          for pka in self.reference_pka])
```

This builds a table of 3 rows × 3201 columns. Row k is V_dw + V_pH,k at every
grid point: the energy of λ_k without the tilt. The tilt is added later,
because it changes during the fit and this part doesn't. Some values (kJ/mol):

| λ | row 1 (pKa 6.00) | row 2 (pKa 6.53) | row 3 (pKa 6.92) |
|---|---|---|---|
| 0 | −3.7405 | −3.7320 | −3.7257 |
| 0.5 | 3.7500 | 6.7940 | 9.0340 |
| 0.8 | 2.2744 | 5.3184 | 7.5584 |
| 1 | −3.7405 | −0.6965 | 1.5434 |

`double_well` and `ph_term` are in `potentials.py`. They reproduce GROMACS's own
formulas (reference 25), including its single-precision arithmetic.

```python
self._weights = np.ones_like(self.lambdas)
self._weights[[0, -1]] = 0.5
```

These are the **integration weights** of the trapezoid rule (reference 26). To add up a
smooth curve sampled on a grid, take every value once, except the two end
values, which count half. So `_weights` is 1 everywhere, and 0.5 at λ = −0.3 and
λ = 1.3. (The rule also multiplies by the step, 0.0005. The code leaves that
out, because every probability is a ratio of two such sums and the step
cancels.)

```python
high = _grid_index(deprotonated_above, grid_spacing, "deprotonated_above")   # 2200, λ = 0.8
self._above = np.where(np.arange(last + 1) > high, self._weights, 0.0)
self._above[high] = 0.5
```

`_above` is a copy of `_weights` with everything at λ ≤ 0.8 set to 0. Multiplying
a weight curve by `_above` keeps only the part where that λ is above 0.8, which
is where its state is on. The point at exactly 0.8 counts half, because the
cutoff falls on it: half of it belongs to each side.

(`_below`, built just before, does the same for λ < 0.2. It is used for Asp,
Glu, Lys and Arg, not for histidines.)

```python
self._index_of_one = _grid_index(1.0 - (self.n_coordinates - 1) * _GRID_START,
                                 grid_spacing, "Σλ = 1")      # 3800
```

This line computes one number, 3800. To see what it means, take it in four
small steps.

**Step 1. The code works with position numbers, not with λ values.**

Every curve in this class (an energy, a weight) is a list of 3201 numbers,
one for each point of the grid. Python numbers the entries of a list 0, 1, 2,
…, 3200. Call that number the *position*. The grid starts at λ = −0.3 and
each step adds 0.0005, so

- position 0 is λ = −0.3,
- position 1 is λ = −0.3 + 0.0005 = −0.2995,
- position 2 is λ = −0.3 + 2 × 0.0005 = −0.2990,
- and in general, position p is λ = −0.3 + 0.0005 × p.

That is where "−0.3 + 0.0005" comes from: start at −0.3, then take p steps of
0.0005. Going the other way, the position of a λ value is
p = (λ + 0.3) / 0.0005. For example λ = 1 is at (1 + 0.3) / 0.0005 = 2600, as
in the table above. The helper `_grid_index` does exactly this conversion
(`(value - _GRID_START) / spacing`).

**Step 2. One point of the histidine needs three position numbers.**

A histidine has three coordinates, and each one can be at a different place on
its grid. So a point is described by three position numbers, one per
coordinate. Call them:

- **i**, the position of λ₁,
- **j**, the position of λ₂,
- **l**, the position of λ₃.

They are just names for three integers between 0 and 3200. Frame 1 of MD1
(section 1), rounded to the nearest grid point, is:

| | λ | position = (λ + 0.3) / 0.0005 |
|---|---|---|
| λ₁ | −0.0240 | i = 552 |
| λ₂ | 0.0225 | j = 645 |
| λ₃ | 1.0015 | l = 2603 |

**Step 3. Adding the three λ values.**

Write each λ with Step 1's rule and add them:

  λ₁ + λ₂ + λ₃ = (−0.3 + 0.0005 × i) + (−0.3 + 0.0005 × j) + (−0.3 + 0.0005 × l)

The three −0.3 add up to −0.9. The three 0.0005 × (something) add up to
0.0005 × (i + j + l). So

  λ₁ + λ₂ + λ₃ = −0.9 + 0.0005 × (i + j + l).

Check it on frame 1: i + j + l = 552 + 645 + 2603 = 3800, and
−0.9 + 0.0005 × 3800 = −0.9 + 1.9 = 1.0. Directly: −0.0240 + 0.0225 + 1.0015 =
1.0000. Same answer.

**Step 4. When is the sum exactly 1?**

Set the formula of Step 3 equal to 1:

  −0.9 + 0.0005 × (i + j + l) = 1
  0.0005 × (i + j + l) = 1.9
  i + j + l = 1.9 / 0.0005 = **3800**.

So "λ₁ + λ₂ + λ₃ = 1" and "i + j + l = 3800" are the same statement, one in λ
values and one in position numbers. Because the code only has position
numbers, it uses the second form. A few more points to make it concrete:

| λ₁, λ₂, λ₃ | sum of λ | i, j, l | i + j + l | on the triangle? |
|---|---|---|---|---|
| 1, 0, 0 (state 1) | 1 | 2600, 600, 600 | 3800 | yes |
| 0, 1, 0 (state 2) | 1 | 600, 2600, 600 | 3800 | yes |
| 0.2, 0, 0.8 | 1 | 1000, 600, 2200 | 3800 | yes |
| 0.5, 0.5, 0.5 | 1.5 | 1600, 1600, 1600 | 4800 | no |
| 0, 0, 0 | 0 | 600, 600, 600 | 1800 | no |

The triangle is every combination of three positions that add up to 3800, and
nothing else.

**How the code arrives at 3800.** It writes the same arithmetic in a different
order. Of the three −0.3, it keeps one inside `_grid_index` (which always
subtracts one −0.3) and moves the other two to the λ side:
1 − 2 × (−0.3) = 1.6. Then `_grid_index(1.6)` = (1.6 + 0.3) / 0.0005 = 3800.
The `2` is `n_coordinates − 1` = 3 − 1, so the same line gives the right number
for a site with any number of coordinates.

Section 4.4 uses this: `np.convolve` collects, in its entry number n, all the
combinations whose positions add up to n. Entry 3800 is therefore the
triangle.

### 4.2 From tilts to weights: `_factors`

```python
def _factors(self, tilts: np.ndarray):
    energies = self.energies + tilts[:, None] * self.lambdas
    return np.exp(-(energies - energies.min(axis=1, keepdims=True)) / self.kT)
```

Line by line, with the final tilts of His559 (0, −4.788, −7.248):

1. `self.energies + tilts[:, None] * self.lambdas` adds t_k·λ to row k. This
   gives the full energy E_k at every grid point (Figure 1). For example, at
   λ = 1, row 2 becomes −0.6965 − 4.788 = −5.4846.
2. `energies.min(axis=1, keepdims=True)` is the lowest energy of each row:
   −3.7503, −5.5105 and −5.7421. It is subtracted before taking the
   exponential so that the largest weight of each row is exactly 1. This only
   multiplies each row by a constant, which cancels in every probability,
   because the same row appears in both the numerator and the denominator. It
   keeps the numbers in a safe range for the computer.
3. `np.exp(-(...) / self.kT)` is the Boltzmann factor.

The result is a table of 3 rows × 3201 weights: Figure 2. Some values:

| λ | weight of λ₁ | weight of λ₂ | weight of λ₃ |
|---|---|---|---|
| 0 | 0.9961 | 0.4902 | 0.4456 |
| 0.5 | 0.0494 | 0.0188 | 0.0114 |
| 0.8 | 0.0893 | 0.0605 | 0.0494 |
| 1 | 0.9961 | 0.9897 | 0.9851 |

### 4.3 From weights to probabilities: `probabilities`

For a histidine, the method runs this branch:

```python
factors = self._factors(tilts)                                   # (a)
weighted = factors * self._weights                               # (b)
total = self._at_sum_one(list(weighted))                         # (c)
p = np.array([self._at_sum_one([factors[k] * self._above]        # (d)
                               + [weighted[j] for j in range(self.n_coordinates) if j != k])
              for k in range(self.n_coordinates)]) / total
return p, float(1.0 - p.sum())                                   # (e)
```

- **(a)** The three weight curves, as in 4.2.
- **(b)** Each curve times the integration weights, so the two grid ends count
  half. This is what gets added up.
- **(c)** `total` is the weight of the **whole triangle**: every (λ₁, λ₂, λ₃)
  that adds up to 1, each contributing the product of its three weights. For
  His559 in MD1 it is **16799.2189**. How `_at_sum_one` does this is in 4.4.
- **(d)** The same sum, three times, once per state. For state k, its own curve
  is multiplied by `_above` instead of `_weights`, so only points with
  λ_k > 0.8 are counted: the corner of state k in Figure 3. The other two
  curves enter unchanged. For His559 in MD1:

  | state k | weight in its corner | divided by the total |
  |---|---|---|
  | 1 | 3108.97 | 0.1851 |
  | 2 | 6352.55 | 0.3781 |
  | 3 | 7003.18 | 0.4169 |

  Dividing by `total` turns each corner's weight into a probability.
- **(e)** The three probabilities add up to 0.9801. The rest,
  1 − 0.9801 = **0.0199**, is the weight of the points in no corner: the
  reference histidine is between states 1.99 % of the time. Among the assigned
  points, the states have 0.1851/0.9801 = 0.1888, 0.3781/0.9801 = 0.3858 and
  0.4169/0.9801 = 0.4253, which are His559's populations. That is what the
  tilts were fitted for.

Each call to `probabilities` therefore calls `_at_sum_one` **four times**.

### 4.4 Adding up the triangle: the idea, with two full convolutions

The simplest way to write `_at_sum_one` is with two full convolutions. It
shows clearly what the sum is, and it was the first version of the code.
Section 6 shows the code as it is now, which gets the same number faster.

```python
def _at_sum_one(self, arrays) -> float:          # the first version

    out = arrays[0]
    for other in arrays[1:]:
        out = np.convolve(out, other)
    return float(out[self._index_of_one])
```

`arrays` holds the three curves of step (c) or (d): call them a (for λ₁), b (for
λ₂) and c (for λ₃), each 3201 numbers long. The function must return

  the sum, over every (i, j, l) with i + j + l = 3800, of a[i] · b[j] · c[l].

That is the weight of the triangle (the step factors 0.0005² are left out, as
explained in 4.1).

It does this with `np.convolve` (NumPy, reference 35). For two lists x and y, `np.convolve(x, y)`
returns a new list whose entry number n is

  x[0]·y[n] + x[1]·y[n−1] + … + x[n]·y[0],

the sum of x[i]·y[j] over all pairs with i + j = n. It computes that **for
every n** that can occur.

- **First pass:** `out = np.convolve(a, b)`. Entry n is the sum of a[i]·b[j]
  over i + j = n: the weight of λ₁ + λ₂ being at position n. Both inputs have
  3201 entries, so n runs from 0 to 6400, giving 6401 entries. That takes about
  3201 × 3201 ≈ 10 million multiplications.
- **Second pass:** `out = np.convolve(out, c)`. Entry n is the sum of
  out[m]·c[l] over m + l = n, which is the sum of a[i]·b[j]·c[l] over
  i + j + l = n: the weight of λ₁ + λ₂ + λ₃ being at position n. n runs from 0 to
  9600, giving 9601 entries, for about 6401 × 3201 ≈ 20 million multiplications.
- **Last line:** `out[self._index_of_one]` reads entry 3800, the sum equal to
  1, and returns it. The other 9600 entries are discarded.

![Every entry of the second pass](figures/barrier-histidine-second-pass.png)

*Figure 4. The 9601 entries of the second pass for His559 in MD1, at step (c):
one for each possible value of λ₁ + λ₂ + λ₃, from −0.9 to 3.9. Only the orange
point, a sum of 1, is used. Every other entry is a combination the constraint
forbids. The tallest peak, at 2, is two λ at 1 at the same time.*

### 4.5 Fitting the tilts: `fit_tilts`, `_target` and `_start`

```python
target = self._target(populations, clip)
```

`_target` checks the populations (three numbers, finite, not negative, not all
zero) and normalises them to sum to 1. It then keeps each one between 0.0001
and 0.9999, because a state that is never seen would need an infinitely large
tilt. For His559 in MD1 nothing is clipped: target = (0.1888, 0.3858, 0.4253).

```python
goal = np.log(target[1:] / target[0])
```

The fit doesn't compare the populations directly. It compares the ratios of
states 2 and 3 to state 1, on a log scale:

  goal = (ln(0.3858/0.1888), ln(0.4253/0.1888)) = (0.7146, 0.8121).

Two ratios fix the three populations, because the populations add up to 1. They
also match the two free tilts, t₂ and t₃.

```python
def residuals(free):
    p, _ = self.probabilities(np.concatenate([[0.0], free]))
    p = np.maximum(p, 1e-300)
    return np.log(p[1:] / p[0]) - goal
```

For trial tilts (0, t₂, t₃), compute the reference probabilities (section 4.3)
and return how far their log ratios are from the goal. The fit is done when
both numbers are 0. The `np.maximum(p, 1e-300)` only guards against taking the
log of 0.

```python
start = self._start(goal)
```

`_start` computes the probabilities with no tilt: (0.6845, 0.2104, 0.0873). A
tilt t_k on λ_k changes the energy of state k (λ_k ≈ 1) by about t_k, so it
multiplies that state's weight by about exp(−t_k/kT), and its log ratio to
state 1 shifts by −t_k/kT. Solving for the shift that reaches the goal gives the
first guess (−4.725, −7.162). The final answer is (−4.788, −7.248), so the guess
is already close.

```python
fit = least_squares(residuals, start, xtol=1e-14, ftol=1e-14, gtol=1e-14)
if np.max(np.abs(fit.fun)) > 1e-8:
    raise RuntimeError(...)
return np.concatenate([[0.0], fit.x])
```

SciPy's `least_squares` (reference 3) adjusts t₂ and t₃ until the residuals vanish. It calls
`residuals` repeatedly, both to evaluate the current guess and to see how the
residuals change when each tilt is nudged. If the residuals don't fall below
10⁻⁸, the code raises an error rather than return a poor fit. The result is
**(0, −4.788, −7.248)**.

For His559 in MD1, the whole fit calls `probabilities` **10 times** (once in
`_start`, nine times inside `least_squares`), so `_at_sum_one` runs
**40 times**.

### 4.6 The answer: `unassigned_share`

```python
return self.probabilities(self.fit_tilts(populations, clip))[1]
```

This fits the tilts (4.5), computes the probabilities with them once more (4.3,
four more sums) and returns the second output, 1 minus the sum of the
probabilities: **0.0199**.

So for His559 in MD1, the comparison is 8.17 % between states in the
simulation against 1.99 % for the reference histidine.

---

## 5. Where the time goes

One `unassigned_share` call for His559 makes 44 calls to `_at_sum_one` (40 in
the fit and 4 at the end). With two full convolutions, each call does about 30
million multiplications and takes about 5 ms (milliseconds). In total that is
0.16–0.18 s per call, nearly all of it in `_at_sum_one`.

The tool repeats this for every histidine, every replica and every barrier it
tries, because reweighting changes the populations at each barrier. The bundled
run has 4 histidines (His160, His313, His559 and His564), 3 replicas and 46
barriers (7.5 to 30 kJ/mol in steps of 0.5), which makes **552** calls and
about 100 s. With two full convolutions, the whole check of the bundled run
(`cph-barrier check`: every site, replica and barrier) took about 110 s.

Most of that work is the second pass of 4.4. It computes 9601 entries, 20
million multiplications, and only entry 3800 is used.

---

## 6. The code as it is: compute only entry 3800

The idea is to keep the first pass and replace the second pass with a short
sum. Here it is in five steps, with the numbers of His559 in MD1 at step (c).
In what follows, x[n] means "entry number n of the list x", and · is a plain
multiplication.

**Step 1. What the first pass gives.**

The first pass, `np.convolve(a, b)`, returns a list of 6401 numbers. Call it P
(the code below calls it `pairs`). As 4.4 explained, P[m] is the total weight of
all the ways λ₁ and λ₂ can sit so that their positions add up to m. With the
rule of 4.1, positions adding up to m means

  λ₁ + λ₂ = −0.6 + 0.0005 × m

(two coordinates, so two −0.3). For example, P[1200] = 52.65 is the weight of
all the ways to have λ₁ + λ₂ = 0: (0, 0), (0.1, −0.1), (−0.05, 0.05), and so on.
Note that P knows nothing about λ₃ yet.

**Step 2. Once λ₁ + λ₂ is known, λ₃ has no choice.**

The constraint says λ₃ = 1 − (λ₁ + λ₂). In positions, i + j + l = 3800 says the
same: if i + j = m, then l = 3800 − m. Some examples:

| m | λ₁ + λ₂ | λ₃ must be | its position l = 3800 − m |
|---|---|---|---|
| 1200 | 0 | 1 | 2600 |
| 1800 | 0.3 | 0.7 | 2000 |
| 3200 | 1 | 0 | 600 |

**Step 3. The weight of the triangle, written out.**

For each value m, the weight of "λ₁ + λ₂ at m, and λ₃ completing the sum to 1" is
P[m] (the pair) times c[3800 − m] (the one λ₃ that fits). The triangle is all
these cases together, so its weight is their sum:

  P[600] · c[3200] + P[601] · c[3199] + P[602] · c[3198] + … + P[3800] · c[0].

As m goes up by 1, the position of λ₃ goes down by 1. That is all the
formula "P[m] · c[3800 − m], added up over m" meant.

**Step 4. Why m runs from 600 to 3800.**

c has entries only at positions 0 to 3200, so 3800 − m must lie between 0 and
3200:

- the smallest m is 3800 − 3200 = 600: λ₃ at position 3200 (λ₃ = 1.3), so
  λ₁ + λ₂ = −0.3;
- the largest m is 3800 − 0 = 3800: λ₃ at position 0 (λ₃ = −0.3), so
  λ₁ + λ₂ = 1.3.

That makes 3800 − 600 + 1 = 3201 terms. Some of them, for His559 MD1:

| m | λ₁ + λ₂ | λ₃ | P[m] | c[3800 − m] | P[m] · c[3800 − m] |
|---|---|---|---|---|---|
| 600 | −0.3 | 1.3 | 2.1 × 10⁻⁵⁷ | 3.9 × 10⁻¹⁷⁰ | 8 × 10⁻²²⁷ |
| 1200 | 0 | 1 | 52.65 | 0.9851 | 51.86 |
| 1800 | 0.3 | 0.7 | 8.606 | 0.02759 | 0.2375 |
| 2600 | 0.7 | 0.3 | 12.41 | 0.008630 | 0.1071 |
| 3200 | 1 | 0 | 167.3 | 0.4456 | 74.55 |
| 3800 | 1.3 | −0.3 | 15.75 | 3.1 × 10⁻¹⁷¹ | 5 × 10⁻¹⁷⁰ |

Reading the rows:

- **m = 1200:** λ₁ + λ₂ = 0 with λ₃ = 1. This is mostly state 3.
- **m = 3200:** λ₁ + λ₂ = 1 with λ₃ = 0. This is states 1 and 2.
- **m = 1800 and 2600:** λ₃ is in the middle, where the barrier is. Those terms are small.
- **The two ends:** a coordinate is pushed past the walls, so those terms are essentially zero.

Adding all 3201 terms gives **16799.218877707386**, the total of step (c) in 4.3.

**Step 5. Why this is "entry 3800 of the second pass".**

The second pass is `np.convolve(P, c)`. By the rule in 4.4, its entry 3800 is
P[0]·c[3800] + P[1]·c[3799] + … + P[3800]·c[0]. The terms with m below 600 need
c at a position above 3200, which doesn't exist, so they drop out. What is left
is exactly the sum of Step 3. So the second pass does compute this number,
but it also computes 9600 others (λ₁ + λ₂ + λ₃ = −0.9, −0.8995, …, 3.9), which
the last line throws away. The sum of Step 3 costs 3201 multiplications instead
of about 20 million.

**Why entry 3800 is all the unassigned share needs.**

The unassigned share (4.3, line (e)) is built from four numbers. Each of them
is a weight over the triangle, which means each is entry 3800 of some
convolution. Only the three input curves change from one to the next:

| number | input curves (λ₁, λ₂, λ₃) | value for His559 MD1 |
|---|---|---|
| total | a, b, c | 16799.22 |
| corner of state 1 (λ₁ > 0.8) | a cut at 0.8, b, c | 3108.97 |
| corner of state 2 (λ₂ > 0.8) | b cut at 0.8, a, c | 6352.55 |
| corner of state 3 (λ₃ > 0.8) | c cut at 0.8, a, b | 7003.18 |

"Cut at 0.8" means that the curve is multiplied by `_above`, so every point
with that λ ≤ 0.8 has weight 0. The triangle sum then only counts the points
in that state's corner.

Then:

1. Divide each corner by the total. This gives 0.1851, 0.3781 and 0.4169.
2. Add them up. This gives 0.9801.
3. The unassigned share is 1 − 0.9801 = **0.0199**.

None of these steps uses any entry other than 3800. The other 9600 entries
describe λ values that don't add up to 1. No histidine can be at such a point,
so they never belong in the answer. The short sum returns the same
four numbers as the two full convolutions, through the same code in `probabilities`, so the
unassigned share comes out the same.

`_at_sum_one` as it is in `barrier.py`:

```python
def _at_sum_one(self, arrays) -> float:
    pairs = arrays[0]
    for other in arrays[1:-1]:
        pairs = np.convolve(pairs, other)          # first pass, as in 4.4: λ₁ + λ₂
    last, k = arrays[-1], self._index_of_one       # c, and 3800
    m = np.arange(max(0, k - (last.size - 1)), min(k, pairs.size - 1) + 1)   # m = 600, …, 3800
    return float(pairs[m] @ last[k - m])           # P[600]·c[3200] + … + P[3800]·c[0]
```

Line by line:

1. `pairs = arrays[0]`, then the loop runs over `arrays[1:-1]`, which is only b.
   So `pairs` = `np.convolve(a, b)`, exactly the first pass of section 4.4.
2. `last` is c, and `k` is 3800.
3. `m` lists the positions of λ₁ + λ₂ that leave λ₃ on the grid:
   `k - (last.size - 1)` = 3800 − 3200 = 600, up to 3800. That is 3201
   positions. The upper end is also kept inside `pairs`:
   `min(k, pairs.size - 1)` = min(3800, 6400) = 3800.
4. `last[k - m]` is c at positions 3200, 3199, …, 0: for each m, the one λ₃ that
   makes the sum 1.
5. `pairs[m] @ last[k - m]` multiplies the two lists entry by entry and adds the
   3201 products. That is entry 3800 of the second pass, and nothing else.

Nothing else changes: `__init__`, `_factors`, `probabilities`, `fit_tilts` and
`unassigned_share` stay as they are.

### Same result

For His559 in MD1:

| | both passes | short sum |
|---|---|---|
| `total`, step (c) | 16799.218877707386 | 16799.218877707386 |
| `unassigned_share` | 0.01991299866283014 | 0.01991299866283014 |

The results are identical to the last digit, because the short sum does the same
multiplications for entry 3800. NumPy is free to add the products in a
different order, which could change the 16th digit in other cases. The tool
reports nothing anywhere near that precision.

### Time

| | two full convolutions | short sum |
|---|---|---|
| one `_at_sum_one` | about 5 ms | about 1 ms |
| one `unassigned_share` for His559 | 0.18 s | 0.04 s |
| the 552 histidine calls of the bundled run | about 100 s | about 20 s |
| the whole check of the bundled run | about 110 s | 34 s |

### A second shortcut: fits that cannot matter

The allowance of a replica is max(0.05, K × its reference share). So when
K × the reference share stays below 0.05 whatever the populations, the
allowance is 0.05 and the fit is not needed. `max_unassigned_share` finds,
once per reference site, the largest share it can reach over all
populations: for the histidines of the bundled run, at pH 6, it is 2.1 %.
`allowance_curves` skips every fit of a site when K × that share × 1.1 (a
safety margin) is below the floor, which holds for these histidines up to
K = 2.1. At K = 1.5 none of the 552 histidine fits is run, the whole check
takes 13 s, and its output files are the same, byte for byte.

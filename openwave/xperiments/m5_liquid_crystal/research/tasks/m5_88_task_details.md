# M5.88: Levels and moment of a charge: its paths with half turns, summed in real time

> Opened 2027-01-02 by the author of the column, for two rows of [`MODELS.md`](../../../../../MODELS.md), Orbital quantization and Magnetic moment, on the maintainers' reading of 2026-12-30 (change-log of the [roadmap](../m5_roadmap.md)): a sum over all histories is read as the model's own process where a plan declares it and is merged before any registered run. This sum runs in **real time**, because one of the two rows is dynamic. Roadmap row: [`m5_roadmap.md`](../m5_roadmap.md). Paper: the chain paper, from version 14.1 on, paragraph "The paths of a charge in real time" ([`_CITATIONS.md`](../../theory/_CITATIONS.md)). Written with AI assistants; the author answers for it.

**Status: planned on 2027-01-02. No registered run has been made.** The page and the files of § 4 take effect with their merge; then the maintainers name the integer of § 6.

**Scope**: a declared sum over the paths of one charge, on cells, in real time, in two given fields: Coulomb's field of a charge of the other sign at rest, and a uniform magnetic field. It asks which waves stand in the first, and what the sum sweeps and how it turns in the second. It licenses the words of § 7 on two rows. It licenses nothing on the mass of the charge, on the strength α, on where half a turn comes from ([M5.87](m5_87_task_details.md)), or on g − 2.

## 1. The question

| Row | Regime | Now | What it asks for, in `MODELS.md` |
| --- | --- | --- | --- |
| Orbital quantization (atomic structure) | static | 🚧 | "hydrogen-like discrete levels from standing waves" |
| Magnetic moment μ (g ≈ 2, magnetostatics) | dynamic | ❌ | "intrinsic magnetostatics: a stationary state sources a static dipole B from internal circulation, g ≈ 2; dipole Larmor response" |

Each part of these sentences beside what reads it (§ 5), as the [guide for authors](../../../../../dev_docs/SCORECARD_GUIDE.md) asks:

| Part | Read by |
| --- | --- |
| "discrete levels" | O: the lines that are left in the sum beside the charge at rest, from a start of random numbers, and that there is no other line of their kind |
| "hydrogen-like" | O: n from the binding of the three lowest levels with round waves, 1, 2, 3 in the series 1/n²; and seven levels with n = 1 to 3 against Dirac's equation for this charge |
| "from standing waves" | O: at each of the three levels the wave has one phase at all distances, and its sign changes n − 1 times on the way out |
| "a stationary state" | M: what is read is the same in the first and in the second half of the run |
| "sources a static dipole B" | M: the magnetic field of the mean current at three points, against that of a dipole |
| "from internal circulation" | M: the area that the paths sweep in a unit of time, for a charge that goes nowhere and starts without any current |
| "g ≈ 2" | M: once from this area, once from the rate of the turn in a field |
| "dipole Larmor response" | M: the spin turns in a field, backwards in the reversed field, at a rate that goes with the field |

J is not asked for by these rows. It reads on the same runs that two copies of the charge, turned against each other by 360°, are opposite.

## 2. What is summed

A path of a charge is a row of steps, each with the speed of light. In one unit of time $`h`$ it goes one cell along each of the three axes, in the order xyz and then zyx. A path has three factors and no other:

| | |
| --- | --- |
| **Light's phase** | $`\exp(-i\int V\,dt+iq\int\mathbf A\cdot d\mathbf x)`$ along the path |
| **Half a turn** | with each turn of its step the line makes half a turn: the part of the wave with $`\sigma_a=+1`$ goes along $`+a`$, the part with $`-1`$ along $`-a`$. That is for right-handed lines; for left-handed ones it is the other way round, as a mirror has it |
| **The clock** | $`-i\,m\,dt`$ for each passage from one hand to the other, which a path can make at any time |

The sum of all paths that end in a cell with one hand and one direction of the spin is the wave there, $`\psi(x,t)`$: four complex numbers for each cell. One step of it is

```math
\psi(t+h)=C\,S_3S_2S_1\,C\,\psi(t),\qquad C=e^{-i\tau_1mh/2},\qquad S_a=e^{-iVh/6}\,e^{-h\,\tau_3\sigma_aD_a}\,e^{-iVh/6},
```

where $`e^{-h\tau_3\sigma_aD_a}`$ moves each part by just one cell, with the phase of $`\mathbf A`$ on the way; τ acts on the two hands. Nothing is rounded to the nearest cell and nothing is solved: the program adds paths up, step by step. Units: ħ = c = m = 1, so lengths are in ħ/mc and times in ħ/mc².

**The two fields.** (O) $`V(r)=-Z\alpha\,\mathrm{erf}(\sqrt{3/2}\,r/R)/r`$, the field of a charge of the other sign, spread with the rms radius R. That a charge of this column has Coulomb's field outside its core was returned by [M5.85](m5_85_findings.md). Strength and radius are drawn by the integer. (M, J) a uniform field B along z.

**What is done with the sum.** (O) The start is a random number for each cell, hand and spin, without waves shorter than 2.5, near the middle. What is not held runs away and is taken out at the border of the box. After a while only waves that stand are left. The sum is read at 1,200 times as means over spherical shells of thickness 1, apart for the three ways in which a wave of half a turn can go round the middle with least swing: S½, P½ and P³⁄₂. (M) The start is a charge at rest, spread as a Gaussian, the same in both hands, so that no part of it goes anywhere. Then each step is asked what goes over from cell to cell: this is the current, and ½ r × current is the area that the paths sweep. (J) Two such charges, one in B and one in −B.

## 3. What is put in, and what follows without a run

| Put in | |
| --- | --- |
| half a turn of the line with each turn of its step | the −1 of a full turn is not a result here; where it comes from is the question of M5.86 and M5.87 |
| the rate of the clock, m | the mass of the charge; it is the unit |
| steps with the speed of light, both hands alike in number | |
| Coulomb's field with its strength and size, and the uniform field | the charge at rest does not answer to the one that moves |

Not put in: a wave equation, a level, a condition of quantization, a magnetic moment, a g-factor, a coupling of spin and orbit, a mass that would hinder a change of the motion.

**Without a run.** It is known that such sums have Dirac's equation as their limit for small cells: Feynman's checkerboard in one dimension, and Białynicki-Birula's rule ([Phys. Rev. D 49, 6920 (1994)](https://doi.org/10.1103/PhysRevD.49.6920)) in three. So g = 2 and the levels of Dirac's equation are what one expects, and a reviewer may hold that they follow from what is declared. On cells of finite size one number can be calculated, too: the free wave has the exact rate m at rest, and $`(E^2-m^2)/p^2=h\cot h`$ for long waves, the same in all directions (0.915 on cells of 0.5, 0.946 on cells of 0.4). The bars of § 5 for finite cells take this into account; those for cells of no size do not need it. What no formula says: that the sum from random numbers comes to standing waves at all, where its lines lie on cells in which the charge at rest is only two to three cells wide, and how large the area is that a charge at rest sweeps.

## 4. The files

All in [`../scripts/m5_88/`](../scripts/m5_88/), 1,300 lines. They start one other program, the C compiler, write into temporary folders of their own and to the paths given, and use no network.

| File | What it does | sha256 |
| --- | --- | --- |
| `walk88.c`, 205 lines | the steps, the phases, the clock; what goes over from cell to cell; means over shells | `476ad316eee9774a2ae32b7b4eb5a868738ce6c0793f573b43a161c1b6b37586` |
| `walk88.py`, 204 lines | boxes, fields, starts, and the lines that stand in a signal | `47d34bfc4594113a1006d59c56c7aa8a7554964eda224dacb1eb36509a01fe49` |
| `dirac88.py`, 78 lines | Dirac's equation for a spread charge, only to compare with | `fa412c5626e2f53ece0899140842af4a4915b26e417c2eeaa843a48da8f16584` |
| `record88.py`, 379 lines | what the integer draws, the runs, the reader with its bars | `767dcd98992fd91f1db14a317d8746f7b60b40eb08d3675b0419bd830e85ec76` |
| `check88.py`, 191 lines | the programs against other routes to the same numbers | `0effc4967308e010d9421bcda32ae4a3fa82e817766efc7585a35e1b38d2c91c` |
| `mutate88.py`, 243 lines | spoils the programs and the records and asks for a red line | `10e10723fff2a3739d119774cfc99cfda7df1ceea9a426a5f4f3b8b4507fbbb7` |

| Equation | Place |
| --- | --- |
| C, and light's phase | `tick()`, `light()` in `walk88.c` |
| one step along an axis | `along()` in `walk88.c` |
| the current and the area | `flow()` in `walk88.c` |
| the shells, and the three kinds of waves | `shells()` in `walk88.c` |
| the lines in a signal | `band()`, `lines()` in `walk88.py` |
| Dirac's equation for a spread charge, only to compare with | `dirac88.py` |

## 5. The runs and the bars

`python3 record88.py run SEED OUT` makes 9 runs in under an hour on two threads; `python3 record88.py read OUT` prints the lines.

| Group | Runs |
| --- | --- |
| **O**, lines beside a charge at rest | Zα between 0.55 and 0.60 and R between 1.35 and 1.5, drawn; cells of 0.5 (200³) and of 0.4 (250³), each from its own start; to t = 1,200 |
| **M**, moment of a charge at rest | width 4 and 6, and width 4 with a tilted spin, to t = 25; in fields of 0.04 and 0.02 with the width $`B^{-1/2}`$, both senses, until the spin has turned by about 190° |
| **J**, a turn by 360° | the last two runs of M: the copy in B and the copy in −B |
| **K**, both hands go along the spin | the same programs with one change, that left-handed lines step like right-handed ones |

| Line | Bar |
| --- | --- |
| O: lines below the middle between n = 3 and n = 4 | just three S½, two P½, two P³⁄₂, on both sizes of cells |
| O: n from the binding of the three S½, $`n=(Z\alpha/\sqrt{h\cot h})\,/\sqrt{1/E^2-1}`$ | 1, 2, 3, each within 0.05 |
| O: each level against Dirac's equation with the cells' inertia | 0.004 (n = 1), 0.002 (n = 2), 0.0008 (n = 3) in units of mc² |
| O: each level for cells of no size, from both sizes, against Dirac's equation | 0.002 (n = 1), 0.001 (n = 2), 0.0008 (n = 3) |
| O: standing waves | one phase in all shells (the rest below 5 % of the largest value), and 0, 1, 2 changes of sign |
| M: no current at the start; what is read is the same early and late | 10⁻⁵; within 0.02 |
| M: area along the spin, and across | across below 0.01 |
| M: field of the current five widths away, against a dipole | 3 % |
| M: g/2 from the area, for a charge spread over all space (from widths 4 and 6, as 1/width²) | 1 ± 0.01 |
| M: both senses of the field turn the spin alike, backwards; its rate over that of g = 2 | 0.001; 1 − 0.78 B within 0.01 |
| M: g/2 from this rate, for a field of no strength | 1 ± 0.005 |
| J: overlap of the two copies | cosine of half the angle between them, times 1 − B/2, within B/2 + 0.003; the factor for a field of no strength 1 ± 0.005 |
| K: what is left beside the charge at rest after t = 240; the area; what is left in the box of a charge "at rest" after t = 40 | below 0.001; below 0.02 of g = 2; below 0.05 |

The numbers 0.78 and 1 − B/2 are not fits to the runs that count. The second is the share of the wave that is in the small part of a charge in a field B, B/2m². The first was read in trials (§ 9); only the last line of its kind, for a field of no strength, is free of it.

**What would falsify the claim.** Any line outside its bar makes its group NOT MET. A line too many or too few in O says that the sum does not come to hydrogen's levels; a g/2 away from 1 in M says that the area or the turn is not that of g = 2. K says that the half turn is needed: if lines or an area came out there, too, they would not be due to it.

**What a record is held against.** Before any bar the reader holds each record against the settings that the integer draws, the number of steps, and finite values. A record does not hold the digests of the programs or a date, and `run` does not repeat a run whose file is there. So the runs are made after the merge, with the files as pinned in § 4, into an empty folder. That this was done rests on the author's statement with the results.

## 6. Controls and the integer

| Control | What it does |
| --- | --- |
| `check88.py`, 17 lines | three steps in C against the same steps written with Pauli's matrices, cell by cell; the free wave from the eigenvalues of two steps; the speed of a slow packet; the charge and the size that belong to V; the flux through every face; Dirac's equation against Sommerfeld's formula; lines and shapes that were put in; the area against the current, the field of a ring; that no charge stays at rest in K |
| `mutate88.py programs` | spoils 24 places, one at a time, and asks for a red line; every line of `check88.py` has to turn red at least once |
| `mutate88.py reader OUT` | changes the numbers of the records; every line of the reader has to turn red at least once. Then a record loses one thing at a time, holds something that is no number, or gets the content of another run; the reader has to refuse it each time |

Our run of the three: `check88.py` with no line outside; `mutate88.py programs` noticed 24 of 24 spoiled places, and every line turned red at least once; `mutate88.py reader` on the records of integer 1: 73 of 73 lines turned red, and 104 of 104 records that are not whole were refused.

Reserved: the integer. It draws the strength and the size of the charge at rest and every number of the three starts of O and K. M and J start from a charge at rest and do not depend on it. Integers already used by the author: 1, 2 and 31.

## 7. The words, and what is asked

| Word | Rule |
| --- | --- |
| MET / NOT MET | for each group: every line inside its bar / any line outside, or a reader that stops, which it prints as a line |
| NOT RUN | a record of the group is missing, cut short, not readable, or belongs to another integer; the reader says which one it is and what it lacks |

The output is complete when every run has written its file; the first complete output is scored, whichever machine made it. If a run stops for a cause of the machine (no memory, no space on the disk, no compiler that works, a process ended from outside), its message is kept, and the runs whose files are missing are made again with the same integer. If a run stops with any other error, its group is NOT MET, also where the reader prints NOT RUN because of the record that is missing, and the integer is spent for this group. A run made after a complete output exists is printed beside the first and is not scored.

| Outcome | Asked |
| --- | --- |
| O and K MET | Orbital quantization 🚧 → ⚠️, on the row's own sentence: levels in hydrogen's series from standing waves of the sum, with the half turn, the clock and Coulomb's field in the cell as supplied. ✅ only if the maintainers hold that none of these caps the row |
| M and K MET | Magnetic moment ❌ → ⚠️, in the same way: a dipole from internal circulation, g/2 = 1 from two readings, Larmor's turn in real time |
| J MET | written down in the cell of the moment; no row is asked for |
| a group NOT MET | its row stays; written down in it as what this sum gives |

The negative that stands in the moment's row now is about the field's own solution of an earlier action and stays on the page as such.

## 8. What speaks against it

- In the limit of small cells this sum is Dirac's equation. Whoever takes that as known can say beforehand what comes out. What the runs add is that the paths do it by themselves, on cells that are not small, from random numbers and from rest.
- The half turn is put in. The sum does not say why a charge has it.
- The charge that moves is a point that goes from cell to cell. Nothing is said about its own field, its size, or g − 2, which is 0.1 % and cannot be seen here.
- The charge at rest is held, and it is larger (R above 1.35 ħ/mc) and stronger (Zα above 0.55) than a proton in hydrogen. Smaller ones need smaller cells: on cells of 0.5 the walk lives on four grids that never meet, and a charge at rest narrower than two cells is seen differently by them. The n = 1, 2, 3 of the bars are hydrogen's all the same, because what the size takes and what the speed adds nearly cancel at this strength.
- In the connection of this column a charge is a magnetic pole, and what acts as its electric field is the dual one. That the line of another charge has the phase −∫V dt in it is taken from M5.85, where two charges were returned to have Coulomb's energy. It is not derived again here. The charge at rest in O is therefore a charge of the same kind and of the other sign. A charge that this connection would carry as its ordinary one, and not as a pole, would not pull such a line at rest. Whether the model's baryon is of the one kind or the other is not asked here.
- Light is a given field here. No light is sent out, so the higher levels do not fall.
- Three levels are read, not more: an orbit grows as n², and the box would have to grow with it.

## 9. What was already seen

| Seen | What |
| --- | --- |
| First tries, before the bars were written | With the clock in thirds between the three steps the speed of a slow wave depends on its direction (0.79 to 0.92); with the clock at both ends of a step it does not. With light's phase taken once in a step the four grids of the walk see different charges at rest; so it runs along, a third with each axis. An order of the axes that repeats only after six steps lets bound waves leak out and is not used. A charge narrower than two cells splits its levels (0.910 to 0.917 for one of them), hence R above 1.35 |
| Boxes | In a box of 120³ cells with Zα = 0.40 the second level lay 0.0007 too high and fell off within 2,500, since the border took its tail; hence boxes of 100 ħ/mc and Zα above 0.55 |
| The moment | Read as ψ†r×αψ at the end of a step the moment drifts on cells; read as what goes over in each step it does not. A start of positive energy alone holds the moment already; the start here has none. Widths 3, 4, 6 gave 0.915, 0.949, 0.977 for g/2, so 1 − 0.8/w² |
| The turn in a field | 0.9692 and 0.9845 of the rate of g = 2 in fields of 0.04 and 0.02, so 1 − 0.78 B: in such a field the charge moves. Overlap of two copies: 0.981 and 0.990 times the cosine of half the angle, where 1 − B/2 had been calculated before |
| Integer 31, all groups, with an earlier draw of Zα and R | 73 of 73 lines, O MET, M MET, J MET, K MET. n from the binding 1.024, 2.023, 3.029 on cells of 0.4; levels for cells of no size within 0.0007 of Dirac's; g/2 0.9989 from the area, 0.9992 from the turn |
| Integer 1, all groups, with the files as pinned here | 73 of 73 lines, O MET, M MET, J MET, K MET. n from the binding 1.016, 2.015, 3.022 on cells of 0.4; levels for cells of no size within 0.0007 of Dirac's; g/2 0.9989 from the area, 0.9992 from the turn |
| Integer 2, O and K, with the files as pinned here (`m5_88_author_record.json` has all three) | 42 of 42 lines, O MET, M NOT RUN, J NOT RUN, K MET. n from the binding 1.027, 2.027, 3.032 on cells of 0.4; levels for cells of no size within 0.0007 of Dirac's |
| Earlier, with other programs (paper, Sec. "One sum over scenarios") | the same sum in imaginary time, with steps in any direction: nine levels within 1.4·10⁻⁶ of Dirac's, g/2 to six digits, overlap −0.977 to −0.993 at 360° |

## 10. Budget and who does what

| Step | Who | Size |
| --- | --- | --- |
| Review and merge, the integer | the maintainers | 1,300 lines |
| The runs | the author, or a contributor | under an hour on two threads |
| Results in a second pull request | the author | |

# m5_88: levels and moment of a charge, its paths with half turns summed in real time

The plan is [`m5_88_task_details.md`](../../tasks/m5_88_task_details.md). These are its programs.

```bash
python3 check88.py                    # ten seconds
python3 mutate88.py programs          # can each of those lines fail? JOBS=4 for four at a time
python3 record88.py expect SEED       # the charge at rest that the integer draws, and its levels
python3 record88.py run SEED OUT      # under an hour on two threads
python3 record88.py read OUT          # exit code 0 only if every group is MET
python3 mutate88.py reader OUT
```

| File | Lines | What it holds |
| --- | --- | --- |
| `walk88.c` | 205 | the steps, the phases, the clock; what goes over from cell to cell; means over shells |
| `walk88.py` | 204 | boxes, fields, starts, and the lines that stand in a signal |
| `dirac88.py` | 78 | Dirac's equation for a spread charge, only to compare with |
| `record88.py` | 379 | what the integer draws, the runs, the reader with its bars |
| `check88.py` | 191 | the programs against other routes to the same numbers |
| `mutate88.py` | 243 | spoils the programs and the records and asks for a red line |

Units: ħ = c = m = 1, so lengths are in ħ/mc and times in ħ/mc². They need a C compiler, numpy and scipy, and 2 GB of memory for the larger box. OMP_NUM_THREADS sets the number of threads.

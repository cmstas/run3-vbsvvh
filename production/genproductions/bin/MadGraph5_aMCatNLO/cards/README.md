# Signal cards

| Folder | Use |
|---|---|
| `run2_13TeV/` | Run 2 gridpacks |
| `run3_13p6TeV/` | Run 3 gridpacks |
| `archive/` | cards of older gridpacks, not for new production |

Each coupling point has one folder with the four signals: `VBSWWH_OS`,
`VBSWWH_SS`, `VBSWZH` and `VBSZZH`.

| Benchmark | C2W | C2Z | C3 |
|---|---|---|---|
| SM | 1 | 1 | 1 |
| C2V = 1.5 | 1.5 | 1.5 | 1 |
| C3 = 10 | 1 | 1 | 10 |

## Add a point

```bash
./make_cards.sh C2W C2Z C3      # for example ./make_cards.sh 0.5 1.5 1.0
```

This makes the cards of all signals for both energies. **Do not edit cards by
hand.** Change `make_cards.sh` or `run_card_template.dat` and run it again for
every point. Then all points keep the same settings, and only the couplings and
the beam energy differ.

## Settings

- Model `HHVBF_UFO_C2W_C2Z` (in `../models`) with the restriction
  `4FSZeroYukawa`: four quark flavours and a massive b quark. Its couplings are
  `NEW` 1 = CV, 2 = C2W, 3 = C2Z, 4 = C3. With C2W = C2Z it gives the same cross
  section as the older `HHVBF_UFO`, where C3 is number 3.
- Leading order, electroweak only (`QCD=0`), jets with pT > 10 GeV and
  mjj > 100 GeV.
- No reweighting: every coupling point has its own gridpack.

## Archive

| Folder | Gridpacks |
|---|---|
| `run2_4f_c2V_c3_scan/` | Run 2 samples of October 2025, see the README there |
| `run3_4f_c2V_scan/` | first Run 3 samples |
| `run3_5f_c2V_scan/` | Run 3 gridpacks with five flavours |

They use `HHVBF_UFO` and have reweighting cards.

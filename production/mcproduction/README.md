# Scripts for signal production

**New here? Start with the [guide](../README.md).** This page has the details of
the scripts.

## Campaigns

| Campaign | Year | MiniAOD |
|---|---|---|
| `RunIISummer20UL16APV` | 2016 preVFP | v2 |
| `RunIISummer20UL16` | 2016 postVFP | v2 |
| `RunIISummer20UL17` | 2017 | v2 |
| `RunIISummer20UL18` | 2018 | v2 |
| `Run3Summer22` | 2022 | v4 |
| `Run3Summer22EE` | 2022EE | v4 |
| `Run3Summer23` | 2023 | v4 |
| `Run3Summer23BPix` | 2023BPix | v4 |
| `RunIII2024Summer24` | 2024 | v6 |

Run 2 needs CentOS 7 for most steps and EL8 for NanoAODv15. Each step starts
its own container, so this happens inside one job. Work on lxplus, in a folder
on AFS.

## Output

Each job makes one MiniAOD and one NanoAODv15 file, in
`OUTPUT_BASE/TAG/CAMPAIGN/SAMPLE/{MINIAOD,NANOAOD,logs}`. Gridpacks go to
`GRIDPACK_BASE`, and Condor logs to `tasks/`. `config.sh` sets these folders. The
default is your area at UCSD.

## Seed log

The [guide](../README.md#random-seeds) explains the seeds. For the wiki page that
lists them:

- **Same time.** If two people submit at the same time, GitHub accepts only one
  upload, and the other script takes the next free seeds.
- **Damaged page.** `submit.sh` stops if lines are missing or changed. Then restore
  the page from its history in the wiki. `./seed_log.sh show` prints it.
- **Privacy.** The wiki is public. The page has no full paths, because they can
  contain usernames. Its history shows the GitHub account that submitted the jobs.
- **Tests.** The seeds of `run_chain.sh` are below 100000, and the log starts at
  100000.
- **First time only.** Make any page in the wiki with the browser, then run
  `./seed_log.sh create`. This was done if the page exists.

## Gridpacks

Each gridpack is one Condor job with 16 cores (`--cores` changes this). It runs in the system that the
generator step needs: CentOS 7 for Run 2 and EL8 for Run 3.

## Good to know

- **Settings.** They follow the official CMS campaigns (McM). All campaigns use
  the same shower settings: CP5 tune with dipole recoil.

## Reweighting (not used now)

With MadGraph reweighting, the events of one gridpack also get weights for other
couplings. We do not use it: every coupling point has its own gridpack, and
NanoAOD comes from the standard CMSSW release. The code is still here. To use
reweighting again:

1. Add a file `NAME_reweight_card.dat` to the card folder of the sample `NAME`, and
   build a new gridpack. The cards in `archive/` have examples, but they use an
   older model. In the current model, the couplings are `NEW` 2 = C2W, 3 = C2Z and
   4 = C3.
2. Build the patched NanoAOD releases (once). Without the patch, CMSSW_15 writes no
   `LHEReweightingWeight` for our gridpacks.

   ```bash
   ./build_nano_release.sh
   ```

3. Submit as usual. The jobs see that the gridpack has a reweighting card, and use
   the patched release. They fail if it is missing, or if NanoAOD has no weights.

The weights follow the order of the reweighting card. MadGraph leaves out the point
that equals the couplings of the sample, so the same index can mean different
couplings in different samples.

## Files

| File | Purpose |
|---|---|
| `campaigns/` | releases, containers and cmsDriver options of each year |
| `run_chain.sh` | runs all the steps of one job |
| `run_step.sh` | runs one step, inside its container |
| `submit.sh` | submits jobs to HTCondor |
| `submit_gridpacks.sh` | builds gridpacks on HTCondor |
| `make_pileup_list.sh` | lists the pileup files of a campaign |
| `build_nano_release.sh` | builds the patched NanoAOD releases, only for reweighting |
| `config.sh` | output folders and other settings |
| `seed_log.sh` | gives every submission its own random seeds |
| `fragment.py` | generator settings |

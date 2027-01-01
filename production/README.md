# Signal production: from MadGraph to NanoAOD

This guide shows how to make our VBS VVH signal samples for Run 2 and Run 3. The
steps are the same for all years:

```
cards  ->  gridpack  ->  events  ->  detector simulation  ->  MiniAOD  ->  NanoAOD
      Condor job                  Condor jobs, many per sample
```

1. [Quick start](#quick-start)
2. [What happens in each step](#what-happens-in-each-step)
3. [Full production](#full-production)
4. [Random seeds](#random-seeds)
5. [Add a coupling point](#add-a-coupling-point)
6. [When something fails](#when-something-fails)

More details: [mcproduction/README.md](mcproduction/README.md) for the scripts,
and the [README of the cards](genproductions/bin/MadGraph5_aMCatNLO/cards/README.md).

## Quick start

This makes 500 events of one sample: ZZH with Standard Model couplings, 2024.

**You need:** a CERN account with a work folder on AFS, a CMS grid certificate, a
storage area at UCSD, and a GitHub key on lxplus with write access to this
repository. Log in to lxplus and do not run `cmsenv`.

**1. Set up (once)**

```bash
cd /afs/cern.ch/work/${USER:0:1}/$USER
git clone git@github.com:cmstas/run3-vbsvvh.git
cd run3-vbsvvh/production/mcproduction
voms-proxy-init --voms cms --valid 192:00
./make_pileup_list.sh RunIII2024Summer24
```

If your username at UCSD is not the same as at CERN, add
`export STORAGE_USER=your_ucsd_username` to your `~/.bashrc` and log in again.

**2. Define the sample.** Do this again in every new terminal, from the
`mcproduction` folder.

```bash
MCPROD_DIR=$PWD; source config.sh      # defines GRIDPACK_BASE and OUTPUT_BASE
CARDS=../genproductions/bin/MadGraph5_aMCatNLO/cards
ENERGY=run3_13p6TeV                    # run2_13TeV for Run 2
CAMPAIGN=RunIII2024Summer24
SIGNAL=VBSZZH
POINT=C2W_1p0_C2Z_1p0_C3_1p0
```

**3. Build the gridpack.** Skip this if it exists already. It takes a few hours.

```bash
./submit_gridpacks.sh $CARDS/$ENERGY/$POINT/${SIGNAL}_*
condor_q                                                 # empty when it is done
tail -n 2 tasks/gridpacks/${SIGNAL}_${POINT}_*/job.out   # cross section, "all done"
```

**4. Find the gridpack**

```bash
FOLDER=$GRIDPACK_BASE/$ENERGY/$POINT
GRIDPACK=$FOLDER/$(gfal-ls $FOLDER | grep "^${SIGNAL}_")
echo $GRIDPACK                         # has to end with _tarball.tar.xz
```

**5. Test 5 events on lxplus.** This takes 10 to 15 minutes. The last line has to say
`all done`.

```bash
./run_chain.sh -g $GRIDPACK -c $CAMPAIGN -n 5 \
    -o /tmp/$USER/test_output --workdir /tmp/$USER/test
```

**6. Submit 5 jobs with 100 events each**

```bash
./submit.sh -g $GRIDPACK -c $CAMPAIGN -s ${SIGNAL}_$POINT -t my_test -n 100 -j 5
```

**7. Check the output** when `condor_q` is empty

```bash
gfal-ls $OUTPUT_BASE/my_test/$CAMPAIGN/${SIGNAL}_$POINT/NANOAOD   # 5 files
```

## What happens in each step

**Cards** are the text files that tell MadGraph what to calculate: the process,
the couplings, the beam energy and the cuts on the particles.

**A gridpack** is a packed MadGraph calculation that is ready to make events.
Building it is slow, because MadGraph has to calculate the cross section and
learn where in phase space the events are. Afterwards, making events is fast. You
need one gridpack for each signal, coupling point and beam energy. All Run 2 years
use the same 13 TeV gridpacks, and all Run 3 years the same 13.6 TeV gridpacks.

**A production job** starts from the gridpack and runs all the other steps:

| Step | What it does |
|---|---|
| GEN | takes events from the gridpack, adds the parton shower and hadronization (Pythia), and simulates the detector (Geant4) |
| DIGI | adds pileup, and simulates the electronics and the trigger |
| RECO | reconstructs tracks, leptons, jets and so on, as for real data |
| MINI | makes MiniAOD, a smaller file with the reconstructed objects |
| NANO | makes NanoAODv15, the small file that our analysis reads |

For Run 2, the detector simulation (SIM) and the trigger (HLT) are separate steps.

A **campaign** is the CMS name for the software and detector conditions of one
year, for example `RunIII2024Summer24`. The
[list of campaigns](mcproduction/README.md#campaigns) has all nine.

## Full production

We make four signals: `VBSWWH_OS` (W bosons with opposite charge), `VBSWWH_SS`
(same charge), `VBSWZH` and `VBSZZH`.

Prepare all campaigns once:

```bash
for f in campaigns/*.sh; do ./make_pileup_list.sh $(basename $f .sh); done
```

Then build all gridpacks of a coupling point. With `--dry-run` the script only
checks everything, so use it first.

```bash
./submit_gridpacks.sh --dry-run $CARDS/run2_13TeV/$POINT/* $CARDS/run3_13p6TeV/$POINT/*
./submit_gridpacks.sh           $CARDS/run2_13TeV/$POINT/* $CARDS/run3_13p6TeV/$POINT/*
```

Submit the samples when the gridpacks are ready. This example is one coupling
point for all Run 3 years. For Run 2, use `ENERGY=run2_13TeV` and
`campaigns/RunIISummer20*.sh`.

```bash
ENERGY=run3_13p6TeV
FOLDER=$GRIDPACK_BASE/$ENERGY/$POINT
for f in campaigns/Run3Summer2*.sh campaigns/RunIII2024*.sh; do
    for SIGNAL in VBSWWH_OS VBSWWH_SS VBSWZH VBSZZH; do
        GRIDPACK=$FOLDER/$(gfal-ls $FOLDER | grep "^${SIGNAL}_")
        ./submit.sh -g $GRIDPACK -c $(basename $f .sh) -s ${SIGNAL}_$POINT \
            -t my_production -j 5 --dry-run
    done
done
```

Remove `--dry-run` to submit. Some advice:

- **Start small.** Submit 5 jobs per sample and look at the NanoAOD files. Then
  submit the rest with `-j 95 --first-job 5`. The job number is part of the file
  name, so the new jobs have to continue after the old ones. This makes 100 jobs
  with 1000 events each, so 100,000 events per sample.
- **Job size.** By default a job makes 1000 events on 4 cores. We expect about 5
  hours, and longer on slow machines. A job may take at most one day. Much smaller
  jobs waste computing time, because every job needs some time to start its
  programs. Do not use 1 core: lxplus gives one core for every 3 GB of memory, and
  these jobs ask for 5 GB, so they would block a second core without using it.
- **The tag** (`-t`) is the name of the production and a folder in the output path:
  `OUTPUT_BASE/TAG/CAMPAIGN/SAMPLE/{MINIAOD,NANOAOD,logs}/`. Use the same tag for all
  samples that belong together.
- **A second, independent set of events**, for example to train a neural network,
  only needs another tag. Everything else stays the same. We do this only for the
  three benchmark points.
- **Cross section.** The analysis needs it to normalize the sample. It is in the
  output of the gridpack job:
  `grep Cross-section tasks/gridpacks/*/job.out`. Use the last value of each file.

## Random seeds

Event generation uses random numbers. A computer calculates them from a starting
number, the **seed**. The same seed always gives the same random numbers, so two
jobs with the same gridpack and the same seed make **the same events**. The sample
would look larger than it is, and its statistical uncertainties would be wrong.

So every job needs its own seeds, and `submit.sh` takes care of this:

1. It reads the
   [*Signal production seed log*](https://github.com/cmstas/run3-vbsvvh/wiki/Signal-production-seed-log),
   a wiki page that lists all seeds in use by anybody in the group.
2. It takes the next free seeds, 10 for each job, and adds a line to the page.
3. It submits the jobs only if the page was updated.

For example, if the next free seed is 100000 and you submit 3 jobs:

| Job | Seeds | Output |
|---|---|---|
| 0 | 100000 to 100009 | `output_0.root` |
| 1 | 100010 to 100019 | `output_1.root` |
| 2 | 100020 to 100029 | `output_2.root` |

A job has 10 seeds because each thread needs one, and a job can have up to 10
threads. The first seed also sets the other random choices in the job, such as the
shower, the detector simulation and the pileup files.

**Which seed made this event?** Divide its luminosity block number by 100, round
down, and multiply by 10. Block 1000012 gives 10000, so the first seed of the job
is 100000. Find the line with this seed in the seed log: it has the tag, campaign,
sample and gridpack.

**What you should know:**

- Do not choose seeds yourself, and do not edit the wiki page.
- Every submission gets new seeds, also for another coupling point or year. Then
  all samples are independent and can be used together. There are seeds for 890000
  jobs, which is enough.
- `run_chain.sh` is for tests. It uses the same few seeds every time and does not
  write them in the log. **Never use its events in the analysis.**

## Add a coupling point

A coupling point is a choice of three numbers, relative to the Standard Model:

| Coupling | Meaning |
|---|---|
| C2W | two W bosons and two Higgs bosons (WWHH) |
| C2Z | two Z bosons and two Higgs bosons (ZZHH) |
| C3 | three Higgs bosons (Higgs self-coupling) |

The coupling of one Higgs boson to W and Z bosons (CV) is always 1. We always
produce these benchmark points, and their cards are ready:

| Benchmark | C2W | C2Z | C3 | Folder |
|---|---|---|---|---|
| Standard Model | 1 | 1 | 1 | `C2W_1p0_C2Z_1p0_C3_1p0` |
| C2W = C2Z = 1.5 | 1.5 | 1.5 | 1 | `C2W_1p5_C2Z_1p5_C3_1p0` |
| C3 = 10 | 1 | 1 | 10 | `C2W_1p0_C2Z_1p0_C3_10p0` |

To add a point, for example C2W = 0.5, C2Z = 1.5 and C3 = 1:

1. Make the cards. This makes 8 folders: four signals at two beam energies.

   ```bash
   $CARDS/make_cards.sh 0.5 1.5 1.0       # C2W C2Z C3
   ```

2. Commit the new cards on a branch and open a pull request, so that everybody can
   see how the samples were made.

   ```bash
   git add $CARDS && git commit -m "Add cards for C2W=0.5, C2Z=1.5, C3=1"
   ```

3. Set the name of the point. In names, `p` is the decimal point and `m` is a minus
   sign: -0.5 is `m0p5`.

   ```bash
   POINT=C2W_0p5_C2Z_1p5_C3_1p0
   ```

4. Build the gridpacks and submit the samples, as in [Full production](#full-production).

Do not write or edit cards by hand. If a setting has to change, change
`make_cards.sh` or `run_card_template.dat` and make the cards of all points again.
Then the points differ only in their couplings.

## When something fails

**Find the jobs that failed.** Condor tries a job up to three times. When `condor_q`
is empty, this lists the jobs that did not finish:

```bash
cd tasks/TAG/CAMPAIGN/SAMPLE/jobs_0_4
grep -L "all done" condor/*.out
```

The end of such a file shows the step that failed and its last messages. If only a
few jobs failed, for example because of a storage problem, submit a few more with
new job numbers.

| Message or problem | What to do |
|---|---|
| `no proxy valid for 48 hours` | Run `voms-proxy-init --voms cms --valid 192:00`. The proxy is only on the lxplus machine where you made it, so you may need a new one after you log in again. |
| `cannot download the seed log` | Check your GitHub key with `ssh -T git@github.com`. |
| `job numbers overlap` | These jobs were submitted before. Use the `--first-job` number in the message. |
| `the energy of the gridpack does not match` | Run 2 needs a `13TeV` gridpack, Run 3 needs `13p6TeV`. |
| `this gridpack was submitted before` | Use the gridpack that exists. If its job failed, read `job.out` and `job.err` in `tasks/gridpacks/NAME`, delete that folder and submit again. |
| `the gridpack has to be a .tar.xz file` | The gridpack was not found. Check `gfal-ls $FOLDER`, and that its job has finished. |
| `no pileup list` | Run `./make_pileup_list.sh CAMPAIGN`. |

Do not build a gridpack again if you have already used it for a sample: the new one
does not always give exactly the same events.

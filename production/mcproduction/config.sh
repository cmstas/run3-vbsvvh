# User settings. Any of these can also be set in the environment.

# Your username at the storage site, if it differs from the one here.
: "${STORAGE_USER:=$(id -un)}"

# Storage server at UCSD. redirector.t2.ucsd.edu was down in December 2026.
: "${STORAGE:=davs://dtn-02.t2.ucsd.edu:1095}"

# Where samples and gridpacks go. Accepts davs://, root:// or a local/EOS path.
: "${OUTPUT_BASE:=$STORAGE//store/user/$STORAGE_USER/vbsvvh/signal}"
: "${GRIDPACK_BASE:=$STORAGE//store/user/$STORAGE_USER/vbsvvh/gridpacks}"

# Folder for condor logs and job packages (needs to be on AFS for lxplus).
: "${TASKS_DIR:=$MCPROD_DIR/tasks}"

# Folder with one list of pileup files per campaign (see make_pileup_list.sh).
: "${PILEUP_DIR:=$MCPROD_DIR/pileup}"

# Folder with the patched NanoAOD releases, only needed for gridpacks with
# reweighting (see build_nano_release.sh).
: "${NANO_RELEASE_DIR:=$MCPROD_DIR/nano_releases}"

# Where the seed log is (see seed_log.sh): the wiki of the GitHub repository. To
# keep it in a branch of a repository instead, set SEED_LOG_BRANCH too.
: "${SEED_LOG_REPO:=git@github.com:cmstas/run3-vbsvvh.wiki.git}"
: "${SEED_LOG_BRANCH:=}"

# submit.sh copies your grid proxy here for the jobs. Keep it in a folder that
# only you can read.
: "${JOB_PROXY:=$HOME/private/x509up_u$(id -u)}"

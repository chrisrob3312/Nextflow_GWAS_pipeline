# HPC site settings

Everything site-specific lives in this file and in the environment of the shell you launch from,
never in a script: commit b531c14 removed the last site paths on purpose. Fill in the blanks once
per cluster, then export the variables before launching (for example from a small file you
`source`, kept outside the repo).

## Site settings (fill in)

| setting | variable | value at this site | used by |
|---|---|---|---|
| partition | `SLURM_PARTITION` | ________ | every sbatch; the launcher refuses to run without it |
| account | `SLURM_ACCOUNT` | ________ | every sbatch; the launcher refuses to run without it |
| handoff bundle | `HANDOFF_DIR` | ________ (default `<repo>/data/handoff`) | everything shipped: structure, strata, phenotypes, index map |
| log directory | `LOG_DIR` | default `<repo>/logs` | every job's `--output` / `--error` (always an absolute path) |
| scratch | `GWAS_SCRATCH` | ________ | `TMPDIR` is `$GWAS_SCRATCH/tmp` unless the site sets `SLURM_TMPDIR` (see TMPDIR below) |
| does the site set `SLURM_TMPDIR` in jobs? | `SLURM_TMPDIR` | yes / no, filesystem: ________ | first choice for `TMPDIR` |
| what `/tmp` is on compute nodes | (none) | ________ (`stat -f -c %T /tmp` in a job) | if tmpfs, `GWAS_SCRATCH` is required |
| conda env directory | `GWAS_ENVS_DIR` | ________ | holds the four env prefixes, `$GWAS_ENVS_DIR/<env>` (envs.tsv) |
| how conda gets into a job | `GWAS_CONDA_MODULE` | ________ (module name, or blank if `conda` is on PATH) | `bin/activate_env.sh` runs `module load` with it when `conda` is missing |
| largest array | (none) | ________ (`scontrol show config \| grep MaxArraySize`) | the 22-task chromosome arrays |
| QOS limits | (none) | ________ (`sacctmgr show qos`) | how many arrays can run at once |

If the site has no Slurm accounts, set `SLURM_ACCOUNT` to your default account
(`sacctmgr show user $USER`), so the run record still names one.

## Steps

The steps (the site variables, building the four conda envs, `check_envs`, `test_job_env`, the dry
run, the run-record self-test) are in the combined runbook: the harmonization repo's
`genotyping_pipeline/benchmarking/SMOKE_RUNBOOK.md`, part "GWAS pipeline".

## What each setting does

- **`SLURM_PARTITION`, `SLURM_ACCOUNT`.** The launcher puts both on every sbatch line and refuses
  to start without them; an `#SBATCH` line cannot read a variable, so the scripts carry neither.
- **`LOG_DIR`.** Every job's `--output` / `--error` is an absolute path under it.
- **`GWAS_SCRATCH`, `SLURM_TMPDIR`.** See TMPDIR below.
- **`GWAS_ENVS_DIR`.** `envs.tsv` gives each env's prefix as `${GWAS_ENVS_DIR}/<env>`;
  `bin/activate_env.sh` stops, naming the env and the path, if the prefix is not there.
- **`GWAS_CONDA_MODULE`.** If a job's shell has no `conda`, `bin/activate_env.sh` runs
  `module load` with it first.

## Submitting one script by hand

The scripts under `slurm/` carry no partition, account or log path. Submit them from the repo root
and give those yourself:

```bash
sbatch --partition="$SLURM_PARTITION" --account="$SLURM_ACCOUNT" \
       --output="$PWD/logs/gwas_%A_%a.out" --error="$PWD/logs/gwas_%A_%a.err" \
       slurm/submit_gwas_array.sh EUR os survival
```

(or export `SBATCH_PARTITION` and `SBATCH_ACCOUNT`, which sbatch reads by itself). From the repo
root, because Slurm runs a job script from a copy in its spool directory: each script finds the
repo through `GWAS_REPO` (exported by the launcher) or `SLURM_SUBMIT_DIR`, and stops with "cannot
find the repo" otherwise.

## TMPDIR

Every job sources `bin/activate_env.sh`, which exports `TMPDIR` on disk, never on a tmpfs:
`data.table::fread()` decompresses a `.gz` into `TMPDIR` first, so a chromosome-sized file in a
tmpfs `/tmp` fills RAM and fails with "No space left on device". `TMPDIR` is the first of these that
is a writable directory and not tmpfs/ramfs: `$SLURM_TMPDIR`; `$GWAS_SCRATCH/tmp` (created if
missing); the job's existing `TMPDIR`, or `/tmp`. If none qualifies the job stops before running
anything. R, Python and `sort` honour `TMPDIR`; Java does not, so a FLARE step passes
`-Djava.io.tmpdir="$TMPDIR"` itself.

## Building the envs

The build steps are in the runbook (see Steps). Installed by hand, once per site, after the envs
are built:

- **hyprcoloc** into `gwas-r` (needed only with `RUN_COLOC=true`): the command is in the header of
  `envs/gwas-r.yml`;
- Tractor's **extract_tracts.py** (RFMix v2, the default local-ancestry caller since 9 Dec 2026)
  and **extract_tracts_flare.py** (FLARE), both from `scripts/` of Tractor commit 2860728
  (github.com/Atkinson-Lab/Tractor), into `$GWAS_ENVS_DIR/lai/bin/`; and **flare.jar** (only for
  FLARE) into `$GWAS_ENVS_DIR/lai/share/flare/`: where to get flare.jar is in the header of
  `envs/lai.yml`. `bin/check_envs.sh` reports whether each script is there, and a launch with
  `RUN_TRACTOR_PREP=true` is refused when the one for the bundle's `# lai_method` is missing;
- **MultiSuSiE** and numba come with `gwas-py` (needed only with `RUN_MULTISUSIE=true`): pip installs
  MultiSuSiE from GitHub at the commit pinned in `envs/gwas-py.yml`, so the env build needs `git` on `PATH`
  and access to github.com (a login node usually has both). `bin/check_envs.sh` checks that both import;
- **env-MR-MEGA** into `mrmega` (CP-29): it is in no conda channel; build it from the authors'
  release (Wang et al., Communications Biology 2024, PMID 39543362) and copy the binary to
  `$GWAS_ENVS_DIR/mrmega/bin/`. MR-MEGA itself comes with the env (bioconda `mr-mega=0.2`).

### Is the env on disk the one `envs.tsv` records?

`envs.tsv` and `envs/<env>.yml` say which env *should* be at each prefix. What *is* there is told by two
small files in the env folder, written by the job that builds the envs (the runbook's build step):

| file in the env folder | written when | what it holds |
|---|---|---|
| `.gwas_env_build.tsv` | a build, or a re-check of an env that was kept, passed | `yml_sha256` of the `envs/<env>.yml` it matches, the job, the date |
| `.gwas_env_rebuild_failed.tsv` | a rebuild failed and the env from before was put back (or never moved) | the `wanted_yml_sha256`, the job, the date, the reason |

- A rebuild moves the old env aside as `<env>.before_<job id>`, builds the new one in its place, checks it
  (conda packages, pip packages, imports), and deletes the old one only after the check passed. On any
  failure the old env is moved back, so a failed rebuild never leaves a site without the env it had.
- `bin/activate_env.sh` reads the two files at every activation. After a failed rebuild it still activates
  the old env (it runs everything it ran before), prints a `WARNING ... NOT the env envs.tsv records`, sets
  `GWAS_ENV_BUILD_STATE=stale`, and gives the run record the yml sha256 the env was really built from (or
  `unknown`), not the new one.
- `bin/check_envs.sh` fails such an env (`STALE   build record ...`) even when its programs answer.
- An env with neither file (built by hand, or before 16 Dec 2026) is `unrecorded`: noted, not failed. To
  record a hand-built env, run the build job once: an env that matches its yml is kept and gets its record.

## Site notes

(What was fetched by hand and when: flare.jar version, Tractor commit (extract_tracts.py and extract_tracts_flare.py), hyprcoloc commit,
env-MR-MEGA version.)

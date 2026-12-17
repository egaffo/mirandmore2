# miR&moRe2 in a container

This directory contains everything needed to build a Docker image of miR&moRe2 from this repository checkout, and to run it with Docker or Apptainer/Singularity.

| File | Purpose |
|---|---|
| `Dockerfile` | Image recipe. The build context is the repository root, not this directory. |
| `Dockerfile.dockerignore` | Files kept out of the image (`.git`, local `bin/`, `tools/`, `lib/python*/`, archives). Read by BuildKit. |
| `conda-linux-64.lock` | Exact package versions solved from `environment.yml` (at the repository root, shared with conda installations), used by default so that builds are reproducible. |
| `build_container_withTag.sh` | Builds, tags, labels and exports the image, and writes the build logs. |
| `build/` | Default output folder for exported images and logs (ignored by git). |

The image contains:

- a conda environment (`/opt/conda/envs/mnm2`) with Python 3.13, NumPy 2, HTSeq, Biopython, cutadapt, SCons, Bowtie 1.3.1, bedtools, samtools, ViennaRNA, FastQC (with Java), miRDeep2 (bioconda `mirdeep2` 2.0.1.3; the scripts the pipeline uses are the same as in v0.1.2), Perl and R with data.table, plyr, getopt and optparse;
- miR&moRe2 in `/mirandmore2`, with `mirandmore` on the `PATH` and `/data` as the working directory;
- `/mirandmore2/TOOL_VERSIONS.txt`, the commit and the versions of the main tools, to cite in methods sections.

Nothing is compiled during the build. The deprecated `install_mnm2` is not used: the conda environment replaces the tools it downloads and compiles.

## Ready-made image

The image of each release is on Docker Hub as [`egaffo/mirandmore2`](https://hub.docker.com/r/egaffo/mirandmore2) (tags `vX.Y.Z`, and `latest` for the last release). To use it instead of building it, pull it and give it the local name used in the examples below:

```bash
docker pull egaffo/mirandmore2:v0.5.0
docker tag egaffo/mirandmore2:v0.5.0 mirandmore2:v0.5.0
```

Then go to section 2.

## 1. Build the image

Requirements: Docker 23 or later (BuildKit is the default builder; the script enables it in any case), internet access during the build (Docker Hub for the base image, the Debian mirrors and conda.anaconda.org), and a few GB of free disk space.

1. Check out the commit you want to package and make sure it is committed:

   ```bash
   cd /path/to/mirandmore2
   git checkout docker                  # or a release tag
   git status                           # no uncommitted changes
   ```

   Untracked files of the checkout (local notes, data) are copied into the image unless `Dockerfile.dockerignore` lists them. For a release, build from a fresh clone of the tag, which has no local files: `git clone /path/to/mirandmore2 /tmp/mnm2 && git -C /tmp/mnm2 checkout vX.Y.Z`, then run the script of that clone with `-o /path/to/mirandmore2/docker/build`.

2. Run the build script with a tag:

   ```bash
   docker/build_container_withTag.sh v0.5.0
   ```

   `docker/build_container_withTag.sh -h` shows all the options. The script can be run from any directory. It:

   - stops if tracked files have uncommitted changes (override with `--allow-dirty`), so that every image matches a commit;
   - asks for confirmation (skip with `-y`);
   - builds the image `mirandmore2:v0.5.0`, labelled with the commit (`git describe`);
   - runs the regression tests (`tests/run_tests.sh`) inside the image; if a test fails, or the tests are missing, no image is produced;
   - writes the logs (see "Build logs" below);
   - exports the image to `docker/build/mirandmore2_v0.5.0.tar`.

   Options:

   | Option | Effect |
   |---|---|
   | `-o DIR` | Folder for the exported `.tar` and the logs (default `docker/build`) |
   | `--no-save` | Do not export the image to a `.tar` |
   | `--no-tests` | Skip the regression tests (not recommended for a release) |
   | `--unlocked` | Solve `environment.yml` again instead of using the lock file (see below) |
   | `--no-cache` | Rebuild every layer from scratch |
   | `--allow-dirty` | Build with uncommitted changes (for testing only) |
   | `-y` | Do not ask for confirmation |

   The conda environment is a separate layer built before the source code is copied, so after the first build, changing the code rebuilds only the last steps.

3. Check the image:

   ```bash
   docker run --rm mirandmore2:v0.5.0 cat /mirandmore2/TOOL_VERSIONS.txt
   docker image inspect mirandmore2:v0.5.0 \
       --format '{{ index .Config.Labels "org.opencontainers.image.version" }}'
   ```

Without the script, the equivalent command from the repository root is:

```bash
DOCKER_BUILDKIT=1 docker build -f docker/Dockerfile -t mirandmore2:v0.5.0 \
    --build-arg GIT_COMMIT=$(git rev-parse --short HEAD) \
    --build-arg GIT_DESCRIBE=$(git describe --tags --always --dirty) .
```

### Build logs

Every run of the script writes two files in `docker/build/` (or the folder given with `-o`):

| File | Content |
|---|---|
| `mirandmore2_<tag>_build.log` | Full output of every build step (`--progress=plain`), with a header giving the commit, the options and the Docker version |
| `mirandmore2_<tag>_errors.log` | The lines that look like errors (`ERROR`, `failed`, `Traceback`, `No such file`, ...), each with two lines of context and its line number in the build log, followed by the last 40 lines of the build log |

When the build fails, the script prints the paths of both files and exits with Docker's exit code. Start from the errors file; the line numbers point to the full context in the build log. After a successful build the errors file lists harmless warnings, if any.

### Update the conda environment

By default the image is built from `conda-linux-64.lock`, so rebuilding the same commit gives the same tool versions. To change or update the dependencies:

1. Edit `environment.yml` at the repository root (add a package, change a pin), and the run requirements in `conda/recipe/meta.yaml` the same way: the unit tests check that they match.
2. Build with a new solve: `docker/build_container_withTag.sh --unlocked --no-save --allow-dirty test`.
3. If the tests pass, export the new lock file from that image and commit both files:

   ```bash
   { echo "# Exact conda packages for the miR&moRe2 image (linux-64), solved from environment.yml"; \
     docker run --rm mirandmore2:test micromamba env export -n mnm2 --explicit --md5; } \
     > docker/conda-linux-64.lock
   git add environment.yml docker/conda-linux-64.lock
   ```

The same files can create the environment outside Docker, on Linux x86-64: `micromamba create -n mnm2 -f docker/conda-linux-64.lock` (or `conda create -n mnm2 --file docker/conda-linux-64.lock`).

## 2. Prepare a project

A project is the same as for a native installation (see the main `README.md`): a directory with `vars.py` and `meta.csv`, plus the reference genome (or a Bowtie index), the miRBase GFF3 and the FASTQ files.

**Paths in `vars.py` and `meta.csv` are read inside the container.** They must point to where the files are mounted in the container, not to where they are on the host. Two simple ways to do this:

- **Mount at fixed container paths.** Mount the project at `/data` and the references at `/ref`, and write the paths accordingly. Relative paths in the project directory also work.

  ```python
  # vars.py
  CPUS = '8'
  GENOME = '/ref/hg38.fa'
  BOWTIE_GENOME_INDEX = '/ref/bowtie/hg38'
  GFF_FILE = '/ref/mirbase_v22_hsa.gff3'
  ADAPTER = 'TGGAATTCTCGGGTGCCAAGG'
  META = 'meta.csv'
  ```

  ```text
  # meta.csv
  sample;file;condition
  S1;reads/S1.fastq.gz;A
  S2;reads/S2.fastq.gz;B
  ```

- **Mount each directory at the same path as on the host** (`-v /home/me/refs:/home/me/refs`). The same `vars.py` then works with and without the container.

Symbolic links that point outside the mounted directories cannot be followed inside the container.

## 3. Run with Docker

From the project directory:

```bash
cd /path/to/myproject
docker run --rm \
    -u $(id -u):$(id -g) \
    -v "$PWD":/data \
    -v /path/to/references:/ref:ro \
    mirandmore2:v0.5.0 mirandmore
```

- `-u $(id -u):$(id -g)` makes the output files belong to you instead of root.
- `:ro` mounts the references read-only. This works only if the genome FASTA already has its `.fai` index next to it: bedtools creates the index on first use, and fails on a read-only mount. Run `samtools faidx hg38.fa` once, or drop `:ro`. If miR&moRe2 must build the Bowtie genome index, it writes it into the project directory, which is writable.
- Parallel jobs are passed as for a native installation: `mirandmore -j 2`. Balance `-j` with `CPUS` in `vars.py` (see the main `README.md`). Docker can also cap resources with `--cpus 16 --memory 32g`.
- For a long run, add `-d --name mnm2_myproject` to run in the background, and follow it with `docker logs -f mnm2_myproject`.

To open a shell in the container, for example to inspect a failed run:

```bash
docker run --rm -it -u $(id -u):$(id -g) -v "$PWD":/data mirandmore2:v0.5.0 bash
```

The results are written to `results/` in the project directory (see "Output" in the main `README.md`).

## 4. Run with Apptainer/Singularity (HPC)

Most HPC clusters do not allow Docker but provide Apptainer (formerly Singularity). Convert the exported archive into a `.sif` image once, on any machine with Apptainer:

```bash
apptainer build mirandmore2_v0.5.0.sif docker-archive://docker/build/mirandmore2_v0.5.0.tar
```

Then run from the project directory:

```bash
cd /path/to/myproject
apptainer exec --cleanenv \
    --bind /path/to/references:/ref \
    --pwd "$PWD" \
    /path/to/mirandmore2_v0.5.0.sif mirandmore
```

- Apptainer runs as your user and mounts your home and the current directory automatically. Other directories (scratch, references) need `--bind`.
- `--cleanenv` stops variables from the host, such as `PYTHONPATH`, `R_LIBS` or a loaded conda environment, from overriding the libraries in the image.
- On a batch system, put the same command in the job script and set `CPUS` in `vars.py` to the number of cores requested.

With Singularity, replace `apptainer` with `singularity`; the options are the same.

## 5. Share the image

- **As a file:** copy `docker/build/mirandmore2_<tag>.tar` and load it with `docker load -i mirandmore2_<tag>.tar`, or convert it with Apptainer as above.
- **Through a registry** (Docker Hub, GitHub Container Registry):

  ```bash
  docker tag mirandmore2:v0.5.0 <user>/mirandmore2:v0.5.0
  docker push <user>/mirandmore2:v0.5.0
  ```

  Users can then run `docker pull <user>/mirandmore2:v0.5.0` or `apptainer build mirandmore2.sif docker://<user>/mirandmore2:v0.5.0`.

## Troubleshooting

| Problem | Likely cause and fix |
|---|---|
| The build fails | Open `docker/build/mirandmore2_<tag>_errors.log` and look at the first error, not the last: later errors are often consequences. |
| `micromamba create` fails to download a package | A network or proxy problem during the build, or (rarely) a package removed from the channel. Retry; if it persists, rebuild with `--unlocked` and update the lock file. |
| `micromamba create` cannot solve the environment (with `--unlocked`) | A pin in `environment.yml` has no matching package for Python 3.13. Relax the pin. |
| The build fails in `tests/run_tests.sh` | The image does not reproduce the expected results. The end of each test's `run.log` is printed in the build log, after the test summary. For more detail, build with `--no-tests`, open a shell in the image (`docker run --rm -it mirandmore2:<tag> bash`) and run `/mirandmore2/tests/run_tests.sh`; the test projects are kept in `/tmp/mnm2_tests.*`. |
| `tests/run_tests.sh not found` | The checked-out commit predates the regression tests. Build a commit that has them, or use `--no-tests`. |
| The image is much larger than expected, or contains host binaries | The build used the legacy builder, which ignores `docker/Dockerfile.dockerignore`. Use Docker 23 or later, or set `DOCKER_BUILDKIT=1`. |
| `Read-only file system` when reading the genome | The genome has no `.fai` index and its directory is mounted read-only (see section 3). |
| `No such file or directory` for the genome, GFF or FASTQ files | A path in `vars.py` or `meta.csv` points to a host location that is not mounted, or is mounted elsewhere in the container (see section 2). |
| `Permission denied` when writing results | The project directory is not writable by the user given with `-u`. |
| Under Apptainer, Python or R import errors | Host environment variables leak into the container. Add `--cleanenv`. |

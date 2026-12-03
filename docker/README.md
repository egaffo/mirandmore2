# miR&moRe2 in a container

This directory contains everything needed to build a Docker image of miR&moRe2 from this repository checkout, and to run it with Docker or Apptainer/Singularity.

| File | Purpose |
|---|---|
| `Dockerfile` | Image recipe. The build context is the repository root, not this directory. |
| `Dockerfile.dockerignore` | Files kept out of the image (`.git`, local `bin/`, `tools/`, `lib/python*/`, archives). Read by BuildKit. |
| `build_container_withTag.sh` | Builds, tags, labels and exports the image. |
| `build/` | Default output folder for exported images (ignored by git). |

The image contains:

- Python 3.13 (Debian 12 "bookworm"), R, Java (for FastQC) and Perl (for miRDeep2);
- miR&moRe2 installed in `/mirandmore2` with `install_mnm2`, together with the tools it builds (Bowtie, bedtools, samtools, ViennaRNA, FastQC, miRDeep2, cutadapt, HTSeq, Biopython, R packages);
- `mirandmore` on the `PATH`, and `/data` as the working directory.

## 1. Build the image

Requirements: Docker 23 or later (BuildKit is the default builder; the script enables it in any case), internet access during the build, and a few GB of free disk space.

1. Check out the commit you want to package and make sure it is committed:

   ```bash
   cd /path/to/mirandmore2
   git checkout fix/review-2026-12      # or a release tag
   git status                           # no uncommitted changes
   ```

2. Run the build script with a tag:

   ```bash
   docker/build_container_withTag.sh v0.2.4
   ```

   The script can be run from any directory. It:

   - stops if tracked files have uncommitted changes (override with `--allow-dirty`), so that every image matches a commit;
   - asks for confirmation (skip with `-y`);
   - builds the image `mirandmore2:v0.2.4`, labelled with the commit (`git describe`);
   - runs the regression tests (`tests/run_tests.sh`) inside the image; if a test fails, no image is produced;
   - exports the image to `docker/build/mirandmore2_v0.2.4.tar`.

   Options:

   | Option | Effect |
   |---|---|
   | `-j N` | Threads used to compile the bundled tools (default 4) |
   | `-o DIR` | Folder for the exported `.tar` (default `docker/build`) |
   | `--no-save` | Do not export the image to a `.tar` |
   | `--no-tests` | Skip the regression tests (not recommended for a release) |
   | `--allow-dirty` | Build with uncommitted changes (for testing only) |
   | `-y` | Do not ask for confirmation |

   Most of the build time goes into compiling the bundled tools.

3. Check the image:

   ```bash
   docker image inspect mirandmore2:v0.2.4 \
       --format '{{ index .Config.Labels "org.opencontainers.image.version" }}'
   docker run --rm mirandmore2:v0.2.4 bash -c 'which mirandmore bowtie RNAfold bedtools samtools fastqc'
   ```

Without the script, the equivalent command from the repository root is:

```bash
DOCKER_BUILDKIT=1 docker build -f docker/Dockerfile -t mirandmore2:v0.2.4 \
    --build-arg GIT_COMMIT=$(git rev-parse --short HEAD) \
    --build-arg GIT_DESCRIBE=$(git describe --tags --always --dirty) .
```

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
    mirandmore2:v0.2.4 mirandmore
```

- `-u $(id -u):$(id -g)` makes the output files belong to you instead of root.
- `:ro` mounts the references read-only. This works only if the genome FASTA already has its `.fai` index next to it: bedtools creates the index on first use, and fails on a read-only mount. Run `samtools faidx hg38.fa` once, or drop `:ro`. If miR&moRe2 must build the Bowtie genome index, it writes it into the project directory, which is writable.
- Parallel jobs are passed as for a native installation: `mirandmore "-j 2"`. Balance `-j` with `CPUS` in `vars.py` (see the main `README.md`). Docker can also cap resources with `--cpus 16 --memory 32g`.
- For a long run, add `-d --name mnm2_myproject` to run in the background, and follow it with `docker logs -f mnm2_myproject`.

To open a shell in the container, for example to inspect a failed run:

```bash
docker run --rm -it -u $(id -u):$(id -g) -v "$PWD":/data mirandmore2:v0.2.4 bash
```

The results are written to `results/` in the project directory (see "Output" in the main `README.md`).

## 4. Run with Apptainer/Singularity (HPC)

Most HPC clusters do not allow Docker but provide Apptainer (formerly Singularity). Convert the exported archive into a `.sif` image once, on any machine with Apptainer:

```bash
apptainer build mirandmore2_v0.2.4.sif docker-archive://docker/build/mirandmore2_v0.2.4.tar
```

Then run from the project directory:

```bash
cd /path/to/myproject
apptainer exec --cleanenv \
    --bind /path/to/references:/ref \
    --pwd "$PWD" \
    /path/to/mirandmore2_v0.2.4.sif mirandmore
```

- Apptainer runs as your user and mounts your home and the current directory automatically. Other directories (scratch, references) need `--bind`.
- `--cleanenv` stops variables from the host, such as `PYTHONPATH`, `R_LIBS` or a loaded conda environment, from overriding the libraries in the image.
- On a batch system, put the same command in the job script and set `CPUS` in `vars.py` to the number of cores requested.

With Singularity, replace `apptainer` with `singularity`; the options are the same.

## 5. Share the image

- **As a file:** copy `docker/build/mirandmore2_<tag>.tar` and load it with `docker load -i mirandmore2_<tag>.tar`, or convert it with Apptainer as above.
- **Through a registry** (Docker Hub, GitHub Container Registry):

  ```bash
  docker tag mirandmore2:v0.2.4 <user>/mirandmore2:v0.2.4
  docker push <user>/mirandmore2:v0.2.4
  ```

  Users can then run `docker pull <user>/mirandmore2:v0.2.4` or `apptainer build mirandmore2.sif docker://<user>/mirandmore2:v0.2.4`.

## Troubleshooting

| Problem | Likely cause and fix |
|---|---|
| The build fails while compiling samtools, bedtools or ViennaRNA | The installer builds old releases of these tools (samtools 1.3.1, bedtools 2.27.0, ViennaRNA 2.4.14), which may not compile with the GCC of the base image. Read the first compiler error in the build log. |
| The build fails in `tests/run_tests.sh` | The installed image does not reproduce the expected results. Build with `--no-tests`, open a shell in the image and run `tests/run_tests.sh` to see which case fails. |
| The image is much larger than expected, or contains host binaries | The build used the legacy builder, which ignores `docker/Dockerfile.dockerignore`. Use Docker 23 or later, or set `DOCKER_BUILDKIT=1`. |
| `Read-only file system` when reading the genome | The genome has no `.fai` index and its directory is mounted read-only (see section 3). |
| `No such file or directory` for the genome, GFF or FASTQ files | A path in `vars.py` or `meta.csv` points to a host location that is not mounted, or is mounted elsewhere in the container (see section 2). |
| `Permission denied` when writing results | The project directory is not writable by the user given with `-u`. |
| Under Apptainer, Python or R import errors | Host environment variables leak into the container. Add `--cleanenv`. |

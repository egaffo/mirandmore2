# Conda package (bioconda)

`recipe/` is the conda recipe of the `mirandmore2` package, as submitted to
[bioconda](https://bioconda.github.io/). It installs the miR&moRe2 tree in
`$PREFIX/share/mirandmore2` and links the launcher as `$PREFIX/bin/mirandmore`;
the dependencies come from conda-forge and bioconda (miRDeep2 from the
bioconda `mirdeep2` package).

The run requirements in `recipe/meta.yaml` must list the same packages, with
the same version constraints (Python excepted), as `environment.yml` at the
repository root, and the recipe version must be the one in `VERSION`.
`tests/test_units.py` (`test_conda_recipe_in_sync`) checks both, so the Docker
build fails if they drift apart. Bioconda's update bot changes only the version
and checksum of a published recipe: when a dependency changes, edit the recipe
in bioconda-recipes by hand too.

## Test the recipe locally

`build_local.sh` builds the package from the current checkout (not from the
release archive) in a Docker container, then installs it in a new
environment and runs the recipe tests (unit tests and one end-to-end run):

```bash
conda/build_local.sh            # output in conda/build/ (ignored by git)
```

## Release to bioconda

1. Set the version in `VERSION` and in `recipe/meta.yaml`, update `NEWS.md`,
   tag the release (`vX.Y.Z`) and push the tag to GitHub
   (github.com/egaffo/mirandmore2).
2. Put the checksum of the GitHub archive in `recipe/meta.yaml`:

   ```bash
   curl -sL https://github.com/egaffo/mirandmore2/archive/refs/tags/vX.Y.Z.tar.gz | sha256sum
   ```

3. First release: fork [bioconda-recipes](https://github.com/bioconda/bioconda-recipes),
   copy `recipe/` to `recipes/mirandmore2/` and open a pull request. When the
   checks pass, comment `@BiocondaBot please add label` to ask for a review.
   The package is available about 30 minutes after the merge.
4. Later releases: the bioconda bot opens the version update pull request by
   itself; check its dependencies against `recipe/meta.yaml` before approving.

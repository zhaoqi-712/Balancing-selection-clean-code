# Making a release (and a DOI)

A release is a GitHub release with a version tag such as `v1.0.0`. Two things then happen automatically:

- `.github/workflows/docker.yml` builds the Docker image and publishes it as
  `ghcr.io/zhaoqi-712/balsel:v1.0.0` (and `:latest`), so users can `docker pull` it instead of building.
- If the repository is enabled on Zenodo, Zenodo archives the release and gives it a DOI. Its title,
  authors, abstract and keywords come from [`CITATION.cff`](../CITATION.cff).

## Before the first DOI: the licence

Zenodo reads the licence from `CITATION.cff` (`license:`), then from the GitHub repository's licence,
and otherwise applies its own default licence. The licence is still open (see the README), and the code
in `legacy/` comes from a repository without a licence, so **mint the DOI only after the licence is
agreed and added** (a `LICENSE` file and `license:` in `CITATION.cff`). A Docker image and a GitHub
release without a DOI are fine before that.

## Steps

1. Update the version in `pyproject.toml`, `src/balsel/__init__.py` and `CITATION.cff`
   (`version:` and `date-released:`), and rename `## [Unreleased]` in `CHANGELOG.md` to the version and
   date. Merge this into `main`.
2. Once only (for the DOI): sign in to [zenodo.org](https://zenodo.org) with GitHub, open
   *Account > GitHub*, and switch on `zhaoqi-712/balancing-selection-clean-code`.
3. On GitHub, *Releases > Draft a new release*: tag `v1.0.0` on `main`, title `balsel 1.0.0`, and the
   changelog section as the text. Publish.
4. Check *Actions > docker image* finished, and that the image runs:
   `docker run --rm ghcr.io/zhaoqi-712/balsel:v1.0.0 --help`. The first time, make the package public
   under the repository's *Packages* (GitHub publishes new packages as private).
5. Zenodo shows the new record a few minutes later. Copy its DOI badge into the README and add
   `doi:` to `CITATION.cff`. Zenodo also gives a "concept DOI" that always points to the latest version;
   use that one in the README.

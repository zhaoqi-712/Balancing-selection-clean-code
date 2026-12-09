# balsel with all its tools except InterProScan (mount it, see docs/user_guide.md, section 1.1).
# Build:  docker build -t balsel .
# Run:    docker run --rm -u "$(id -u):$(id -g)" -v "$PWD":/work -w /work balsel example/example_config.yml
#
# The two conda environments are made from the exact versions in envs/*.lock.yml, which produced the
# reported runs. The AUGUSTUS build needs an x86-64 CPU with AVX2 (x86-64-v3, most CPUs since 2015).
FROM mambaorg/micromamba:2.3.3


# see docs/phase2_test_run/bug_log.md (P2-04): keep AUGUSTUS at x86-64-v3 on AVX-512 build hosts
ENV CONDA_OVERRIDE_ARCHSPEC=x86_64_v3
COPY --chown=$MAMBA_USER:$MAMBA_USER envs/legacy.lock.yml envs/augustus.lock.yml /tmp/envs/
RUN micromamba create -y -n balsel-legacy -f /tmp/envs/legacy.lock.yml \
    && micromamba create -y -n balsel-augustus -f /tmp/envs/augustus.lock.yml \
    && micromamba clean -a -y

COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/balsel
RUN micromamba run -n balsel-legacy pip install --no-deps --no-build-isolation --no-cache-dir /opt/balsel

# main environment first on PATH, AUGUSTUS after it (as scripts/run_balsel.sh does with AUGUSTUS_ENV);
# InterProScan, if mounted at /opt/interproscan, after both
ENV PATH=/opt/conda/envs/balsel-legacy/bin:/opt/conda/envs/balsel-augustus/bin:/opt/conda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/opt/interproscan \
    AUGUSTUS_CONFIG_PATH=/opt/conda/envs/balsel-augustus/config \
    BALSEL_REPO=/opt/balsel \
    HOME=/tmp

WORKDIR /work
ENTRYPOINT ["bash", "/opt/balsel/scripts/run_balsel.sh"]
CMD ["--help"]

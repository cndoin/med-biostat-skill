FROM rocker/r-ver:4.6.1
COPY --from=ghcr.io/astral-sh/uv:0.8.22 /uv /usr/local/bin/uv
WORKDIR /project
# Prefer the recommended package bundled with R. Never substitute a newer dataset.
RUN Rscript --vanilla -e 'if (!identical(packageDescription("survival")$Version, "3.8-6")) install.packages("https://cran.r-project.org/src/contrib/Archive/survival/survival_3.8-6.tar.gz", repos=NULL, type="source")' \
 && Rscript --vanilla -e 'stopifnot(packageDescription("survival")$Version == "3.8-6")'
COPY benchmarks/lung/requirements.txt /tmp/requirements.txt
RUN uv venv --python 3.12.11 /opt/venv \
 && uv pip install --python /opt/venv/bin/python --only-binary :all: -r /tmp/requirements.txt
ENV PATH="/opt/venv/bin:${PATH}" PYTHONUTF8=1
COPY vendor/ vendor/
COPY scripts/_common.py scripts/
COPY lib/__init__.py lib/survival_input.py lib/
COPY benchmarks/lung/*.py benchmarks/lung/*.R benchmarks/lung/*.json benchmarks/lung/requirements.txt benchmarks/lung/
CMD ["python", "benchmarks/lung/run.py"]

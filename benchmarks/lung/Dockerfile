FROM rocker/r-ver:4.6.1@sha256:780bc87219250a6dfffef6c812999731986fd94d8d5f7e572d1157c923d1b4bb
COPY --from=ghcr.io/astral-sh/uv:0.8.22@sha256:9874eb7afe5ca16c363fe80b294fe700e460df29a55532bbfea234a0f12eddb1 /uv /usr/local/bin/uv
WORKDIR /project
# Check the recommended package in the pinned R image before installing Python.
RUN Rscript --vanilla -e 'stopifnot(packageDescription("survival")$Version == "3.8-6")'
COPY benchmarks/lung/requirements.txt /tmp/requirements.txt
RUN uv venv --python 3.12.11 /opt/venv \
 && uv pip install --python /opt/venv/bin/python --only-binary :all: -r /tmp/requirements.txt
ENV PATH="/opt/venv/bin:${PATH}" PYTHONUTF8=1
COPY vendor/ vendor/
COPY scripts/_common.py scripts/
COPY lib/__init__.py lib/survival_input.py lib/
COPY benchmarks/lung/*.py benchmarks/lung/*.R benchmarks/lung/*.json benchmarks/lung/requirements.txt benchmarks/lung/
CMD ["python", "benchmarks/lung/run.py"]

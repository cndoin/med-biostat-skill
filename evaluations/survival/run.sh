#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
docker compose -f benchmarks/lung/compose.yaml run --rm --build \
  -v "$PWD/benchmarks/lung/Dockerfile:/project/benchmarks/lung/Dockerfile:ro" \
  -v "$PWD/evaluations/survival:/project/evaluations/survival:ro" lung python evaluations/survival/compute.py
docker compose -f benchmarks/lung/compose.yaml run --rm lung python benchmarks/lung/test_e2e.py

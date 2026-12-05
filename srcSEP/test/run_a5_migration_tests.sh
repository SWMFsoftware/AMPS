#!/bin/sh
# Compile the migration development controls with the shared A4 engine in
# strict and sanitized layouts, preserving the independent per-build logs.
exec sh "$(dirname -- "$0")/run_a5_engine_development.sh" migration "$@"

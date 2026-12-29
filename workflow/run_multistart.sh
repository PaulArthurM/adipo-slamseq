#!/usr/bin/env bash
# Historical audit only. The production genes rule now fits native EZbakR.
set -euo pipefail
exec pixi run calibration-audit "$@"

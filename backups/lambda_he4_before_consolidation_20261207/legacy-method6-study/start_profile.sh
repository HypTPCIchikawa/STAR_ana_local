#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec python3 -u early81_campaign.py "$1" >"matched_early81/$1.launch.log" 2>&1

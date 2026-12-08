#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec python3 -u early81_campaign.py "$1" --resume >"matched_early81/$1.resume.log" 2>&1

#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec >farm_recovery.log 2>&1
python3 -u farm_smoke.py
python3 early81_campaign.py prepare
for cut in tight moderate imp5; do
 tmux new-session -d -s "m6_early81_$cut" -c "$PWD" /bin/bash "$PWD/start_profile.sh" "$cut"
done
tmux new-session -d -s m6_early81_results -c "$PWD" /bin/bash "$PWD/start_cut_comparison.sh"

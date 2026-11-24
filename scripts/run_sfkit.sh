#!/usr/bin/env bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

export SFKIT_API_URL="https://sfkit-website-999848870545.us-central1.run.app/api"
export SFKIT_STUDY_ID="049c1b91-35d6-4ad5-9c4c-29cbbee9387f"
export SFKIT_DATA_PATH="$PWD/output/joint-all-only"

test -d "$SFKIT_DATA_PATH"
test -s "$PWD/auth_key.txt"

for chr in $(seq 1 22); do
    test -f "$SFKIT_DATA_PATH/prepared/ALL/chr$chr/B/cov.txt"
done

chmod -R o+rX "$SFKIT_DATA_PATH"
chmod o+w "$SFKIT_DATA_PATH"

name="sfkit-ALL-$(date +%Y%m%d-%H%M%S)"
log="$PWD/$name.log"

nohup docker run --rm --pull always --platform linux/amd64 \
    --name "$name" \
    -v "$SFKIT_DATA_PATH":/data \
    -v "$PWD/auth_key.txt":/sfkit/auth_key.txt:ro \
    -e SFKIT_API_URL \
    -e SFKIT_STUDY_ID \
    ghcr.io/hcholab/sfkit:skat all \
    --data_path /data \
    --study_id "$SFKIT_STUDY_ID" \
    > "$log" 2>&1 < /dev/null &

echo "PID: $!"
echo "Container: $name"
echo "Log: $log"
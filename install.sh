#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export PATH="$HOME/.cargo/bin:$PATH"
if [[ ! -d ../f-suite-ui ]]; then
    echo 'Place the shared f-suite-ui crate next to forbit.' >&2
    exit 1
fi
if [[ ! -x .venv/bin/python ]]; then
    uv venv --python 3.13.15
fi
uv pip sync --python .venv/bin/python --require-hashes engine/requirements.txt
RCH_CARGO_WRAPPER_BYPASS=1 cargo +nightly build --release --locked
bin="$HOME/.local/bin"
share="${XDG_DATA_HOME:-$HOME/.local/share}"
install -d "$bin" "$share/applications" "$share/icons/hicolor/scalable/apps"
stage=$(mktemp "$bin/.forbit.XXXXXXXX")
trap 'rm -f -- "$stage"' EXIT
install -m755 "${CARGO_TARGET_DIR:-target}/release/forbit" "$stage"
mv -fT "$stage" "$bin/forbit"
install -m644 packaging/org.omarchy.forbit.svg "$share/icons/hicolor/scalable/apps/"
install -m644 packaging/org.omarchy.forbit.desktop "$share/applications/"
if command -v update-desktop-database >/dev/null; then
    update-desktop-database "$share/applications"
fi
printf 'Installed %s and the fOrbit launcher. Keep this project and .venv together.\n' "$bin/forbit"

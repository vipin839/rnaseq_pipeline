#!/bin/sh
# Installs bulk-rnaseq-pipeline for the current user on 64-bit Intel/AMD Linux or WSL2. Nothing has to be installed
# before (no Python, conda, R or Java); only a shell, curl or wget, and sha256sum, which every supported Linux has.
#
#   sh install.sh [--package FILE.whl] [--yes] [--no-setup]
#
# The program file (.whl) is taken from the folder of this script unless --package names it, and must match the line
# for it in SHA256SUMS next to it. Everything is placed in ~/.rnaseq_pipeline (or $RNASEQ_PIPELINE_HOME); the command
# itself becomes ~/.local/bin/rnaseq-pipeline. No administrator rights are used. Running it again upgrades or repairs.
set -eu

MANAGER_URL=https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-1/micromamba-linux-64
MANAGER_SHA=73ffc9f5294c552c6abf3c647a014e3076a19e6dccd01286302e923a1cba9d1d
PYTHON_SPEC="python=3.12"

say() { printf '%s\n' "$*"; }
stop() { printf 'STOPPED: %s\n' "$1" >&2; [ -z "${2:-}" ] || printf 'What to do: %s\n' "$2" >&2; exit 1; }

here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
package= yes= setup=1
while [ $# -gt 0 ]; do
  case $1 in
    --package) [ $# -gt 1 ] || stop "--package needs a file name"; package=$2; shift ;;
    --yes) yes=--yes ;;
    --no-setup) setup= ;;
    -h|--help) sed -n '2,10p' "$0"; exit 0 ;;
    *) stop "unknown option: $1" "see: sh install.sh --help" ;;
  esac
  shift
done

[ "$(uname -s)" = Linux ] && [ "$(uname -m)" = x86_64 ] || \
  stop "this is $(uname -s) $(uname -m); 64-bit Intel/AMD Linux is needed" "on Windows, install WSL2 (wsl --install) and run this inside it"
glibc=$(getconf GNU_LIBC_VERSION 2>/dev/null | sed 's/[^0-9.]//g') || glibc=
[ -n "$glibc" ] || stop "this Linux does not use glibc (Alpine and similar are not supported)"
[ "$(printf '2.28\n%s\n' "$glibc" | sort -t. -k1,1n -k2,2n | head -n 1)" = 2.28 ] || \
  stop "this Linux is too old (glibc $glibc; 2.28 or newer is needed)" "use Ubuntu 20.04, Debian 11, RHEL 8 or newer"
[ "$(id -u)" != 0 ] || say "Note: running as root installs for the root user only."
command -v sha256sum >/dev/null || stop "sha256sum is missing" "install the package 'coreutils'"

home=${RNASEQ_PIPELINE_HOME:-$HOME/.rnaseq_pipeline}
case $home in *[!A-Za-z0-9_./+@,=-]*) stop "the folder $home has a space or special character in its name" "choose another: RNASEQ_PIPELINE_HOME=/short/path sh install.sh" ;; esac

if [ -z "$package" ]; then
  set -- "$here"/bulk_rnaseq_pipeline-*.whl
  [ $# -eq 1 ] && [ -f "$1" ] || stop "no (or more than one) bulk_rnaseq_pipeline-*.whl next to this script" "download it from the same release page, or name it: --package FILE"
  package=$1
fi
[ -f "$package" ] || stop "file not found: $package"
sums=$(dirname -- "$package")/SHA256SUMS
[ -f "$sums" ] || stop "SHA256SUMS is missing next to $package" "download it from the same release page"
name=$(basename -- "$package")
want=$(awk -v n="$name" '$2 == n || $2 == "*" n {print $1}' "$sums")
have=$(sha256sum "$package" | awk '{print $1}')
[ -n "$want" ] && [ "$want" = "$have" ] || stop "$name is not the released file (checksum differs or is not listed)" "download it again"
package=$(CDPATH= cd -- "$(dirname -- "$package")" && pwd)/$name

app=$home/app
say "bulk-rnaseq-pipeline will be installed for $(id -un) in $home"
if [ -z "$yes" ]; then
  [ -t 0 ] || stop "no terminal to ask for permission" "add --yes"
  printf 'Continue? [y/N] '; read -r a; case $a in y|Y|yes) ;; *) say "Nothing was changed."; exit 0 ;; esac
fi
mkdir -p "$app"
lock=$app/install.lock
mkdir "$lock" 2>/dev/null || stop "another installation is running, or one was interrupted" "if none is running: rmdir $lock"
new=$app/python-$(date +%Y%m%d%H%M%S)-$$
part=$app/micromamba.part.$$
trap 'rmdir "$lock" 2>/dev/null; rm -f "$part"; [ -f "$new/complete" ] || rm -rf "$new"' EXIT
trap 'exit 130' INT; trap 'exit 143' TERM HUP

manager=$app/micromamba
if [ ! -f "$manager" ] || [ "$(sha256sum "$manager" | awk '{print $1}')" != $MANAGER_SHA ]; then
  say "Downloading the package installer (micromamba) ..."
  if command -v curl >/dev/null; then
    curl -fsSL --proto '=https' --proto-redir '=https' --retry 3 --connect-timeout 30 --max-time 300 -o "$part" $MANAGER_URL || rm -f "$part"
  elif command -v wget >/dev/null; then
    wget -q --https-only --tries=3 --timeout=60 -O "$part" $MANAGER_URL || rm -f "$part"
  else stop "neither curl nor wget is installed" "install one of them, for example: sudo apt install curl"; fi
  [ -f "$part" ] || stop "the download failed" "check the internet connection or proxy settings, then run this again"
  [ "$(sha256sum "$part" | awk '{print $1}')" = $MANAGER_SHA ] || stop "the downloaded installer has a wrong checksum; it was not run" "run this again; behind a proxy, ask whether it alters downloads"
  chmod 700 "$part"; mv -f "$part" "$manager"
fi

say "Installing Python for this program ..."
env -u PYTHONPATH -u PYTHONHOME -u CONDA_PREFIX -u MAMBA_ROOT_PREFIX "$manager" create -y -q --no-rc -r "$app/cache" -p "$new" \
  --override-channels -c conda-forge "$PYTHON_SPEC" pip pyyaml || stop "Python could not be installed" "check the internet connection and disk space, then run this again"
env -u PYTHONPATH -u PYTHONHOME "$new/bin/python" -m pip install -q --no-index --no-deps --disable-pip-version-check "$package" || stop "the program could not be installed"
version=$("$new/bin/rnaseq-pipeline" --version) || stop "the installed program does not start"
: > "$new/complete"

old=$(readlink "$app/current" 2>/dev/null || true)
ln -s "$new" "$app/current.$$" && mv -Tf "$app/current.$$" "$app/current"
bin=$HOME/.local/bin; mkdir -p "$bin"
if [ -e "$bin/rnaseq-pipeline" ] && [ "$(readlink "$bin/rnaseq-pipeline" 2>/dev/null)" != "$app/current/bin/rnaseq-pipeline" ]; then
  say "Kept: $bin/rnaseq-pipeline belongs to another installation. Start this one with: $app/current/bin/rnaseq-pipeline"
  start=$app/current/bin/rnaseq-pipeline
else
  ln -sfn "$app/current/bin/rnaseq-pipeline" "$bin/rnaseq-pipeline"
  case :$PATH: in *:"$bin":*) start=rnaseq-pipeline ;; *) start=$bin/rnaseq-pipeline ;; esac
fi
for x in "$app"/python-*; do            # the version used until now is kept: an analysis may still be running with it
  [ "$x" = "$new" ] || [ "$x" = "$old" ] || rm -rf "$x"
done
say "Installed: $version"

if [ -n "$setup" ]; then
  "$new/bin/rnaseq-pipeline" --setup $yes || stop "the scientific programs are not installed yet (see above)" "run: $start --setup"
fi
say ""
say "Ready. Start the program with:"
say "    $start"

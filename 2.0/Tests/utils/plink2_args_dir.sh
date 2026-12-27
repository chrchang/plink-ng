#!/bin/bash

# Usage: plink2_args_dir.sh {build dir} {new dir} [default args...]
#   e.g. plink2_args_dir.sh ../build_dynamic tmp_bin "--threads 1" --randmem
#
# Fills {new dir} with links to the executables in the build directory, except
# that plink2 is replaced with a script that adds the given default arguments
# to every command.  (Each argument is a flag, optionally followed by its
# parameters.)  A default is left out when the command already contains the same
# flag: plink2 doesn't allow flags to be repeated, and the test usually needs
# its own value.

set -eo pipefail

src=$(cd "$1" && pwd)
mkdir -p "$2"
dst=$(cd "$2" && pwd)
shift 2
for f in "$src"/*; do
    if [[ -f "$f" && -x "$f" ]]; then
        ln -sf "$f" "$dst/"
    fi
done
args=()
for arg in "$@"; do
    if [[ -n "$arg" ]]; then
        args+=("$arg")
    fi
done
rm -f "$dst/plink2"
{
    printf '#!/bin/bash\ndefaults=('
    printf ' %q' "${args[@]}"
    printf ' )\nplink2=%q\n' "$src/plink2"
    cat <<'EOS'
case "$1" in
    # These can't be combined with other flags.
    --zst-decompress|--zd|--version|--help|-h|"") exec "$plink2" "$@" ;;
esac
extra=()
for d in "${defaults[@]}"; do
    for arg in "$@"; do
        if [[ "$arg" == "${d%% *}" ]]; then
            continue 2
        fi
    done
    extra+=($d)
done
exec "$plink2" "$@" "${extra[@]}"
EOS
} > "$dst/plink2"
chmod +x "$dst/plink2"
